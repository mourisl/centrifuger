#ifndef _MOURISL_COMPACTDS_FM_BUILDER
#define _MOURISL_COMPACTDS_FM_BUILDER

// Build BWT and other auxiliary datas from text T using blockwise suffix array sorting

#include <atomic>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "Utils.hpp"
#include "FixedSizeElemArray.hpp"
#include "ParallelUtils.hpp"
#include "SuffixArrayGenerator.hpp"

namespace compactds {
struct _FMBuilderParam
{
  size_t n ;

  size_t saBlockSize ; // the number of suffixes to sort at the same time for each thread
  int saDcv ;  
  size_t threadCnt ;
  
  int sampleRate ;
  int sampleStrategy ; // on SA, on T or on the ends of BWT runs.
  size_t sampleSize ;
  FixedSizeElemArray sampledSA ;
  size_t sampledSAMax ; // the maximum value in sampledSA

  // If set, sampledSA stores convertSA(SA[i]) instead of SA[i], e.g. the sequence ID, which needs less memory. 
  //   It will be called from different threads. The converted value should not exceed convertSAMax.
  std::function<size_t(size_t)> convertSA ;
  size_t convertSAMax ;

  int precomputeWidth ;
  size_t precomputeSize ;
  std::pair<size_t, size_t> *precomputedRange ; 
  
  bool printLog ;

  size_t maxLcp ; // only consider LCP up to this point

  std::map<size_t, size_t> selectedISA ;  
  std::map<size_t, size_t> selectedSA ; // reverse selectedISA

  WORD *semiLcpGreater ; // The LCP is between current suffix and its previous one
  WORD *semiLcpEqual ;

  bool hasEndMarker ;
  size_t endMarkerCnt ; // the first alphabet is to mark the end of a sequence/genome.
                          // this record how many end markers (number of sequences) in the input
                          // 0 if endMarker is not used.
  size_t *endMarkerSA ;

  size_t adjustedSA0 ; // specialized sampled SA.

  FILE *dumpSaFp ; // dump SA to this file.

  bool hasCheckpointFile ; // Use checkpoint file, will resume the progress if the checkpoint exists 
  // The prefix for the checkpoint file
  //    .1: progress file. 1: difference cover finished; n+1: n-th chunk is finished
  //    .2: difference cover and chunks
  //    .3: filled BWT. Since BWT is stored consecutively, we will update the remaining checkpoint files every 10% of chunks are processed.
  //        followed by the other filled information. 
  //    Both .2 and .3 start with a tag for the input and the parameters, so the files from another run will not be used.
  std::string checkpointFilePrefix ; 
  uint64_t checkpointTag ; // Any information that affects convertSA

  _FMBuilderParam()
  {
    n = 0 ;
    sampleStrategy = 0 ;
    saBlockSize = 1<<24 ;
    saDcv = 4096 ;
    sampleRate = 1<<5 ;
    sampleSize = 0 ;
    sampledSAMax = 0 ;
    convertSAMax = 0 ;
    threadCnt = 1 ; // the number of threads for sorting. 
    precomputeWidth = 10 ;
    precomputeSize = 0 ;
    adjustedSA0 = 0 ;

    printLog = true ;

    maxLcp = 0 ;
    dumpSaFp = NULL ; 
  
    hasEndMarker = false ;
    endMarkerCnt = 0 ;
    endMarkerSA = NULL ;

    hasCheckpointFile = false ;
    checkpointTag = 0 ;

    // The memory for these arrays shall handled explicitly outside.
    precomputedRange = NULL ;
    semiLcpGreater = NULL ;
    semiLcpEqual = NULL ;
  }

  // Use this free with caution,
  //   as some of the pointer will be 
  //   used in FMIndexAuxData.
  // Use this only when generating BWT string.
  void Free() 
  {
    sampledSA.Free() ;
    if (precomputedRange != NULL)
      free(precomputedRange) ;
    if (semiLcpGreater != NULL)
      free(semiLcpGreater) ;
    if (semiLcpEqual != NULL)
      free(semiLcpEqual) ;
    if (endMarkerSA != NULL)
      free(endMarkerSA) ;
  }
} ;

class FMBuilder
{
private:
  // What need to be collected from the chunks other than the arrays
  struct _chunkResult
  {
    size_t firstSA, lastSA ;
    size_t sampledSAMax ;
    std::vector< std::pair<size_t, size_t> > selectedISA ;
  } ;

  // Return the LCP up until the specified value bewteen T[i,...], T[j,...]
  static size_t ComputeSemiLcp(const FixedSizeElemArray &T, size_t n, size_t i, size_t j, size_t maxLCP)
  {
    size_t k ;
    for (k = 0 ; k < maxLCP && i + k < n && j + k < n ; ++k)
    {
      if (T.Read(i + k) != T.Read(j + k))
        break ;
    }
    return k ;
  }

  // Compare the semiLCP between T[sai...], and T[saj,...], write the result to semiLcp[biti]
  static void SetSemiLcpBit(const FixedSizeElemArray &T, size_t n, size_t sai, size_t saj, size_t biti, struct _FMBuilderParam &param)
  {
    size_t l = ComputeSemiLcp(T, n, sai, saj, param.maxLcp + 1) ;
    WORD *B = NULL ;
    if (l > param.maxLcp)
      B = param.semiLcpGreater ;
    else if (l == param.maxLcp)
      B = param.semiLcpEqual ;
    if (B != NULL)
      __atomic_fetch_or(B + biti / WORDBITS, 1ull << (biti % WORDBITS), __ATOMIC_RELAXED) ;
  }

  // Fill the BWT and other components from a sorted chunk
  // start: the index of the first element in the suffix array
  static void ProcessSortedChunk(const FixedSizeElemArray &T, size_t n, const struct _suffixElem *elems, size_t size,
      size_t start, FixedSizeElemArray &BWT, size_t &firstISA, struct _FMBuilderParam &param, struct _chunkResult &result)
  {
    size_t i ;
    const size_t sampleRate = param.sampleRate ;
    size_t nextSample = DIV_CEIL(start, sampleRate) * sampleRate ;
    PackedRangeWriter bwtWriter(BWT.GetData(), BWT.GetElemLength(), start) ;
    PackedRangeWriter sampleWriter(param.sampledSA.GetData(), param.sampledSA.GetElemLength(), nextSample / sampleRate) ;

    result.sampledSAMax = 0 ;
    result.selectedISA.clear() ;
    if (size == 0)
      return ;
    result.firstSA = SuffixArrayGenerator::GetPos(elems[0]) ;
    result.lastSA = SuffixArrayGenerator::GetPos(elems[size - 1]) ;
    for (i = 0 ; i < size ; ++i)
    {
      size_t sa = SuffixArrayGenerator::GetPos(elems[i]) ;
      bwtWriter.Add( SuffixArrayGenerator::GetPrecedingChar(elems[i]) ) ;
      if (sa == 0)
        firstISA = start + i ;

      if (start + i == nextSample)
      {
        size_t x = param.convertSA ? param.convertSA(sa) : sa ;
        sampleWriter.Add(x) ;
        result.sampledSAMax = MAX(result.sampledSAMax, x) ;
        nextSample += sampleRate ;
      }

      if (SuffixArrayGenerator::IsSelected(elems[i]))
        result.selectedISA.push_back( std::make_pair(sa, start + i) ) ;

      if (param.maxLcp > 0 && i > 0)
        SetSemiLcpBit(T, n, sa, SuffixArrayGenerator::GetPos(elems[i - 1]), start + i, param) ;
    }

    // The endmarkers are always in the first of the SA, so we can directly use the index
    if (param.hasEndMarker)
      for (i = 0 ; i < size && start + i < param.endMarkerCnt ; ++i)
        param.endMarkerSA[start + i] = SuffixArrayGenerator::GetPos(elems[i]) ;
  }

  // Reverse the order of the width characters in w
  static size_t ReverseChars(size_t w, int width, int charBits)
  {
    size_t ret = 0 ;
    for (int i = 0 ; i < width ; ++i, w >>= charBits)
      ret = (ret << charBits) | (w & MASK(charBits)) ;
    return ret ;
  }

  // Get the ranges from the number of occurrence of each prefix.
  // Before: precomputedRange[w].second is the count, where the first character of the prefix is in the highest bits of w
  // After: the first character is in the lowest bits, the same as FixedSizeElemArray::PackRead
  static void CountToPrecomputedRange(const FixedSizeElemArray &T, size_t n, struct _FMBuilderParam &param)
  {
    size_t i ;
    const int width = param.precomputeWidth ;
    const int charBits = T.GetElemLength() ;
    std::pair<size_t, size_t> *range = param.precomputedRange ;

    // The suffixes with less than width characters should not be counted, but they affect the start
    std::vector<size_t> shortSuffixes ;
    for (i = 1 ; i < (size_t)width && i <= n ; ++i)
    {
      size_t w = T.PackReadRev(n - i, i) << ((width - i) * charBits) ;
      shortSuffixes.push_back(w) ;
      --range[w].second ;
    }
    std::sort(shortSuffixes.begin(), shortSuffixes.end()) ;

    size_t sum = 0 ;
    size_t j = 0 ;
    for (i = 0 ; i < param.precomputeSize ; ++i)
    {
      for ( ; j < shortSuffixes.size() && shortSuffixes[j] <= i ; ++j)
        ++sum ;
      range[i].first = range[i].second > 0 ? sum : 0 ;
      sum += range[i].second ;
    }

    ParallelUtils::RunThreads(param.threadCnt, [&](int tid)
    {
      size_t block = DIV_CEIL(param.precomputeSize, param.threadCnt) ;
      size_t end = MIN(block * (tid + 1), param.precomputeSize) ;
      for (size_t w = block * tid ; w < end ; ++w)
      {
        size_t r = ReverseChars(w, width, charBits) ;
        if (w < r)
          std::swap(range[w], range[r]) ;
      }
    }) ;
  }

  // Checkpoint ===================================================
  static uint64_t MixHash(uint64_t h, uint64_t x)
  {
    h = (h ^ x) * 0x9e3779b97f4a7c15ull ;
    return h ^ (h >> 32) ;
  }

  // The identity of the text and the parameters
  static uint64_t GetCheckpointTag(const FixedSizeElemArray &T, size_t n, const struct _FMBuilderParam &param)
  {
    size_t i ;
    uint64_t ret = MixHash(2, n) ; // 2: the version of the checkpoint files
    const WORD *W = T.GetData() ;
    size_t fullWords = n * T.GetElemLength() / WORDBITS ;
    for (i = 0 ; i < fullWords ; ++i)
      ret = MixHash(ret, W[i]) ;
    for (i = fullWords * WORDBITS / T.GetElemLength() ; i < n ; ++i)
      ret = MixHash(ret, T.Read(i)) ;
    ret = MixHash(ret, param.saDcv) ;
    ret = MixHash(ret, param.sampleRate) ;
    ret = MixHash(ret, param.precomputeWidth) ;
    ret = MixHash(ret, param.convertSAMax) ;
    ret = MixHash(ret, param.checkpointTag) ;
    for (std::map<size_t, size_t>::const_iterator iter = param.selectedISA.begin() ;
        iter != param.selectedISA.end() ; ++iter)
      ret = MixHash(ret, iter->first) ;
    return ret ;
  }

  // The file is complete under its final name even if the program is killed when writing.
  static FILE *OpenCheckpoint(const struct _FMBuilderParam &param, const char *suffix, const char *mode)
  {
    std::string name = param.checkpointFilePrefix + suffix + (mode[0] == 'w' ? ".tmp" : "") ;
    FILE *fp = fopen(name.c_str(), mode) ;
    if (fp == NULL && mode[0] == 'w')
      Utils::PrintLog("WARNING: cannot write the checkpoint file.") ;
    return fp ;
  }

  static bool CloseWrittenCheckpoint(const struct _FMBuilderParam &param, const char *suffix, FILE *fp)
  {
    std::string name = param.checkpointFilePrefix + suffix ;
    bool success = !ferror(fp) ;
    success = (fclose(fp) == 0) && success ;
    success = success && rename((name + ".tmp").c_str(), name.c_str()) == 0 ;
    if (!success)
      Utils::PrintLog("WARNING: the checkpoint file is not written.") ;
    return success ;
  }

  static void SaveCheckpointStep(const struct _FMBuilderParam &param, size_t step)
  {
    FILE *fp = OpenCheckpoint(param, ".1", "w") ;
    if (fp == NULL)
      return ;
    fprintf(fp, "%lu", step) ;
    CloseWrittenCheckpoint(param, ".1", fp) ;
  }

  static void SaveInitCheckpoint(const struct _FMBuilderParam &param, uint64_t tag, SuffixArrayGenerator &saGenerator)
  {
    // The finished chunks of an earlier run could have other boundaries
    remove((param.checkpointFilePrefix + ".3").c_str()) ;
    FILE *fp = OpenCheckpoint(param, ".2", "w") ;
    if (fp == NULL)
      return ;
    SAVE_VAR(fp, tag) ;
    saGenerator.Save(fp) ;
    if (CloseWrittenCheckpoint(param, ".2", fp))
      SaveCheckpointStep(param, 1) ;
  }

  static bool LoadInitCheckpoint(const struct _FMBuilderParam &param, uint64_t tag, const FixedSizeElemArray &T, size_t n, SuffixArrayGenerator &saGenerator)
  {
    FILE *fp = OpenCheckpoint(param, ".2", "r") ;
    if (fp == NULL)
      return false ;
    uint64_t fileTag = 0 ;
    bool ret = LOAD_VAR(fp, fileTag) == 1 && fileTag == tag
      && saGenerator.Load(fp, T, n) ;
    fclose(fp) ;
    return ret ;
  }

  static void SaveBwtCheckpoint(struct _FMBuilderParam &param, uint64_t tag, size_t finishedChunks, FixedSizeElemArray &BWT, size_t firstISA, size_t lastSA)
  {
    FILE *fp = OpenCheckpoint(param, ".3", "w") ;
    if (fp == NULL)
      return ;
    SAVE_VAR(fp, tag) ;
    SAVE_VAR(fp, finishedChunks) ;
    BWT.Save(fp) ;
    SAVE_VAR(fp, firstISA) ;
    param.sampledSA.Save(fp) ;
    SAVE_VAR(fp, param.sampledSAMax) ;
    SAVE_ARR(fp, param.precomputedRange, param.precomputeSize) ;
    for (std::map<size_t, size_t>::iterator iter = param.selectedISA.begin() ;
        iter != param.selectedISA.end() ; ++iter)
      SAVE_VAR(fp, iter->second) ;
    if (param.hasEndMarker)
      SAVE_ARR(fp, param.endMarkerSA, param.endMarkerCnt) ;
    if (param.maxLcp > 0)
    {
      SAVE_ARR(fp, param.semiLcpGreater, Utils::BitsToWords(param.n)) ;
      SAVE_ARR(fp, param.semiLcpEqual, Utils::BitsToWords(param.n)) ;
    }
    SAVE_VAR(fp, lastSA) ;
    if (CloseWrittenCheckpoint(param, ".3", fp))
      SaveCheckpointStep(param, finishedChunks + 1) ;
  }

  // @return: the number of finished chunks. 0 if the file is not for this run.
  static size_t LoadBwtCheckpoint(struct _FMBuilderParam &param, uint64_t tag, FixedSizeElemArray &BWT, size_t &firstISA, size_t &lastSA)
  {
    FILE *fp = OpenCheckpoint(param, ".3", "r") ;
    if (fp == NULL)
      return 0 ;
    uint64_t fileTag = 0 ;
    size_t finishedChunks = 0 ;
    if (LOAD_VAR(fp, fileTag) == 1 && fileTag == tag)
    {
      LOAD_VAR(fp, finishedChunks) ;
      BWT.Load(fp) ;
      LOAD_VAR(fp, firstISA) ;
      param.sampledSA.Load(fp) ;
      LOAD_VAR(fp, param.sampledSAMax) ;
      LOAD_ARR(fp, param.precomputedRange, param.precomputeSize) ;
      for (std::map<size_t, size_t>::iterator iter = param.selectedISA.begin() ;
          iter != param.selectedISA.end() ; ++iter)
        LOAD_VAR(fp, iter->second) ;
      if (param.hasEndMarker)
        LOAD_ARR(fp, param.endMarkerSA, param.endMarkerCnt) ;
      if (param.maxLcp > 0)
      {
        LOAD_ARR(fp, param.semiLcpGreater, Utils::BitsToWords(param.n)) ;
        LOAD_ARR(fp, param.semiLcpEqual, Utils::BitsToWords(param.n)) ;
      }
      if (LOAD_VAR(fp, lastSA) != 1)
      {
        Utils::PrintLog("ERROR: the checkpoint file %s.3 is damaged, please remove it.", param.checkpointFilePrefix.c_str()) ;
        exit(EXIT_FAILURE) ;
      }
    }
    fclose(fp) ;
    return finishedChunks ;
  }

public:
  // Allocate and init the memorys for auxiliary data arrays in FM index
  // chrbit: number of bits for each character
  static void MallocAuxiliaryData(const FixedSizeElemArray &T, size_t chrbit, size_t n, struct _FMBuilderParam &param)
  {
    size_t i ;
    param.n = n ;
    
    param.sampleSize = DIV_CEIL(n, param.sampleRate) ;
    param.sampledSA.Malloc( MAX(Utils::CountBits(param.convertSA ? param.convertSAMax : n - 1), 1), param.sampleSize) ;
    param.sampledSAMax = 0 ;

    if (param.precomputeWidth > 0 && param.precomputeWidth * chrbit < WORDBITS)
    {
      size_t size = 1ull<<(chrbit * param.precomputeWidth) ;
      param.precomputeSize = size ;  
      param.precomputedRange = (std::pair<size_t, size_t> *)calloc(size, sizeof(std::pair<size_t, size_t>)) ;
      if (param.precomputedRange == NULL)
      {
        Utils::PrintLog("ERROR: precomputeWidth %d is too large.", param.precomputeWidth) ;
        exit(1) ;
      }
    }
    else
    {
      // Since we did not explicitly store the end of the text,
      //   we need an informative start position, otherwise the range
      //   may include the text end. (I think).
      Utils::PrintLog("precomputeWidth has to be greater than 0, and the prefix has to fit in a word.\n") ;
      exit(1) ;
    }

    if (param.maxLcp > 0)
    {
      param.semiLcpGreater = Utils::MallocByBits(n) ;
      param.semiLcpEqual = Utils::MallocByBits(n) ;
    }

    if (param.hasEndMarker)
    {
      param.endMarkerCnt = 0 ;
      for (i = 0 ; i < n ; ++i)
        if (T[i] == 0)
          ++param.endMarkerCnt ;
      param.endMarkerSA = (size_t *)malloc(sizeof(param.endMarkerSA[0]) * param.endMarkerCnt) ;
    }
  }

  // The memory (bytes) used when building BWT, other than the batch of suffixes to sort
  static size_t EstimateFixedSpace(size_t n, int alphabetBits, int dcv, const struct _FMBuilderParam &param)
  {
    int saBits = Utils::CountBits(param.convertSA ? param.convertSAMax : n) ;
    return Utils::BitsToWordBytes(n * alphabetBits) * 2 // The input text and the output BWT
      + Utils::BitsToWordBytes(DIV_CEIL(n, param.sampleRate) * saBits) // sampledSA
      + (1ull<<(alphabetBits * param.precomputeWidth)) * sizeof(param.precomputedRange[0])
      + SuffixArrayGenerator::EstimateDcRankSpace(n, dcv) ;
  }

  // Determine the parameters for block size and difference cover size
  //   based on memory requirement (bytes).
  static void InferParametersGivenMemory(size_t n, int alphabetSize, size_t memory,
      struct _FMBuilderParam &param)
  {
    const int alphabetBits = Utils::Log2Ceil(alphabetSize) ; 
    const size_t minBlockSize = 1<<16 ;
    const size_t enoughBatches = 64 ; // Going through the text this many times is still faster than sorting
    size_t bestBlockSize = 0 ;
    int bestDcv = 0 ;
    // A larger period needs less memory, but is slower for repetitive sequences.
    for (int dcv = 4096 ; dcv <= 16384 ; dcv *= 2)
    {
      size_t space = EstimateFixedSpace(n, alphabetBits, dcv, param) ;
      space += memory / 20 + 16000000 ; // For others, like the taxonomy and the buffers of the threads
      if (space >= memory)
        continue ;
      size_t blockSize = (memory - space) / sizeof(struct _suffixElem) / param.threadCnt ;
      if (blockSize < minBlockSize || blockSize < bestBlockSize / 4 * 5)
        continue ;
      bestBlockSize = blockSize ;
      bestDcv = dcv ;
      if (blockSize * param.threadCnt >= n / enoughBatches)
        break ;
    }

    if (bestDcv != 0)
    {
      param.saBlockSize = bestBlockSize ;
      param.saDcv = bestDcv ;
    }
    else
    {
      param.saBlockSize = minBlockSize ;
      param.saDcv = 16384 ;
      Utils::PrintLog("WARNING: the memory limit is too small. It needs at least %lu MB.", 
((EstimateFixedSpace(n, alphabetBits, param.saDcv, param) + minBlockSize * param.threadCnt * sizeof(struct _suffixElem)) / 19 * 20 + 16000000) / 1000000 + 2) ;
    }
    if (param.printLog)
      Utils::PrintLog("Estimated block size: %lu; dcv:%d", param.saBlockSize, param.saDcv) ;
  }

  // T: text
  // n: len(text)
  // firstISA: ISA[0]
  // Returned information is in BWT, firstISA, which are important in the F column. param holds all the other allocated array.
  static void Build(FixedSizeElemArray &T, size_t n, int alphabetSize, 
      FixedSizeElemArray &BWT, size_t &firstISA,
      struct _FMBuilderParam &param)
  {
    size_t i, j ;
    const int threadCnt = MAX(param.threadCnt, (size_t)1) ;
    SuffixArrayGenerator saGenerator ;
    MallocAuxiliaryData(T, T.GetElemLength(), n, param) ; 

    // The suffixes sorted together, which determines the memory usage. 
    size_t batchSize = GetBatchSize(n, param.saBlockSize, threadCnt) ;
    // Use more chunks than threads to balance the load. Smaller chunks are also faster to sort.
    size_t chunkSize = MIN(MAX(batchSize / (4 * threadCnt), (size_t)1), (size_t)1<<21) ;

    uint64_t checkpointTag = 0 ;
    bool initialized = false ;
    if (param.hasCheckpointFile)
    {
      checkpointTag = GetCheckpointTag(T, n, param) ;
      initialized = LoadInitCheckpoint(param, checkpointTag, T, n, saGenerator) ;
      if (initialized && param.printLog)
        Utils::PrintLog("Load %lu chunks from the checkpoint file.", saGenerator.GetChunkCount()) ;
    }
    if (!initialized)
    {
      if (param.printLog)
        Utils::PrintLog("Generate difference cover and chunks.") ;
      saGenerator.Init(T, n, chunkSize, param.saDcv, batchSize, threadCnt) ;
      if (param.hasCheckpointFile)
        SaveInitCheckpoint(param, checkpointTag, saGenerator) ;
    }
    const size_t chunkCnt = saGenerator.GetChunkCount() ;
    if (param.printLog)
      Utils::PrintLog("Found %lu chunks.", chunkCnt) ;

    BWT.Malloc(T.GetElemLength(), n) ;
    firstISA = 0 ;
    size_t lastSA = 0 ; // the last SA from the previous batch
    size_t chunkStart = 0 ;
    if (initialized)
    {
      chunkStart = LoadBwtCheckpoint(param, checkpointTag, BWT, firstISA, lastSA) ;
      if (param.printLog && chunkStart > 0)
        Utils::PrintLog("Load processed data of the first %lu chunks from the checkpoint file.", chunkStart) ;
    }

    if (param.dumpSaFp)
      fwrite(&n, sizeof(size_t), 1, param.dumpSaFp) ;

    std::vector<size_t> selected ;
    for (std::map<size_t, size_t>::iterator iter = param.selectedISA.begin() ;
        iter != param.selectedISA.end() ; ++iter)
      selected.push_back(iter->first) ;

    // Allocate the memory for the largest batch
    size_t maxBatch = 0 ;
    for (i = chunkStart ; i < chunkCnt ; i = j)
    {
      j = GetBatchEnd(saGenerator, i, batchSize) ;
      maxBatch = MAX(maxBatch, saGenerator.GetChunkStart(j) - saGenerator.GetChunkStart(i)) ;
    }
    struct _suffixElem *elems = SuffixArrayGenerator::MallocElems(maxBatch) ;

    // Start the core iterations
    size_t savedChunks = chunkStart ;
    for (i = chunkStart ; i < chunkCnt ; i = j)
    {
      j = GetBatchEnd(saGenerator, i, batchSize) ;
      const size_t batchStart = saGenerator.GetChunkStart(i) ;
      if (param.printLog)
        Utils::PrintLog("Extract and sort %lu suffixes in %lu chunks. (%lu/%lu chunks finished)", 
            saGenerator.GetChunkStart(j) - batchStart, j - i, i, chunkCnt) ;
      saGenerator.ExtractChunks(i, j, selected, threadCnt, elems) ;
      
      std::vector<struct _chunkResult> results(j - i) ;
      std::atomic<size_t> nextChunk(i) ;
      ParallelUtils::RunThreads(threadCnt, [&](int tid)
      {
        size_t c ;
        while ((c = nextChunk.fetch_add(1)) < j)
        {
          struct _suffixElem *chunk = elems + (saGenerator.GetChunkStart(c) - batchStart) ;
          size_t size = saGenerator.GetChunkStart(c + 1) - saGenerator.GetChunkStart(c) ;
          saGenerator.SortChunk(chunk, size, param.precomputeWidth, param.precomputedRange) ;
          ProcessSortedChunk(T, n, chunk, size, saGenerator.GetChunkStart(c), BWT, firstISA, param, results[c - i]) ;
        }
      }) ;

      for (size_t c = i ; c < j ; ++c)
      {
        const struct _chunkResult &result = results[c - i] ;
        size_t start = saGenerator.GetChunkStart(c) ;
        if (start == saGenerator.GetChunkStart(c + 1))
          continue ;
        param.sampledSAMax = MAX(param.sampledSAMax, result.sampledSAMax) ;
        for (size_t k = 0 ; k < result.selectedISA.size() ; ++k)
          param.selectedISA[ result.selectedISA[k].first ] = result.selectedISA[k].second ;
        if (param.maxLcp > 0 && start > 0)
          SetSemiLcpBit(T, n, result.firstSA, lastSA, start, param) ;
        lastSA = result.lastSA ;
      }

      if (param.dumpSaFp)
      {
        for (size_t k = 0 ; k < saGenerator.GetChunkStart(j) - batchStart ; ++k)
        {
          size_t sa = SuffixArrayGenerator::GetPos(elems[k]) ;
          fwrite(&sa, sizeof(sa), 1, param.dumpSaFp) ;
        }
      }

      if (param.hasCheckpointFile && j < chunkCnt && j - savedChunks > chunkCnt / 10)
      {
        SaveBwtCheckpoint(param, checkpointTag, j, BWT, firstISA, lastSA) ;
        savedChunks = j ;
      }
    } // end of the main loop for populating BWTs
    free(elems) ;
    CountToPrecomputedRange(T, n, param) ;
    
    // Fill in the selectedSA from selectedISA.
    for (std::map<size_t, size_t>::iterator iter = param.selectedISA.begin() ;
        iter != param.selectedISA.end(); ++iter)
    {
      param.selectedSA[iter->second] = iter->first ;
    }
    std::map<size_t, size_t>().swap(param.selectedISA) ; // ISA will not be useful
  }

private:
  // The number of suffixes that are sorted at the same time.
  // Each batch needs to go through the text once, which is much faster than sorting.
  // So there is no need to use a large batch if the text is not long.
  static size_t GetBatchSize(size_t n, size_t blockSize, size_t threadCnt)
  {
    size_t ret = MIN(blockSize * threadCnt, MAX((size_t)DIV_CEIL(n, 16), threadCnt<<20)) ;
    return MAX(ret, threadCnt<<12) ;
  }

  // The chunks [i, @return) can be sorted together
  static size_t GetBatchEnd(const SuffixArrayGenerator &saGenerator, size_t i, size_t batchSize)
  {
    size_t j = i + 1 ;
    while (j < saGenerator.GetChunkCount() 
        && saGenerator.GetChunkStart(j + 1) - saGenerator.GetChunkStart(i) <= batchSize)
      ++j ;
    return j ;
  }
} ;
}

#endif
