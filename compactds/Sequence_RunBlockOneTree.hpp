#ifndef _MOURISL_COMPACTDS_SEQUENCE_RUNBLOCKONETREE
#define _MOURISL_COMPACTDS_SEQUENCE_RUNBLOCKONETREE

#include <math.h>

#include "Sequence.hpp"
#include "Sequence_WaveletTree.hpp"

// Split the original sequence into fixed-length blocks,
//   compress the single-run block by reducing it to one character
// This is implemented using a single-wavelet tree. It uses O(m) more bits than a two-wavelet tree implementation.
namespace compactds {
class Sequence_RunBlockOneTree: public Sequence
{
private:
  size_t _b ; // block size
  size_t _blockCnt ;
  Bitvector_Plain _useRunBlock ; // 0-plain sequence, 1-runblock
  Bitvector_Plain *_alphabetRB ; // 0-plain sequence, 1-runblock. for each alphabet
  //size_t **_alphabetBlockPartialSum ;
  Sequence_WaveletTree<Bitvector_Plain> _compressedSeq ;

  // Variables and functions related to automatic block size estimation
  size_t _blockSizeInferLength ; // use this amount of numbers to infer block size

  // Get the total run block compressible length for S[s..e] (inclusive) with block size b
  size_t GetRunBlockLength(const FixedSizeElemArray &S, size_t n, size_t s, size_t e, size_t b)
  {
    size_t i, j ;
    size_t runBlockLen = 0 ;
    for (i = s ; i <= e && i < n ; i += b)
    {
      uint64_t c = S.Read(i) ;
      bool runBlockFlag = true ;
      for (j = i + 1 ; j < i + b && j < n ; ++j)
      {
        if (S.Read(j) != c)
        {
          runBlockFlag = false ;
          break ;
        }
      }
      if (runBlockFlag)
      {
        runBlockLen += (j - i) ;
      }
    }

    return runBlockLen ;
  }

  size_t EstimateSpace(const FixedSizeElemArray &S, size_t n, size_t b, int alphabetBit)
  {
    size_t runBlockLen = 0 ;
    size_t len = _blockSizeInferLength ; 
    size_t testCases = 1024 ; 
    size_t m = 0 ; // Actual number of bases used for estimate space
    
    if (len * testCases >= n)
    {
      runBlockLen = GetRunBlockLength(S, n, 0, n - 1, b) ;
      m = n ;
    }
    else
    {
      size_t i ;
      m = 0 ;
      for (i = 0 ; i < n ; i += DIV_CEIL(n, testCases))
      {
        size_t e = i + len - 1 ;
        if (e >= n)
          e = n - 1 ;
        runBlockLen += GetRunBlockLength(S, n, i, i + len - 1, b) ;
        m += e - i + 1 ;
      }
    }
    size_t runBlockCnt = DIV_CEIL(runBlockLen, b) ;
    if (b > 1)
      return DIV_CEIL(m, b) + (alphabetBit + 1) * (runBlockCnt + m - runBlockLen) ; 
    else
      return alphabetBit * m ; // b==1 will be handled specially
  }

  // Use the same chunks for estimating space to estimate the average run length 
  double EstimateAverageRunLength(const FixedSizeElemArray &S, size_t n)
  {
    size_t len = _blockSizeInferLength ; 
    size_t testCases = 1024 ; 
    size_t m = 0 ; // Actual number of bases used for estimate space

    size_t r = 0 ;
    if (len * testCases >= n)
    {
      size_t i ;
      size_t c = S.Read(0) ;
      for (i = 1 ; i < n ; ++i)
      {
        size_t tmp = S.Read(i) ;
        if (tmp != c)
        {
          ++r ;
          c = tmp ;
        }
      }
      ++r ;
      m = n ;
    }
    else
    {
      size_t i, j ;
      m = 0 ;
      for (i = 0 ; i < n ; i += DIV_CEIL(n, testCases))
      {
        size_t e = i + len - 1 ;
        if (e >= n)
          e = n - 1 ;
        
        size_t c = S.Read(i) ;
        for (j = i + 1 ; j <= e ; ++j)
        {
          size_t tmp = S.Read(j) ;
          if (tmp != c)
          {
            ++r ;
            c = tmp ;
          }
        }
        ++r ;
        m += e - i + 1 ;
      }
    }
    return (double)m / (double)r ;
  }

  // Use the characters from dispersed chunks of size m of S to determine block size
  size_t ComputeBlockSize(const FixedSizeElemArray &S, size_t n, size_t alphabetSize)
  {
    size_t i ;
    int alphabetBit = Utils::Log2Ceil(alphabetSize) ;

    size_t bestSpace = 0 ;
    size_t bestTag = 0 ;
    size_t m = _blockSizeInferLength ;
    for (i = 1 ; i <= m ; i *= 2)
    {
      size_t space = EstimateSpace(S, n, i, alphabetBit) ;
      if (bestSpace == 0 || space < bestSpace)
      {
        bestSpace = space ;
        bestTag = i ;
      }
    }

    if (bestTag <= m)
    {
      size_t space = 0 ;
      if (bestTag >= 2)
      {
        space = EstimateSpace(S, n, bestTag / 2 * 3, alphabetBit) ;
        if (space < bestSpace)
        {
          bestSpace = space ;
          bestTag = bestTag / 2 * 3 ;
        }
      }
      
      size_t testSize = CEIL(sqrt(EstimateAverageRunLength(S, n))) ;
      if (testSize > 2)
      {
        space = EstimateSpace(S, n, testSize, alphabetBit) ;
        if (space < bestSpace)
        {
          bestSpace = space ;
          bestTag = testSize ;
        }
      }
    }
    return bestTag ;
  }

  // Generate the elements from the plain blocks and one element for each run block
  struct CompressedGenerator
  {
    const FixedSizeElemArray &S ;
    const WORD *B ; // whether a block is a run block
    size_t n, b, segmentLen ;

    // f(element)
    template <class Func>
    void operator()(size_t seg, Func f) const
    {
      Generate(seg, [&](WORD c, int isRunBlock) { f(c) ; }) ;
    }

    // f(element, whether it is for a run block)
    template <class Func>
    void Generate(size_t seg, Func f) const
    {
      const size_t end = MIN((seg + 1) * segmentLen, n) ;
      if (b >= n && seg > 0 && Utils::BitRead(B, 0)) // Only one block for all the segments
        return ;
      size_t i, j ;
      for (i = seg * segmentLen ; i < end ; i = j)
      {
        for (j = i ; j < end && !Utils::BitRead(B, j / b) ; j += b)
          ;
        S.ForEach(i, MIN(j, end), [&](WORD c) { f(c, 0) ; }) ;
        for ( ; j < end && Utils::BitRead(B, j / b) ; j += b)
          f(S.Read(j), 1) ;
      }
    }
  } ;

  // Get the positions on the compressed sequence for the batch functions
  void LocateBatch(const size_t *p, int m, int *type, size_t *ci, size_t *remainder) const
  {
    int k ;
    size_t bi[SEQUENCE_BATCH_SIZE] ;
    for (k = 0 ; k < m ; ++k)
    {
      bi[k] = p[k] / _b ;
      _useRunBlock.Prefetch(bi[k]) ;
    }
    for (k = 0 ; k < m ; ++k)
    {
      type[k] = _useRunBlock.Access(bi[k]) ;
      remainder[k] = type[k] == 1 ? p[k] - bi[k] * _b : 0 ;
      ci[k] = p[k] - remainder[k] - (_b - 1) * _useRunBlock.Rank(1, bi[k], /*inclusive=*/0) ;
      _compressedSeq.Prefetch(ci[k]) ;
    }
  }

  // Convert the rank on the compressed sequence to the original sequence, see RankAndTest
  void AddRunBlockBatch(const ALPHABET *c, int m, const int *type, const bool *isC, const size_t *remainder, size_t *rank) const
  {
    int k ;
    int code[SEQUENCE_BATCH_SIZE] ;
    for (k = 0 ; k < m ; ++k)
    {
      code[k] = -1 ;
      if (rank[k] > 0 && (_b < _n || (type[k] == 1 && isC[k])))
      {
        code[k] = _alphabets.Encode(c[k]) ;
        _alphabetRB[code[k]].Prefetch(rank[k] - 1) ;
      }
    }
    for (k = 0 ; k < m ; ++k)
    {
      if (code[k] >= 0)
        rank[k] += _alphabetRB[code[k]].Rank(1, rank[k] - 1) * (_b - 1) ;
      if (type[k] == 1 && isC[k])
        rank[k] = rank[k] - (_b - 1) + remainder[k] ;
    }
  }

  // Split the sequence into segments for the threads. A segment has complete blocks, unless there is only one block.
  // Each WORD of the block indicator only belongs to one segment.
  size_t GetSegmentLength(int threadCnt) const
  {
    size_t len = MAX(DIV_CEIL(_n, 8 * (size_t)threadCnt), (size_t)1<<20) ;
    if (_blockCnt > 1)
      len = DIV_CEIL(len, _b * WORDBITS) * _b * WORDBITS ;
    return len ;
  }

  // Find the run blocks, and mark them on B
  void MarkRunBlocks(const FixedSizeElemArray &S, WORD *B, size_t segmentLen, int threadCnt) const
  {
    if (_blockCnt == 1)
    {
      if (S.IsRun(0, _n))
        Utils::BitSet(B, 0) ;
      return ;
    }
    ParallelUtils::ForEach(DIV_CEIL(_n, segmentLen), threadCnt, [&](size_t seg)
    {
      const size_t end = MIN((seg + 1) * segmentLen, _n) ;
      for (size_t i = seg * segmentLen ; i < end ; i += _b)
        if (S.IsRun(i, MIN(i + _b, _n)))
          Utils::BitSet(B, i / _b) ;
    }) ;
  }

public:
  Sequence_RunBlockOneTree() 
  {
    _b = 0 ;
    _blockSizeInferLength = (1<<10) ; // Up to 1024 by default
  }

  ~Sequence_RunBlockOneTree() 
  {
    Free() ;
  }
  
  void Free()
  {
    if (_n > 0)
    {
      delete[] _alphabetRB ;
      _useRunBlock.Free() ;
      _compressedSeq.Free() ;
      Sequence::Free() ;
    }
  }
 
  void SetBlockSize(size_t b)
  {
    _b = b ;
  }

  void SetExtraParameter(void *p)
  {
    SetBlockSize((size_t)p) ;
  }

  void SetBlockSizeInferLength(size_t l)
  {
    _blockSizeInferLength = l ;
  }
  
  size_t GetSpace() 
  {
    bool inclusive = true ;
    return _space + _alphabets.GetSpace() - sizeof(_alphabets)
      + (inclusive ? sizeof(*this) : 0) ;
  }

  void Init(const FixedSizeElemArray &S, size_t sequenceLength, const ALPHABET *alphabetMap) 
  {
    InitWithThreads(S, sequenceLength, alphabetMap, 1) ;
  }

  void InitWithThreads(const FixedSizeElemArray &S, size_t sequenceLength, const ALPHABET *alphabetMap, int threadCnt) 
  {
    size_t i, j ;

    _n = sequenceLength ;
    size_t alphabetSize = _alphabets.GetSize() ;
    if (alphabetSize == 0)
    {
      _alphabets.InitFromList(alphabetMap, strlen(alphabetMap)) ;
      alphabetSize = _alphabets.GetSize() ;
    }
    if (_b == 0)
      _b = ComputeBlockSize(S, sequenceLength, alphabetSize) ;
    if (_b == 1)
      _b = _n ;
    _blockCnt = DIV_CEIL(_n, _b) ;

    WORD *B = Utils::MallocByBits(_blockCnt) ; // block indicator 
    const size_t segmentLen = GetSegmentLength(threadCnt) ;
    const size_t segmentCnt = DIV_CEIL(_n, segmentLen) ;
    MarkRunBlocks(S, B, segmentLen, threadCnt) ;
    _useRunBlock.SetSelectSpeed(DS_SELECT_SPEED_NO) ;
    _useRunBlock.Init(B, _blockCnt) ;

    // Mark whether each element is for a run block, separately for each alphabet
    const CompressedGenerator generator{S, B, _n, _b, segmentLen} ;
    std::vector< std::vector<size_t> > alphabetCnt(segmentCnt + 1, std::vector<size_t>(alphabetSize, 0)) ; // the number before each segment
    const bool isOneRun = _b == _n && Utils::BitRead(B, 0) ;
    // When there is no run block. we can set alphabetRB as empty 
    //   and let rank9 handle the special case
    const bool useAlphabetRB = _b != _n || isOneRun ;
    if (useAlphabetRB)
    {
      ParallelUtils::ForEach(segmentCnt, threadCnt, [&](size_t seg)
      {
        std::vector<size_t> cnt(alphabetSize, 0) ;
        generator(seg, [&](WORD c) { ++cnt[c] ; }) ;
        alphabetCnt[seg + 1].swap(cnt) ;
      }) ;
      for (i = 0 ; i < segmentCnt ; ++i)
        for (j = 0 ; j < alphabetSize ; ++j)
          alphabetCnt[i + 1][j] += alphabetCnt[i][j] ;
    }
    _alphabetRB = new Bitvector_Plain[alphabetSize] ;
    for (i = 0 ; i < alphabetSize ; ++i)
    {
      _alphabetRB[i].SetSelectSpeed(DS_SELECT_SPEED_NO) ;
      _alphabetRB[i].Malloc(isOneRun && i == S.Read(0) ? _n : alphabetCnt[segmentCnt][i]) ;
    }
    if (useAlphabetRB)
    {
      ParallelUtils::ForEach(segmentCnt, threadCnt, [&](size_t seg)
      {
        std::vector<PackedRangeWriter> writers ;
        writers.reserve(alphabetSize) ;
        for (size_t c = 0 ; c < alphabetSize ; ++c)
          writers.push_back(PackedRangeWriter(_alphabetRB[c].GetData(), 1, alphabetCnt[seg][c])) ;
        generator.Generate(seg, [&](WORD c, int isRunBlock) { writers[c].Add(isRunBlock) ; }) ;
      }) ;
    }
    ParallelUtils::ForEach(alphabetSize, threadCnt, [&](size_t c) { _alphabetRB[c].Init() ; }) ;

    // The sequence that is mixed of runblock comrpessed and uncompressed
    const size_t runBlockCnt = _useRunBlock.Rank(1, _blockCnt) ;
    const bool lastIsRunBlock = Utils::BitRead(B, _blockCnt - 1) ;
    const size_t lastBlockLen = _n - (_blockCnt - 1) * _b ;
    const size_t size = _n - runBlockCnt * (_b - 1) + (lastIsRunBlock ? _b - lastBlockLen : 0) ;
    _compressedSeq.SetSelectSpeed(DS_SELECT_SPEED_NO) ;
    _compressedSeq.InitFromSegments(segmentCnt, generator, size, alphabetMap, threadCnt) ;

    _space = _useRunBlock.GetSpace() - sizeof(_useRunBlock) ;
    for (i = 0 ; i < alphabetSize ; ++i)
      _space += _alphabetRB[i].GetSpace() - sizeof(_alphabetRB[i]) ;
    _space += _compressedSeq.GetSpace() - sizeof(_compressedSeq) ;
    //printf("%d %d %d\n", sizeof(*this), sizeof(_waveletSeq), sizeof(_runBlockSeq)) ;
    
    free(B) ;
  }

  ALPHABET Access(size_t i) const 
  {
    size_t bi = i / _b ;
    size_t r = _useRunBlock.Rank(1, bi, /*inclusive=*/0) ;
    int type = _useRunBlock.Access(bi) ;
    
    // remap i to the compressed string position
    if (type == 1) 
    {
      // if it is in a run block, then move to the "representative" position
      i -= (i % _b) ; 
    }
    i -= (_b - 1) * r ; // Each runblock before introduce _b-1 extra positions
    return _compressedSeq.Access(i) ;
  }

  size_t Rank(ALPHABET c, size_t i, int inclusive = 1) const
  {
    if (!inclusive)
    {
      if (i == 0)
        return 0 ;
      --i ;
    }
    size_t bi = i / _b ;
    size_t r = _useRunBlock.Rank(1, bi, /*inclusive=*/0) ;
    int type = _useRunBlock.Access(bi) ; // is the block containing i a run block or not.
    
    // remap i to the compressed string position
    size_t remainder = 0 ;
    size_t ci = i ; // index on the compressed seq
    if (type == 1) 
    {
      // if it is in a run block, then move to the "representative" position
      remainder = i % _b; 
      ci -= (i % _b) ; 
    }
    ci -= (_b - 1) * r ; // Each runblock before introduce _b-1 extra positions
    
    size_t ret = 0 ;
    bool inRun = false ;
    if (type == 1)
      ret = _compressedSeq.RankAndTest(c, ci, inRun) ;
    else
      ret = _compressedSeq.Rank(c, ci) ;
    if (ret > 0 && (_b < _n || inRun) )// The second condition will handle the case when we _b==_n and everything is compressed.
      // ret is 1-based rank value, so need to -1 to get the index in the _alphabetRB
      ret += _alphabetRB[ _alphabets.Encode(c) ].Rank(1, ret - 1) * (_b - 1) ; 
    if (inRun) // inRun can only be true when type==1
      ret = ret - (_b - 1) + remainder ;
    //printf("%c %lu %lu %lu %lu. %lu %d %d\n", c, _alphabets.Encode(c), i, ci, ret, remainder, type, inRun) ;
    return ret ;
  }

  // Always inclusive
  size_t RankAndTest(ALPHABET c, size_t i, bool &isC) const
  {
    size_t bi = i / _b ;
    size_t r = _useRunBlock.Rank(1, bi, /*inclusive=*/0) ;
    int type = _useRunBlock.Access(bi) ; // is the block containing i a run block or not.
    
    // remap i to the compressed string position
    size_t remainder = 0 ;
    size_t ci = i ; // index on the compressed seq
    if (type == 1) 
    {
      // if it is in a run block, then move to the "representative" position
      remainder = i % _b; 
      ci -= (i % _b) ; 
    }
    ci -= (_b - 1) * r ; // Each runblock before introduce _b-1 extra positions
    
    size_t ret = 0 ;
    bool inRun = false ;
    if (type == 1)
    {
      ret = _compressedSeq.RankAndTest(c, ci, inRun) ;
      isC = inRun ; 
    }
    else
      ret = _compressedSeq.RankAndTest(c, ci, isC) ;
    
    if (ret > 0 && (_b < _n || inRun) )// The second condition will handle the case when we _b==_n and everything is compressed.
      // ret is 1-based rank value, so need to -1 to get the index in the _alphabetRB
      ret += _alphabetRB[ _alphabets.Encode(c) ].Rank(1, ret - 1) * (_b - 1) ; 
    if (inRun) // inRun can only be true when type==1
      ret = ret - (_b - 1) + remainder ;

    return ret ;
  }

  size_t InverseSelect(size_t i, ALPHABET &c) const
  {
    size_t bi = i / _b ;
    size_t r = _useRunBlock.Rank(1, bi, /*inclusive=*/0) ;
    int type = _useRunBlock.Access(bi) ; // is the block containing i a run block or not.
    
    // remap i to the compressed string position
    size_t remainder = 0 ;
    size_t ci = i ; // index on the compressed seq
    if (type == 1) 
    {
      // if it is in a run block, then move to the "representative" position
      remainder = i % _b; 
      ci -= (i % _b) ; 
    }
    ci -= (_b - 1) * r ; // Each runblock before introduce _b-1 extra positions
    
    size_t ret = 0 ;
    ret = _compressedSeq.InverseSelect(ci, c) ;
    
    if (ret > 0 && (_b < _n || type == 1) ) // The second condition will handle the case when we _b==_n and everything is compressed.
      // ret is 1-based rank value, so need to -1 to get the index in the _alphabetRB
      ret += _alphabetRB[ _alphabets.Encode(c) ].Rank(1, ret - 1) * (_b - 1) ; 
    if (type == 1) // inRun can only be true when type==1
      ret = ret - (_b - 1) + remainder ;

    return ret ;
  }

  void RankAndTestBatch(const ALPHABET *c, const size_t *p, int m, size_t *rank, bool *isC) const
  {
    int type[SEQUENCE_BATCH_SIZE] ;
    size_t ci[SEQUENCE_BATCH_SIZE] = {0} ;
    size_t remainder[SEQUENCE_BATCH_SIZE] ;
    LocateBatch(p, m, type, ci, remainder) ;
    _compressedSeq.RankAndTestBatch(c, ci, m, rank, isC) ;
    AddRunBlockBatch(c, m, type, isC, remainder, rank) ;
  }

  void InverseSelectBatch(const size_t *p, int m, size_t *rank, ALPHABET *c) const
  {
    int type[SEQUENCE_BATCH_SIZE] ;
    size_t ci[SEQUENCE_BATCH_SIZE] = {0} ;
    size_t remainder[SEQUENCE_BATCH_SIZE] ;
    bool isC[SEQUENCE_BATCH_SIZE] ;
    LocateBatch(p, m, type, ci, remainder) ;
    _compressedSeq.InverseSelectBatch(ci, m, rank, c) ;
    for (int k = 0 ; k < m ; ++k)
      isC[k] = true ;
    AddRunBlockBatch(c, m, type, isC, remainder, rank) ;
  }

  size_t Select(ALPHABET c, size_t i) const
  {
    return 0 ;
  }

  void Decompress(FixedSizeElemArray &S)
  {
    S.Free() ;
    
    size_t i, j, k ;
    size_t csIdx = 0 ; // Index for compressedSeq
    size_t alphabetBit = Utils::Log2Ceil(_alphabets.GetSize()) ;
    S.Malloc(alphabetBit, _n) ;
    for (i = 0 ; i < _n ; i += _b)
    {
      size_t elemPerWord = size_t(WORDBITS/alphabetBit) ; // each word can hold this number of elements  
      WORD w = 0 ;
      if (_useRunBlock.Access(i / _b) == 1)
      {
        WORD c = _alphabets.Encode(_compressedSeq.Access(csIdx)) ;
        for (j = i ; j < i + _b && j < _n ; )
        {
          w = 0 ;
          for (k = j ; k < j + elemPerWord && k < i + _b && k < _n; ++k)
          {
            w |= (c << ((k - j) * alphabetBit)) ; 
          }
          S.PackWrite(j, w, k - j) ;
          j = k ;
        }
        ++csIdx ;     
      }
      else
      {
        for (j = i ; j < i + _b && j < _n ;)
        {
          w = 0 ;
          for (k = j ; k < j + elemPerWord && k < i + _b && k < _n ; ++k, ++csIdx)
          {
            WORD c = _alphabets.Encode(_compressedSeq.Access(csIdx)) ;
            w |= (c << ((k - j) * alphabetBit)) ;
          }
          S.PackWrite(j, w, k - j) ;
          j = k ;
        }
      }
    }
  }

  void Save(FILE *fp)
  {
    Sequence::Save(fp) ;
    SAVE_VAR(fp, _b) ;
    SAVE_VAR(fp, _blockCnt) ;
    _useRunBlock.Save(fp) ;
    size_t alphabetSize = _alphabets.GetSize() ;
    size_t i ;
    for (i = 0 ; i < alphabetSize ; ++i)
      _alphabetRB[i].Save(fp) ;
    _compressedSeq.Save(fp) ;
  }

  void Load(FILE *fp)
  {
    Free() ;
    
    Sequence::Load(fp) ;
    LOAD_VAR(fp, _b) ;
    LOAD_VAR(fp, _blockCnt) ;
    _useRunBlock.Load(fp) ;
    size_t alphabetSize = _alphabets.GetSize() ;
    size_t i ;
    _alphabetRB = new Bitvector_Plain[alphabetSize] ;
    for (i = 0 ; i < alphabetSize ; ++i)
      _alphabetRB[i].Load(fp) ;
    _compressedSeq.Load(fp) ;
  }
  
  void PrintStats()
  {
    Utils::PrintLog("Sequence_RunBlockOneTree: total_length: %lu block_size: %lu runBlock_block: %lu",
        _n, _b, _useRunBlock.Rank(1, _blockCnt - 1)) ;
    _compressedSeq.PrintStats() ;
  }
} ;
}

#endif
