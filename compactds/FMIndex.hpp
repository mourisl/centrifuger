#ifndef _MOURISL_COMPACTDS_FM_INDEX
#define _MOURISL_COMPACTDS_FM_INDEX

#include <stdio.h>

#include "Sequence.hpp"
#include "Alphabet.hpp"
#include "FixedSizeElemArray.hpp"
#include "FMBuilder.hpp"
#include "ParallelUtils.hpp"

// Auxiliary data, other than the BWT and F (alphabet partial sum), for FM index
// Should be directly initalized through FMBuilderParam, simplifies the parameter passing
namespace compactds {
struct _FMIndexAuxData 
{
  size_t n ; // the length of the text

  int sampleStrategy ; // 0: index sampling
  int sampleRate ;
  size_t sampleSize ;
  FixedSizeElemArray sampledSA ;

  // precomputedRange: the BWT range for a prefix of size param.precomputeWidth
  //                  The pair format is (the start position, and the length of the range).
  //                  The advantage is that we can easily tell whether a range is empty.
  size_t precomputeWidth ;
  size_t precomputeSize ;
  std::pair<size_t, size_t> *precomputedRange ;

  size_t maxLcp ; // only consider LCP up to this point
  WORD *semiLcpGreater ; // The LCP is between current suffix and its previous one
  WORD *semiLcpEqual ;

  size_t adjustedSA0 ;
  std::map<size_t, size_t> selectedSA ; // SAs for speical purposes: e.g. boundary of genomes 
  WORD *selectedSAFilter ; // Quick test whether a SA could be selectedSA 
  int selectedSAFilterSampleRate ;

  bool hasEndMarker ; // the first alphabet is to mark the end of a sequence/genome
  FixedSizeElemArray endMarkerSA ;  

  bool printLog ;

  _FMIndexAuxData()
  {
    sampleStrategy = 0 ;
    sampleRate = 0 ;
    sampleSize = 0 ;
    precomputeWidth = 0 ;
    precomputeSize = 0 ;
    precomputedRange = NULL ;
    
    maxLcp = 0 ;
    semiLcpGreater = NULL ;
    semiLcpEqual = NULL ;

    adjustedSA0 = 0 ;
    selectedSAFilter = NULL ;
    selectedSAFilterSampleRate = 1024 ;

    hasEndMarker = false ;

    printLog = true ;
  }

  ~_FMIndexAuxData()
  {
    // NOTE: has to be explicitly called through Free to release the memory.
  } ;

  void Free()
  {
    sampledSA.Free() ;
    
    if (precomputedRange)
    {
      free(precomputedRange) ;
      precomputedRange = NULL ;
    }

    if (semiLcpGreater)
    {
      free(semiLcpGreater) ;
      free(semiLcpEqual) ;
      semiLcpGreater = NULL ;
      semiLcpEqual = NULL ;
    }

    if (selectedSA.size() > 0)
    {
      selectedSA.clear() ;
      free(selectedSAFilter) ;
    }

    if (hasEndMarker)
    {
      endMarkerSA.Free() ;
    }
  }

  void Save(FILE *fp) 
  {
    SAVE_VAR(fp, n) ;
    SAVE_VAR(fp, sampleStrategy) ;
    SAVE_VAR(fp, sampleRate) ;
    SAVE_VAR(fp, sampleSize) ;
    SAVE_VAR(fp, precomputeWidth) ;
    SAVE_VAR(fp, precomputeSize) ;
    SAVE_VAR(fp, adjustedSA0) ;

    sampledSA.Save(fp) ;
    SAVE_ARR(fp, precomputedRange, precomputeSize) ;

    SAVE_VAR(fp, maxLcp) ;
    if (maxLcp > 0)
    {
      fwrite(semiLcpGreater, sizeof(*semiLcpGreater), Utils::BitsToWords(n), fp) ;
      fwrite(semiLcpEqual, sizeof(*semiLcpEqual), Utils::BitsToWords(n), fp) ;
    }

    // For speical SAs
    size_t tmpSize = selectedSA.size() ;
    SAVE_VAR(fp, tmpSize) ;
    SAVE_VAR(fp, selectedSAFilterSampleRate) ;
    for (std::map<size_t, size_t>::iterator iter = selectedSA.begin() ;
        iter != selectedSA.end() ; ++iter)
    {
      size_t pair[2] = {iter->first, iter->second} ;
      fwrite(pair, sizeof(size_t), 2, fp) ;
    }

    SAVE_VAR(fp, hasEndMarker) ;
    if (hasEndMarker)
      endMarkerSA.Save(fp) ;
  }

  void Load(FILE *fp)
  {
    Free() ;
    size_t i ;

    LOAD_VAR(fp, n) ;
    LOAD_VAR(fp, sampleStrategy) ;
    LOAD_VAR(fp, sampleRate) ;
    LOAD_VAR(fp, sampleSize) ;
    LOAD_VAR(fp, precomputeWidth) ;
    LOAD_VAR(fp, precomputeSize) ;
    LOAD_VAR(fp, adjustedSA0) ;

    sampledSA.Load(fp) ; 
    precomputedRange = (std::pair<size_t, size_t> *)Utils::MallocHuge(
        sizeof(std::pair<size_t, size_t>) * precomputeSize) ;
    LOAD_ARR(fp, precomputedRange, precomputeSize) ;

    LOAD_VAR(fp, maxLcp) ;
    if (maxLcp > 0)
    {
      semiLcpGreater = Utils::MallocByBits(n) ;
      semiLcpEqual = Utils::MallocByBits(n) ;
      fread(semiLcpGreater, sizeof(*semiLcpGreater), Utils::BitsToWords(n), fp) ;
      fread(semiLcpEqual, sizeof(*semiLcpEqual), Utils::BitsToWords(n), fp) ;
    }

    size_t tmpSize = 0 ;
    LOAD_VAR(fp, tmpSize) ;
    LOAD_VAR(fp, selectedSAFilterSampleRate) ;
    if (tmpSize > 0)
    {
      selectedSAFilter = Utils::MallocByBits(DIV_CEIL(n, selectedSAFilterSampleRate)) ; 
      for (i = 0 ; i < tmpSize ; ++i)
      {
        size_t pair[2] ;
        fread(pair, sizeof(size_t), 2, fp) ;
        selectedSA[pair[0]] = pair[1] ;
        Utils::BitSet(selectedSAFilter, pair[0] / selectedSAFilterSampleRate) ;
      }
    }

    if (LOAD_VAR(fp, hasEndMarker) == 0) // This is mainly for backward compatbility of Centrifuger index
    {
      hasEndMarker = false ;
    }

    if (hasEndMarker)
      endMarkerSA.Load(fp) ;
  }
} ;

// The state of a backward search in FMIndex::BackwardSearchBatch
struct _backwardSearchTask
{
  const char *s ;
  size_t m ; // search from s[m - 1] to s[0]
  // The result, the same as in FMIndex::BackwardSearch
  size_t l ;
  size_t sp, ep ;

  int stage ; // 0: start, 1: precomputedRange is prefetched, 2: extension, 3: the last extension failed, -1: finished. Set by BackwardSearchBatch
  WORD initW ;
} ;

template <class SeqClass>
class FMIndex
{
private:
  SeqClass _BWT ;
  size_t _n ;
  Alphabet _alphabets ; // May handle more complex mapping, e.g. Huffman coding
  Alphabet _plainAlphabetCoder ; // for plain mapping, important for partial sum access
  size_t *_plainAlphabetPartialSum ;
  size_t _plainAlphabetBits ; // Needed for coding index accessing precomputedRange
  size_t _firstISA ; // ISA[0]
  ALPHABET _lastChr ; // last character in the original text 
  
  // @return: whether SA[i] information is stored
  // the SA information is returned through the reference sa 
  bool GetSampledSA(size_t i, size_t &sa)
  {
    if (i == _firstISA)
    {
      sa = _auxData.adjustedSA0 ;
      return true ;
    }
    else if (_auxData.hasEndMarker && i < _auxData.endMarkerSA.GetSize()) // The order matters, we have some special treatment for the end marker that actually store the information for the next character. If the modular test goes first, it will return a wrong value.
    {
      sa = _auxData.endMarkerSA[i] ; 
      return true ;
    }
    else if (i % _auxData.sampleRate == 0)
    {
      sa = _auxData.sampledSA[i / _auxData.sampleRate] ;
      return true ;
    }
    else if (_auxData.selectedSAFilter)
    {
      if (Utils::BitRead(_auxData.selectedSAFilter,  i / _auxData.selectedSAFilterSampleRate)
          && (_auxData.selectedSA.find(i) != _auxData.selectedSA.end()))
      {
        sa = _auxData.selectedSA[i] ;
        return true ;
      }
    }
  
    return false ;
  }

  // Move the task to the next stage that needs memory access. 
  // @return: false if the search is finished
  bool PrepareSearchStep(struct _backwardSearchTask &t) const
  {
    size_t i ;
    const size_t width = _auxData.precomputeWidth ;
    if (t.stage == 0)
    {
      t.l = 0 ;
      t.sp = 1 ;
      t.ep = 0 ;
      if (t.m < width)
        return false ;
      t.initW = 0 ;
      for (i = 0 ; i < width ; ++i)
      {
        const char ch = t.s[t.m - 1 - i] ;
        if (!_alphabets.IsIn(ch))
        {
          t.l = i ;
          return false ;
        }
        t.initW = (t.initW << _plainAlphabetBits) | _plainAlphabetCoder.Encode(ch) ;
      }
      CACHE_PREFETCH(_auxData.precomputedRange + t.initW) ;
      t.stage = 1 ;
      return true ;
    }
    else if (t.stage == 3) // The extension failed
      return false ;

    if (t.l == 0 && width == 0)
    {
      t.sp = 0 ;
      t.ep = _n - 1 ;
    }
    else if (t.l == 0) // stage 2 without the initial range
    {
      const std::pair<size_t, size_t> &range = _auxData.precomputedRange[t.initW] ;
      if (range.second == 0)
      {
        t.l = width - 1 ;
        return false ;
      }
      t.sp = range.first ;
      t.ep = range.first + range.second - 1 ;
      t.l = width ;
    }
    return t.l < t.m && _alphabets.IsIn(t.s[t.m - 1 - t.l]) ;
  }
public:
  struct _FMIndexAuxData _auxData ; // the data used for locate operation
  
  FMIndex() 
  {
    _n = 0 ;
  }
  
  ~FMIndex() 
  {
    Free() ;
  }
  
  void SetAlphabetCode(const Alphabet &a)
  {
    _alphabets = a ;  
  }

  // This function might be too generic..
  void SetSequenceExtraParameter(void *p)
  {
    _BWT.SetExtraParameter(p) ;
  }

  SeqClass *GetBWT()
  {
    return &_BWT ;
  }

  void Free()
  {
    if (_n > 0)
    {
      _n = 0 ;
      free(_plainAlphabetPartialSum) ;
      _auxData.Free() ;
    }
  }

  void InitAuxData(struct _FMBuilderParam &builderParam)
  {
    _auxData.n = builderParam.n ;
  
    _auxData.sampleRate = builderParam.sampleRate ;
    _auxData.sampleSize = builderParam.sampleSize ;
    _auxData.sampleStrategy = builderParam.sampleStrategy ;
    //_auxData.sampledSA = builderParam.sampledSA ;
    _auxData.sampledSA.InitFromArray(0, builderParam.sampledSA, _auxData.sampleSize) ;
    free(builderParam.sampledSA) ;
    
    if (builderParam.hasEndMarker)
    {
      _auxData.hasEndMarker = true ;
      _auxData.endMarkerSA.InitFromArray(0, builderParam.endMarkerSA, builderParam.endMarkerCnt) ;
      free(builderParam.endMarkerSA) ;
    }

    _auxData.precomputeWidth = builderParam.precomputeWidth ;
    _auxData.precomputeSize = builderParam.precomputeSize ;
    _auxData.precomputedRange = builderParam.precomputedRange ;

    _auxData.maxLcp = builderParam.maxLcp ;
    _auxData.semiLcpGreater = builderParam.semiLcpGreater ; 
    _auxData.semiLcpEqual = builderParam.semiLcpEqual ;

    _auxData.adjustedSA0 = builderParam.adjustedSA0 ;

    if (builderParam.selectedSA.size() > 0)
    {
      _auxData.selectedSAFilter = Utils::MallocByBits(DIV_CEIL(_auxData.n, 
            _auxData.selectedSAFilterSampleRate)) ; 
      
      _auxData.selectedSA = builderParam.selectedSA ;
      for (std::map<size_t, size_t>::iterator iter = _auxData.selectedSA.begin() ;
                    iter != _auxData.selectedSA.end(); ++iter)
      {
        Utils::BitSet(_auxData.selectedSAFilter, 
            iter->first / _auxData.selectedSAFilterSampleRate) ;
      }
    }
  }

  void Init(FixedSizeElemArray &BWT, size_t n,
    size_t firstISA, struct _FMBuilderParam& builderParam, 
    const ALPHABET *alphabetMapping, int alphabetSize)
  {
    size_t i ;
    
    _plainAlphabetCoder.InitFromList(alphabetMapping, alphabetSize) ; // The input BWT string should be also plain coded in the same fashion
    _plainAlphabetBits = Utils::Log2Ceil(alphabetSize) ;
    
    if (_alphabets.GetSize() == 0)
      _alphabets.InitFromList(alphabetMapping, alphabetSize) ;
    
    // Auxiliary data structures
    _n = n ;
    _firstISA = firstISA ;
    _lastChr = alphabetMapping[ BWT.Read(firstISA) ] ;
    InitAuxData(builderParam) ;

    // L list
    _BWT.SetAlphabet(_alphabets) ;
    _BWT.InitWithThreads(BWT, n, alphabetMapping, builderParam.threadCnt) ;
    if (_auxData.printLog)
      _BWT.PrintStats() ;

    // F list
    _plainAlphabetPartialSum = (size_t *)calloc(alphabetSize + 1,
        sizeof(*_plainAlphabetPartialSum)) ;
    const size_t segmentLen = 1<<22 ;
    ParallelUtils::ForEach(DIV_CEIL(n, segmentLen), builderParam.threadCnt, [&](size_t seg)
    {
      std::vector<size_t> cnt(1ull<<BWT.GetElemLength(), 0) ;
      BWT.ForEach(seg * segmentLen, MIN((seg + 1) * segmentLen, n), [&](WORD c) { ++cnt[c] ; }) ;
      for (int c = 0 ; c < alphabetSize ; ++c)
        __atomic_fetch_add(_plainAlphabetPartialSum + c, cnt[c], __ATOMIC_RELAXED) ;
    }) ;
    for (i = 1 ; (int)i < alphabetSize ; ++i)
      _plainAlphabetPartialSum[i] += _plainAlphabetPartialSum[i - 1] ;
    for (i = alphabetSize ; i >= 1 ; --i)
      _plainAlphabetPartialSum[i] = _plainAlphabetPartialSum[i - 1] ;
    _plainAlphabetPartialSum[0] = 0 ;
  }

  size_t Rank(ALPHABET c, size_t p, int inclusive = 1)
  {
    size_t ret = _BWT.Rank(c, p, inclusive) ;
    // Since we do not use $, the last character in the original string 
    //   will be moved to the _firstISA instead of the first position
    //   We need to move this back
    // Potential future refactoring: appending an A to the end of the string
    if (c == _lastChr && (p < _firstISA || (!inclusive && p == _firstISA)))
      ++ret ;
    return ret ;
  }

  // Always inclusive for this case.
  size_t RankAndTest(ALPHABET c, size_t p, bool &isC)
  {
    size_t ret = _BWT.RankAndTest(c, p, isC) ;
    if (c == _lastChr && p < _firstISA)
      ++ret ;
    if (p == _firstISA)
      isC = false ;
    return ret ;
  }

  size_t InverseSelect(size_t p, ALPHABET &c)
  {
    size_t ret = _BWT.InverseSelect(p, c) ;
    if (c == _lastChr && p < _firstISA)
      ++ret ;
    return ret ;
  }

  void PairRank(ALPHABET c, size_t i, size_t j, int inclusivei, int inclusivej, size_t &ri, size_t &rj)
  {
    _BWT.PairRank(c, i, j, inclusivei, inclusivej, ri, rj) ;
    if (c == _lastChr)
    {
      if (i < _firstISA || (!inclusivei && i == _firstISA))
        ++ri ;
      if (j < _firstISA || (!inclusivej && j == _firstISA))
        ++rj ;
    }
  }

  void BackwardExtend(ALPHABET c, size_t sp, size_t ep, 
      size_t &nextSp, size_t &nextEp)
  {
    size_t offset = _plainAlphabetPartialSum[ _plainAlphabetCoder.Encode(c) ] ;

    if (sp != ep)
    {
      //printf("%c: %d %d %d. %d %d\n", c, offset, sp, ep, _BWT.Rank(c, sp, 0),
      //    _BWT.Rank(c, ep)) ;
      // Need minus 1 here because the return of Rank is 1-based.
      nextSp = offset + Rank(c, sp, /*inclusive=*/0) + 1 - 1 ;

      // TODO: Fix a potential issue of underflow.
      //       Now it is handled by out side
      nextEp = offset + Rank(c, ep) - 1 ;
    }
    else
    {
      bool isC ;
      nextEp = offset + RankAndTest(c, ep, isC) - 1;
      if (isC)
        nextSp = nextEp ;
      else
        nextSp = nextEp + 1 ; // Force end.
      //nextEp = nextSp + ((_BWT.Access(ep) == c) ? 0 : -1) ;
    }

  }

  // This one is essentially LF mapping 
  size_t BackwardExtend(ALPHABET c, size_t p)
  {
    size_t offset = _plainAlphabetPartialSum[ _plainAlphabetCoder.Encode(c) ] ;
    return offset + Rank(c, p) - 1 ;
  }

  // Backward extend for the index p based on the character at BWT[p]
  size_t BackwardExtend(size_t p)
  {
    ALPHABET c ;
    size_t rank = InverseSelect(p, c) ;
    size_t offset = _plainAlphabetPartialSum[ _plainAlphabetCoder.Encode(c) ] ;
    return offset + rank - 1 ;
  }

  size_t GetBackwardSearchInitialRange(char *s, size_t m, size_t &sp, size_t &ep)
  {
    size_t i ;
    if (_auxData.precomputeWidth > 0)
    {
      WORD initW = 0 ;
      for (i = 0 ; i < _auxData.precomputeWidth ; ++i)
      {
        if (!_alphabets.IsIn(s[m - 1 - i]))
        {
          sp = 1 ;
          ep = 0 ;
          return i ;
        }
        initW = (initW << _plainAlphabetBits) | (_plainAlphabetCoder.Encode(s[m - 1 - i])) ;
      }
      
      if (_auxData.precomputedRange[initW].second == 0)
      {
        sp = 1 ;
        ep = 0 ;
        return _auxData.precomputeWidth - 1 ;
      }

      sp = _auxData.precomputedRange[initW].first ;
      ep = sp + _auxData.precomputedRange[initW].second - 1 ;
      return _auxData.precomputeWidth ;
    }
    else
    {
      sp = 0 ;
      ep = _n - 1 ;
      return 0 ;    
    }
  }

  // The function to search super maximal exact matches (defined in Heng Li, 2012) 
  //  on the read with just BWT. 
  // minL: minimum MEM to consider
  // readRange: the coordinate [x, y] on s correspond to an MEM
  // bwtRange: the bwt range [sp, ep] correspond to an MEM
  // The order is sorted by read end, 
  // @return: number of MEM found
  size_t SearchSuperMEM(char *s, size_t m, size_t minL, std::vector<std::pair<size_t, size_t> > &readRange, std::vector<std::pair<size_t, size_t> > &bwtRange)
  {
    size_t i ;
    if (minL < _auxData.precomputeWidth)
      minL = _auxData.precomputeWidth ;

    readRange.clear() ;
    bwtRange.clear() ;

    size_t *readEnd = (size_t *)malloc(sizeof(*readEnd) * m);
    size_t *length = (size_t *)malloc(sizeof(*length) * m);
    size_t *sp = (size_t *)malloc(sizeof(*sp) * m) ;
    size_t *ep = (size_t *)malloc(sizeof(*ep) * m) ;
    size_t cnt ;

    cnt = 0 ;
    for (i = m - 1 ; i >= minL - 1 && i < m ; --i)
    {
      readEnd[cnt] = i ;
      
      size_t l, localSp, localEp ;
      l = BackwardSearch(s, i + 1, localSp, localEp) ;
      if (l < minL)
        continue ;
      
      if (cnt == 0 || l + (readEnd[cnt - 1] - i) > length[cnt - 1]) 
      {
        length[cnt] = l ;
        sp[cnt] = localSp ;
        ep[cnt] = localEp ;
        ++cnt ;
      }
    }
    
    for (i = 0 ; i < cnt ; ++i)
    {
      std::pair<size_t, size_t> np ;
      np.first = readEnd[i] ;
      np.second = readEnd[i] + 1 - length[i] ;
      readRange.push_back(np) ;

      np.first = sp[i] ;
      np.second = ep[i] ;
      bwtRange.push_back(np) ;
    }

    free(readEnd) ;
    free(length) ;
    free(sp) ;
    free(ep) ;

    return readRange.size() ;
  }

  // m: length of s
  // Return the [sp, ep] through the option, and the length of matched suffix in size_t
  size_t BackwardSearch(char *s, size_t m, size_t &sp, size_t &ep)
  {
    if (m < _auxData.precomputeWidth)
      return 0 ;

    size_t l = GetBackwardSearchInitialRange(s, m, sp, ep) ;
    if (l < _auxData.precomputeWidth)
      return l ;

    size_t nextSp = sp ;
    size_t nextEp = ep ;
    while (l < m)
    {
      if (!_alphabets.IsIn(s[m - 1 - l]))
        break ;
      BackwardExtend(s[m - 1 - l], sp, ep, nextSp, nextEp) ;
      if ( nextSp > nextEp || nextEp > _n)
        break ;
      sp = nextSp ;
      ep = nextEp ;
      ++l ;
    }
    return l ;
  }

  // @return: the value of the sampled SA for BWT[i]
  //          l is the offset between 
  size_t BackwardToSampledSA(size_t i, size_t &l)
  {
    l = 0 ;
    size_t ret = 0 ;
    while (!GetSampledSA(i, ret))
    {
      i = BackwardExtend(i) ;
      ++l ;
    }
    return ret ;
  }

  // Run BackwardSearch for many strings together, so the cache misses can be served at the same time.
  // finish(i): called when tasks[i] has the result. Return true if tasks[i].m has a new value for another search.
  template <class Func>
  void BackwardSearchBatch(struct _backwardSearchTask *tasks, size_t taskCnt, Func finish) const
  {
    const int maxActive = SEQUENCE_BATCH_SIZE / 2 ; // A task can have two rank queries
    int active[SEQUENCE_BATCH_SIZE / 2] ; 
    int activeCnt = 0 ;
    size_t nextTask = 0 ;
    
    ALPHABET c[SEQUENCE_BATCH_SIZE] ;
    size_t p[SEQUENCE_BATCH_SIZE] ;
    size_t rank[SEQUENCE_BATCH_SIZE] ;
    bool isC[SEQUENCE_BATCH_SIZE] ;
    while (1)
    {
      int i ;
      for ( ; activeCnt < maxActive && nextTask < taskCnt ; ++nextTask, ++activeCnt)
      {
        tasks[nextTask].stage = 0 ;
        active[activeCnt] = nextTask ;
      }
      if (activeCnt == 0)
        break ;

      // Collect the rank queries. The finished tasks are removed.
      int queryCnt = 0 ;
      int keptCnt = 0 ;
      for (i = 0 ; i < activeCnt ; ++i)
      {
        struct _backwardSearchTask &t = tasks[active[i]] ;
        while (!PrepareSearchStep(t))
        {
          if (!finish(active[i]))
          {
            t.stage = -1 ;
            break ;
          }
          t.stage = 0 ;
        }
        if (t.stage == -1)
          continue ;
        active[keptCnt] = active[i] ;
        ++keptCnt ;
        if (t.stage == 2)
        {
          const ALPHABET ch = t.s[t.m - 1 - t.l] ;
          if (t.sp != t.ep && t.sp > 0)
          {
            c[queryCnt] = ch ;
            p[queryCnt] = t.sp - 1 ;
            ++queryCnt ;
          }
          c[queryCnt] = ch ;
          p[queryCnt] = t.ep ;
          ++queryCnt ;
        }
      }
      activeCnt = keptCnt ;
      _BWT.RankAndTestBatch(c, p, queryCnt, rank, isC) ;

      // Update the ranges in the same order, see BackwardExtend
      int q = 0 ;
      for (i = 0 ; i < activeCnt ; ++i)
      {
        struct _backwardSearchTask &t = tasks[active[i]] ;
        if (t.stage != 2)
        {
          t.stage = 2 ; // The precomputed range is ready in the next round
          t.l = 0 ;
          continue ;
        }
        const ALPHABET ch = t.s[t.m - 1 - t.l] ;
        const size_t offset = _plainAlphabetPartialSum[ _plainAlphabetCoder.Encode(ch) ] ;
        size_t nextSp, nextEp ;
        if (t.sp != t.ep)
        {
          size_t r = 0 ;
          if (t.sp > 0)
          {
            r = rank[q] ;
            ++q ;
          }
          nextSp = offset + r + (ch == _lastChr && t.sp <= _firstISA ? 1 : 0) ;
          nextEp = offset + rank[q] + (ch == _lastChr && t.ep < _firstISA ? 1 : 0) - 1 ;
        }
        else
        {
          nextEp = offset + rank[q] + (ch == _lastChr && t.ep < _firstISA ? 1 : 0) - 1 ;
          nextSp = isC[q] && t.ep != _firstISA ? nextEp : nextEp + 1 ;
        }
        ++q ;
        if (nextSp > nextEp || nextEp > _n)
          t.stage = 3 ; 
        else
        {
          t.sp = nextSp ;
          t.ep = nextEp ;
          ++t.l ;
        }
      }
    }
  }

  // Run BackwardToSampledSA for many positions together.
  void BackwardToSampledSABatch(const size_t *positions, size_t cnt, size_t *sa)
  {
    const int maxActive = SEQUENCE_BATCH_SIZE / 2 ;
    size_t owner[SEQUENCE_BATCH_SIZE] ;
    size_t p[SEQUENCE_BATCH_SIZE] ;
    size_t rank[SEQUENCE_BATCH_SIZE] ;
    ALPHABET c[SEQUENCE_BATCH_SIZE] ;
    // The ones reached sampledSA, which are prefetched and will be read in the next round
    size_t sampledOwner[SEQUENCE_BATCH_SIZE] ;
    size_t sampledIdx[SEQUENCE_BATCH_SIZE] ; 
    int sampledCnt = 0 ;
    int activeCnt = 0 ;
    size_t next = 0 ;
    const size_t sampleRate = _auxData.sampleRate ;
    const bool sampleRateIsPower2 = (sampleRate & (sampleRate - 1)) == 0 ;
    while (next < cnt || activeCnt > 0)
    {
      int i ;
      for ( ; activeCnt < maxActive && next < cnt ; ++next, ++activeCnt)
      {
        owner[activeCnt] = next ;
        p[activeCnt] = positions[next] ;
      }

      int newSampledCnt = 0 ;
      int keptCnt = 0 ;
      for (i = 0 ; i < sampledCnt ; ++i)
        sa[sampledOwner[i]] = _auxData.sampledSA.Read(sampledIdx[i]) ;
      for (i = 0 ; i < activeCnt ; ++i)
      {
        if (sampleRateIsPower2 && (p[i] & (sampleRate - 1)) == 0
            && p[i] != _firstISA && !_auxData.hasEndMarker) // the common case of GetSampledSA
        {
          sampledOwner[newSampledCnt] = owner[i] ;
          sampledIdx[newSampledCnt] = p[i] / sampleRate ;
          _auxData.sampledSA.Prefetch(sampledIdx[newSampledCnt]) ;
          ++newSampledCnt ;
        }
        else if (!GetSampledSA(p[i], sa[owner[i]]))
        {
          owner[keptCnt] = owner[i] ;
          p[keptCnt] = p[i] ;
          ++keptCnt ;
        }
      }
      sampledCnt = newSampledCnt ;
      activeCnt = keptCnt ;

      _BWT.InverseSelectBatch(p, activeCnt, rank, c) ;
      for (i = 0 ; i < activeCnt ; ++i)
      {
        size_t r = rank[i] + (c[i] == _lastChr && p[i] < _firstISA ? 1 : 0) ;
        p[i] = _plainAlphabetPartialSum[ _plainAlphabetCoder.Encode(c[i]) ] + r - 1 ;
      }
    }
    for (int i = 0 ; i < sampledCnt ; ++i)
      sa[sampledOwner[i]] = _auxData.sampledSA.Read(sampledIdx[i]) ;
  }

  // return ISA[n - 1]
  size_t GetLastISA()
  {
    return _plainAlphabetPartialSum[ _plainAlphabetCoder.Encode(_lastChr) ] ;
  }

  // Naive method to calculate the values for SA[sp..ep], and append that to the locatedSA vector
  // Withoffset: return the actual value of SA considering the offset to the sampled point
  void LocateRange(size_t sp, size_t ep, bool withOffset, std::vector<size_t> &locatedSA)
  {
    size_t i ;
    for (i = sp ; i <= ep ; ++i)
    {
      size_t l ;
      size_t sa = BackwardToSampledSA(i, l) ;
      if (withOffset)
        locatedSA.push_back(sa + l) ;
      else
        locatedSA.push_back(sa) ;
    }
  }

  size_t GetSize()
  {
    return _n ;
  }

  size_t GetAlphabetSize()
  {
    return _alphabets.GetSize() ;
  }

  // 
  void ReprocessBWT()
  {
  }

  void PrintSpace()
  {
    Utils::PrintLog("FM-index space usage (bytes):") ;
    Utils::PrintLog("BWT: %llu", _BWT.GetSpace()) ;
    Utils::PrintLog("sampledSA: %llu", _auxData.sampledSA.GetSpace()) ;
    Utils::PrintLog("precomputedRange: %llu", _auxData.precomputeSize * sizeof(*_auxData.precomputedRange)) ;
  }

  void Save(FILE *fp)
  {
    SAVE_VAR(fp, _n) ;
    SAVE_VAR(fp, _plainAlphabetBits) ;
    SAVE_VAR(fp, _firstISA) ;
    SAVE_VAR(fp, _lastChr) ;

    _BWT.Save(fp) ;

    _alphabets.Save(fp) ;
    _plainAlphabetCoder.Save(fp) ;
    size_t alphabetSize = _plainAlphabetCoder.GetSize() ;
    SAVE_ARR(fp, _plainAlphabetPartialSum, alphabetSize + 1) ;
    
    _auxData.Save(fp) ;
  }

  void Load(FILE *fp)
  {
    Free() ;

    LOAD_VAR(fp, _n) ;
    LOAD_VAR(fp, _plainAlphabetBits) ;
    LOAD_VAR(fp, _firstISA) ;
    LOAD_VAR(fp, _lastChr) ;

    _BWT.Load(fp) ;
    _alphabets.Load(fp) ;
    _plainAlphabetCoder.Load(fp) ;
    size_t alphabetSize = _plainAlphabetCoder.GetSize() ;
    _plainAlphabetPartialSum = (size_t *)calloc(alphabetSize + 1,
        sizeof(*_plainAlphabetPartialSum)) ;
    LOAD_ARR(fp, _plainAlphabetPartialSum, alphabetSize + 1) ;

    _auxData.Load(fp) ; 
  }
} ;
}

#endif
