#ifndef _MOURISL_COMPACTDS_SEQUENCE_HOMOPOLYMER
#define _MOURISL_COMPACTDS_SEQUENCE_HOMOPOLYMER

#include <math.h>

#include "Sequence.hpp"
#include "Sequence_WaveletTree.hpp"

// Split the original sequence into fixed-length blocks,
//   compress the single-run block by reducing it to one character
namespace compactds {
class Sequence_RunBlock: public Sequence
{
private:
  size_t _b ; // block size
  size_t _blockCnt ;
  Bitvector_Plain _useRunBlock ; // 0-plain sequence, 1-homo polymer sequence 
  //size_t **_alphabetBlockPartialSum ;
  Sequence_WaveletTree<Bitvector_Plain> _waveletSeq ;
  Sequence_WaveletTree<Bitvector_Plain> _runBlockSeq ;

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
      return DIV_CEIL(m, b) + alphabetBit * (runBlockCnt + m - runBlockLen) ; 
    else
      return alphabetBit * m ; // b==1 will be handled specially, which will be set to _n 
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

  // Generate the elements that are not in the run blocks 
  struct PlainBlockGenerator
  {
    const FixedSizeElemArray &S ;
    const WORD *B ; // whether a block is a run block
    size_t n, b, segmentLen ;

    template <class Func>
    void operator()(size_t seg, Func f) const
    {
      const size_t end = MIN((seg + 1) * segmentLen, n) ;
      size_t i, j ;
      for (i = seg * segmentLen ; i < end ; i = j)
      {
        for (j = i ; j < end && !Utils::BitRead(B, j / b) ; j += b)
          ;
        S.ForEach(i, MIN(j, end), f) ;
        for ( ; j < end && Utils::BitRead(B, j / b) ; j += b)
          ;
      }
    }
  } ;

  // Generate one element for each run block 
  struct RunBlockGenerator
  {
    const FixedSizeElemArray &S ;
    const WORD *B ;
    size_t n, b, segmentLen ;

    template <class Func>
    void operator()(size_t seg, Func f) const
    {
      const size_t end = MIN((seg + 1) * segmentLen, n) ;
      if (b >= n && seg > 0) // Only one block for all the segments
        return ;
      for (size_t i = seg * segmentLen ; i < end ; i += b)
        if (Utils::BitRead(B, i / b))
          f(S.Read(i)) ;
    }
  } ;

  // The information for the batch functions
  struct _blockBatch
  {
    size_t offset[SEQUENCE_BATCH_SIZE] ; // the offset in the block
    int type[SEQUENCE_BATCH_SIZE] ;
    size_t typeCnt[SEQUENCE_BATCH_SIZE] ; // the number of blocks of the same type until this block
    size_t otherCnt[SEQUENCE_BATCH_SIZE] ; // the number of blocks of the other type
  } ;

  // The queries on one of the wavelet trees
  struct _treeBatch
  {
    int cnt ;
    int owner[SEQUENCE_BATCH_SIZE] ; // the index of the original query
    ALPHABET c[SEQUENCE_BATCH_SIZE] ;
    size_t p[SEQUENCE_BATCH_SIZE] ;
    size_t rank[SEQUENCE_BATCH_SIZE] ;
    bool isC[SEQUENCE_BATCH_SIZE] ;

    _treeBatch():cnt(0), c(), p() {}

    void Add(int k, size_t pos)
    {
      owner[cnt] = k ;
      p[cnt] = pos ;
      ++cnt ;
    }
  } ;

  void LocateBlockBatch(const size_t *p, int m, struct _blockBatch &block) const
  {
    int k ;
    size_t bi[SEQUENCE_BATCH_SIZE] ;
    for (k = 0 ; k < m ; ++k)
    {
      bi[k] = p[k] / _b ;
      block.offset[k] = p[k] - bi[k] * _b ;
      _useRunBlock.Prefetch(bi[k]) ;
    }
    for (k = 0 ; k < m ; ++k)
    {
      block.type[k] = _useRunBlock.Access(bi[k]) ;
      block.typeCnt[k] = _useRunBlock.Rank(block.type[k], bi[k]) ;
      block.otherCnt[k] = bi[k] + 1 - block.typeCnt[k] ;
    }
  }

  // Add the position in the tree for the block type of query k, and the last position before it in the other tree 
  void AddTreeQuery(size_t p, const struct _blockBatch &block, int k, struct _treeBatch &plain, struct _treeBatch &run) const
  {
    const size_t plainCnt = block.type[k] == 0 ? block.typeCnt[k] : block.otherCnt[k] ;
    const size_t runCnt = block.type[k] == 0 ? block.otherCnt[k] : block.typeCnt[k] ;
    if (plainCnt > 0)
    {
      size_t pos = block.type[k] == 0 ? (plainCnt - 1) * _b + block.offset[k] : plainCnt * _b - 1 ;
      _waveletSeq.Prefetch(pos) ;
      plain.Add(k, pos) ;
    }
    if (runCnt > 0)
    {
      _runBlockSeq.Prefetch(runCnt - 1) ;
      run.Add(k, runCnt - 1) ;
    }
  }

  // Move the queries whose own block is not of the given type to other
  static void SplitTreeBatch(const struct _blockBatch &block, int type, struct _treeBatch &batch, struct _treeBatch &other)
  {
    int cnt = batch.cnt ;
    batch.cnt = 0 ;
    for (int i = 0 ; i < cnt ; ++i)
    {
      if (block.type[batch.owner[i]] == type)
        batch.Add(batch.owner[i], batch.p[i]) ;
      else
        other.Add(batch.owner[i], batch.p[i]) ;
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
  Sequence_RunBlock() 
  {
    _b = 0 ;
    _blockSizeInferLength = 1024 ;
  }

  ~Sequence_RunBlock() 
  {
    Free() ;
  }
  
  void Free()
  {
    if (_n > 0)
    {
      //size_t i ;
      //size_t alphabetSize = _alphabets.GetSize() ;
      //for (i = 0 ; i < alphabetSize ; ++i) 
      //  free(_alphabetBlockPartialSum[i]) ;
      //free(_alphabetBlockPartialSum) ;

      _useRunBlock.Free() ;
      _waveletSeq.Free() ;
      _runBlockSeq.Free() ;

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
    
    // Split the sequence into two parts
    const size_t runBlockCnt = _useRunBlock.Rank(1, _blockCnt) ;
    const bool lastIsRunBlock = Utils::BitRead(B, _blockCnt - 1) ;
    const size_t runBlockLen = runBlockCnt * _b - (lastIsRunBlock ? _blockCnt * _b - _n : 0) ; // The last block could be shorter
    if (_n > runBlockLen)
    {
      _waveletSeq.SetSelectSpeed( DS_SELECT_SPEED_NO ) ;
      _waveletSeq.InitFromSegments(segmentCnt, PlainBlockGenerator{S, B, _n, _b, segmentLen}, 
          _n - runBlockLen, alphabetMap, threadCnt) ;
    }
    if (runBlockCnt > 0)
    {
      _runBlockSeq.SetSelectSpeed( DS_SELECT_SPEED_NO ) ;
      _runBlockSeq.InitFromSegments(segmentCnt, RunBlockGenerator{S, B, _n, _b, segmentLen}, 
          runBlockCnt, alphabetMap, threadCnt) ;
    }
    _space += _useRunBlock.GetSpace() - sizeof(_useRunBlock) ;
    _space += _waveletSeq.GetSpace() - sizeof(_waveletSeq) ;
    _space += _runBlockSeq.GetSpace() - sizeof(_runBlockSeq) ;
    //printf("%d %d %d\n", sizeof(*this), sizeof(_waveletSeq), sizeof(_runBlockSeq)) ;

    free(B) ;
  }

  ALPHABET Access(size_t i) const 
  {
    size_t bi = i / _b ;
    int type = _useRunBlock.Access(bi) ;
    if (type == 0)
    {
      size_t r = _useRunBlock.Rank(1, bi) ;
      i -= _b * r ;
      return _waveletSeq.Access(i) ;
    }
    else
    {
      size_t r = _useRunBlock.Rank(0, bi) ;
      i -= _b * r ;
      return _runBlockSeq.Access(i/_b) ;
    }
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
    int type = _useRunBlock.Access(bi) ;
    //size_t ranki = _useRunBlock.Rank(type, bi) ;
    size_t ranki = _b < _n ? _useRunBlock.Rank(type, bi) : 1 ;
    size_t otherRanki = (bi + 1) - ranki ;
     
    size_t ret = 0 ;
    if (type == 0)
      ret = _waveletSeq.Rank(c, (ranki - 1) * _b + i % _b) ; // ranki>=1 because bi is of type.
    else
    {
      bool inRun = true ;
      size_t rbRank = _runBlockSeq.RankAndTest(c, ranki - 1, inRun) ; // type==1 makes sure ranki >= 1
      if (inRun) // This makes sure rbRank>=1 at (ranki-1)
        ret = (rbRank - 1) * _b + i % _b + 1;
      else
        ret = rbRank * _b ;
    }

    if (otherRanki == 0)
    {
      return ret ;
    }
    if (type == 0)
      ret += _runBlockSeq.Rank(c, otherRanki - 1) * _b ;
    else
      ret += _waveletSeq.Rank(c, otherRanki * _b - 1) ;

    return ret ;
  }

  // Always inclusive
  size_t RankAndTest(ALPHABET c, size_t i, bool &isC) const
  {
    size_t bi = i / _b ;
    int type = _useRunBlock.Access(bi) ;
    //size_t ranki = _useRunBlock.Rank(type, bi) ;
    size_t ranki = _b < _n ? _useRunBlock.Rank(type, bi) : 1 ;
    size_t otherRanki = (bi + 1) - ranki ;

    size_t ret = 0 ;
    if (type == 0)
      ret = _waveletSeq.RankAndTest(c, (ranki - 1) * _b + i % _b, isC) ; // ranki>=1 because bi is of type.
    else
    {
      bool inRun = true ;
      size_t rbRank = _runBlockSeq.RankAndTest(c, ranki - 1, inRun) ; // type==1 makes sure ranki >= 1
      isC = inRun ;
      if (inRun) // This makes sure rbRank>=1 at (ranki-1)
        ret = (rbRank - 1) * _b + i % _b + 1;
      else
        ret = rbRank * _b ;
    }

    if (otherRanki == 0)
    {
      return ret ;
    }
    if (type == 0)
      ret += _runBlockSeq.Rank(c, otherRanki - 1) * _b ;
    else
      ret += _waveletSeq.Rank(c, otherRanki * _b - 1) ;

    return ret ;
  }

  size_t InverseSelect(size_t i, ALPHABET &c) const
  {
    size_t bi = i / _b ;
    int type = _useRunBlock.Access(bi) ;
    //size_t ranki = _useRunBlock.Rank(type, bi) ;
    size_t ranki = _b < _n ? _useRunBlock.Rank(type, bi) : 1 ;
    size_t otherRanki = (bi + 1) - ranki ;

    size_t ret = 0 ;
    if (type == 0)
      ret = _waveletSeq.InverseSelect((ranki - 1) * _b + i % _b, c) ; // ranki>=1 because bi is of type.
    else
    {
      size_t rbRank = _runBlockSeq.InverseSelect(ranki - 1, c) ; // type==1 makes sure ranki >= 1
      ret = (rbRank - 1) * _b + i % _b + 1 ;
    }

    if (otherRanki == 0)
    {
      return ret ;
    }
    if (type == 0)
      ret += _runBlockSeq.Rank(c, otherRanki - 1) * _b ;
    else
      ret += _waveletSeq.Rank(c, otherRanki * _b - 1) ;

    return ret ;
  }

  void RankAndTestBatch(const ALPHABET *c, const size_t *p, int m, size_t *rank, bool *isC) const
  {
    int k ;
    if (_b == _n)
    {
      if (_useRunBlock.Access(0) == 1)
      {
        for (k = 0 ; k < m ; ++k)
          rank[k] = RankAndTest(c[k], p[k], isC[k]) ;
        return ;
      }
      for (k = 0 ; k < m ; ++k)
        _waveletSeq.Prefetch(p[k]) ;
      _waveletSeq.RankAndTestBatch(c, p, m, rank, isC) ;
      return ;
    }

    struct _blockBatch block ;
    struct _treeBatch plain, run ; // the queries on _waveletSeq and _runBlockSeq
    LocateBlockBatch(p, m, block) ;
    for (k = 0 ; k < m ; ++k)
    {
      AddTreeQuery(p[k], block, k, plain, run) ;
      if (block.type[k] == 0 || block.otherCnt[k] > 0)
        plain.c[plain.cnt - 1] = c[k] ;
      if (block.type[k] == 1 || block.otherCnt[k] > 0)
        run.c[run.cnt - 1] = c[k] ;
    }
    _waveletSeq.RankAndTestBatch(plain.c, plain.p, plain.cnt, plain.rank, plain.isC) ;
    _runBlockSeq.RankAndTestBatch(run.c, run.p, run.cnt, run.rank, run.isC) ;

    for (k = 0 ; k < m ; ++k)
      rank[k] = 0 ;
    for (int i = 0 ; i < plain.cnt ; ++i)
    {
      k = plain.owner[i] ;
      rank[k] += plain.rank[i] ;
      if (block.type[k] == 0)
        isC[k] = plain.isC[i] ;
    }
    for (int i = 0 ; i < run.cnt ; ++i)
    {
      k = run.owner[i] ;
      rank[k] += run.rank[i] * _b ;
      if (block.type[k] == 1)
      {
        isC[k] = run.isC[i] ;
        if (isC[k]) // p[k] is in the last block of the rank
          rank[k] = rank[k] - _b + block.offset[k] + 1 ;
      }
    }
  }

  void InverseSelectBatch(const size_t *p, int m, size_t *rank, ALPHABET *c) const
  {
    int i, k ;
    if (_b == _n)
    {
      if (_useRunBlock.Access(0) == 1)
      {
        for (k = 0 ; k < m ; ++k)
          rank[k] = InverseSelect(p[k], c[k]) ;
        return ;
      }
      for (k = 0 ; k < m ; ++k)
        _waveletSeq.Prefetch(p[k]) ;
      _waveletSeq.InverseSelectBatch(p, m, rank, c) ;
      return ;
    }

    struct _blockBatch block ;
    struct _treeBatch plain, run ;
    LocateBlockBatch(p, m, block) ;
    // The first round is for the characters
    for (k = 0 ; k < m ; ++k)
      AddTreeQuery(p[k], block, k, plain, run) ;
    // Put the queries on the block type of p[k] to the front, because the others need to know the characters
    struct _treeBatch plainOther, runOther ;
    SplitTreeBatch(block, 0, plain, plainOther) ;
    SplitTreeBatch(block, 1, run, runOther) ;
    _waveletSeq.InverseSelectBatch(plain.p, plain.cnt, plain.rank, plain.c) ;
    _runBlockSeq.InverseSelectBatch(run.p, run.cnt, run.rank, run.c) ;
    for (i = 0 ; i < plain.cnt ; ++i)
    {
      k = plain.owner[i] ;
      c[k] = plain.c[i] ;
      rank[k] = plain.rank[i] ;
    }
    for (i = 0 ; i < run.cnt ; ++i)
    {
      k = run.owner[i] ;
      c[k] = run.c[i] ;
      rank[k] = (run.rank[i] - 1) * _b + block.offset[k] + 1 ;
    }

    for (i = 0 ; i < plainOther.cnt ; ++i)
      plainOther.c[i] = c[plainOther.owner[i]] ;
    for (i = 0 ; i < runOther.cnt ; ++i)
      runOther.c[i] = c[runOther.owner[i]] ;
    _waveletSeq.RankAndTestBatch(plainOther.c, plainOther.p, plainOther.cnt, plainOther.rank, plainOther.isC) ;
    _runBlockSeq.RankAndTestBatch(runOther.c, runOther.p, runOther.cnt, runOther.rank, runOther.isC) ;
    for (i = 0 ; i < plainOther.cnt ; ++i)
      rank[plainOther.owner[i]] += plainOther.rank[i] ;
    for (i = 0 ; i < runOther.cnt ; ++i)
      rank[runOther.owner[i]] += runOther.rank[i] * _b ;
  }

  void PairRank(ALPHABET c, size_t i, size_t j, int inclusivei, int inclusivej, size_t &reti, size_t &retj) const
  {
    if (!inclusivei)
    {
      if (i == 0)
      {
        reti = 0 ;
        retj = Rank(c, j, inclusivej) ;
        return ;
      }
      else 
        --i ;
    }

    if (!inclusivej)
    {
      if (j == 0)
      {
        reti = 0 ;
        retj = 0 ;
        return ;
      }
      else 
        --j ;
    }

    if (_b == _n)
    {
      reti = 0 ;
      retj = 0 ;
      if (_useRunBlock.Access(0) == 1)
      {
        if (c == _runBlockSeq.Access(0))
        {
          reti = i + 1 ;
          retj = j + 1 ;
        }
      }
      else
      {
        _waveletSeq.PairRank(c, i, j, 1, 1, reti, retj) ;
      }
      return ;
    }

    size_t bi = i / _b ;
    size_t bj = j / _b ;
    int typei = _useRunBlock.Access(bi) ;
    
    if (bi == bj && typei == 1) // The case that saves most time: i and j is in the same run block
    {
      size_t ranki = _b < _n ? _useRunBlock.Rank(typei, bi) : 1 ;
      size_t otherRanki = (bi + 1) - ranki ;

      bool inRun = true ;
      size_t rbRank = _runBlockSeq.RankAndTest(c, ranki - 1, inRun) ; // type==1 makes sure ranki >= 1
      if (inRun) // This makes sure rbRank>=1 at (ranki-1)
        reti = (rbRank - 1) * _b + i % _b + 1;
      else
        reti = rbRank * _b ;

      if (otherRanki > 0)
        reti += _waveletSeq.Rank(c, otherRanki * _b - 1) ;

      if (inRun)
        retj = reti + j - i ;
      else // This is a runblock, and c is not the run character, so the rank stays the same
        retj = reti ;
    }
    else
    {
      size_t ranki, rankj ;
      
      int typej = _useRunBlock.Access(bj) ;
      _useRunBlock.PairRank1(bi, bj, 1, 1, ranki, rankj) ;
     
      if (rankj == 0)
      {
        _waveletSeq.PairRank(c, i, j, 1, 1, reti, retj) ;
      }
      else if (ranki == 0) // rankj > 0
      {
        reti = _waveletSeq.Rank(c, i, 1) ;

        retj = 0 ;
        if (typej == 0)
        {
          retj = _waveletSeq.Rank(c, (bj + 1 - rankj - 1) * _b + j % _b) ; // ranki>=1 because bi is of type.
          if (rankj > 0)
            retj += _runBlockSeq.Rank(c, rankj - 1) * _b ;
        }                                                                           
        else
        {
          bool inRun = true ;
          size_t rbRank = _runBlockSeq.RankAndTest(c, rankj - 1, inRun) ; // type==1 makes sure rankj >= 1
          if (inRun) // This makes sure rbRank>=1 at (ranki-1)
            retj = (rbRank - 1) * _b + j % _b + 1;
          else
            retj = rbRank * _b ;

          if (bj + 1 - rankj > 0)
            retj += _waveletSeq.Rank(c, (bj + 1 - rankj) * _b - 1) ;
        }
      }
      else
      {
        bool iInRun = true, jInRun = true ;

        _runBlockSeq.PairRankAndTest(c, ranki - 1, rankj - 1, reti, retj, iInRun, jInRun) ; 
        //reti = _runBlockSeq.RankAndTest(c, ranki - 1, iInRun) ; 
        //retj = _runBlockSeq.RankAndTest(c, rankj - 1, jInRun) ;
        
       /* bool tmpinrun = true ;
        size_t tmpi = _runBlockSeq.RankAndTest(c, ranki - 1, tmpinrun) ;
        if (tmpi != reti || tmpinrun != iInRun)
          printf("Error: %lu %lu %d %d (%c %c) %lu\n", tmpi, reti, tmpinrun, iInRun, c, _runBlockSeq.Access(ranki - 1), ranki) ;*/

        reti *= _b ;
        retj *= _b ;
        size_t waveleti = (bi + 1 - ranki) * _b, waveletj = (bj + 1 - rankj) * _b ; 
        
        if (typei == 1 && iInRun)
          reti = reti - _b + (1 + i % _b) ;
        else if (typei == 0)
          waveleti = waveleti - _b + i % _b + 1 ; // wavetlet>=_b before the adjustment
                                                
        if (typej == 1 && jInRun)
          retj = retj - _b + (1 + j % _b) ;
        else if (typej == 0)
          waveletj = waveletj - _b + j % _b + 1;

        size_t waveletRanki, waveletRankj ;
        _waveletSeq.PairRank(c, waveleti, waveletj, 0, 0, waveletRanki, waveletRankj) ;

        reti += waveletRanki ;
        retj += waveletRankj ;
      }
    }
  }

  size_t Select(ALPHABET c, size_t i) const
  {
    return 0 ;
  }

  void ConsecutiveAccess(size_t s, size_t e, ALPHABET *access) const
  {
    size_t i, j ;

    size_t bi = s / _b ;
    if (_b >= _n) 
    {
      if (_useRunBlock.Access(bi) == 1)
      {
        ALPHABET c = _runBlockSeq.Access(0) ;
        for (i = s ; i <= e ; ++i)
          access[i - s] = c ;
      }
      else
      {
        _waveletSeq.ConsecutiveAccess(s, e, access) ;
      }
      return ;
    }
    
    ALPHABET *runBlockAccess = (ALPHABET *)malloc(sizeof(ALPHABET) * (e - s + 1)) ;
    ALPHABET *plainAccess = (ALPHABET *)malloc(sizeof(ALPHABET) * (e - s + 1)) ;

    // Extract the run block and plain block access values
    size_t sp, ep ; // start and end index for run block and plain block
   
    size_t rankS = _useRunBlock.Rank(1, bi) ;
    size_t rankE = _useRunBlock.Rank(1, e / _b) ;
    _runBlockSeq.ConsecutiveAccess(rankS - 1, rankE - 1, runBlockAccess) ;

    sp = _b * (bi + 1 - rankS) ;
    if (_useRunBlock.Access(bi) == 0)
      sp += s % _b ;
    ep = _b * (e / _b + 1 - rankE) ;
    if (_useRunBlock.Access(e / _b) == 0)
      ep += e % _b + 1 ;
    _waveletSeq.ConsecutiveAccess(sp, ep, plainAccess) ;

    // Put them back
    i = 0 ;
    size_t ri = 0, pi = 0; //index for runblock and plain block access
    for (bi = s / _b ; bi <= e / _b ; ++bi)
    {
      if (_useRunBlock.Access(bi) == 1)
      {
        ALPHABET c = runBlockAccess[ri] ;
        ++ri ;

        j = 0 ;
        if (bi == s / _b)
          j = s % _b ;

        // The i<=e will handle the last block scenario 
        for ( ; j < _b && i <= e ; ++j, ++i)
          access[i - s] = c ;
      }
      else
      {
        size_t jTo = _b ;
        if (bi == s / _b)
          jTo = _b - s % _b ;
        for (j = 0 ; j < jTo && i <= e ; ++j, ++i, ++pi)
          access[i - s] = plainAccess[pi] ;
      }
    }
  }

  void Decompress(FixedSizeElemArray &S)
  {
    S.Free() ;
    
    size_t i, j, k ;
    size_t rbIdx = 0 ;
    size_t alphabetBit = Utils::Log2Ceil(_alphabets.GetSize()) ;
    S.Malloc(alphabetBit, _n) ;
    for (i = 0 ; i < _n ; i += _b)
    {
      size_t elemPerWord = size_t(WORDBITS/alphabetBit) ; // each word can hold this number of elements  
      WORD w = 0 ;
      if (_useRunBlock.Access(i / _b) == 1)
      {
        WORD c = _alphabets.Encode(_runBlockSeq.Access(rbIdx)) ;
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
        ++rbIdx ;     
      }
      else
      {
        size_t l = i - _b * rbIdx ; 
        for (j = i ; j < i + _b && j < _n ;)
        {
          w = 0 ;
          for (k = j ; k < j + elemPerWord && k < i + _b && k < _n ; ++k, ++l)
          {
            WORD c = _alphabets.Encode(_waveletSeq.Access(l)) ;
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
    _waveletSeq.Save(fp) ;
    _runBlockSeq.Save(fp) ;
  }

  void Load(FILE *fp)
  {
    Free() ;
    
    Sequence::Load(fp) ;
    LOAD_VAR(fp, _b) ;
    LOAD_VAR(fp, _blockCnt) ;
    _useRunBlock.Load(fp) ;
    _waveletSeq.Load(fp) ;
    _runBlockSeq.Load(fp) ;
  }
  
  void PrintStats()
  {
    Utils::PrintLog("Sequence_RunBlock: total_length: %lu block_size: %lu runBlock_block: %lu",
        _n, _b, _useRunBlock.Rank(1, _blockCnt - 1)) ;
    _runBlockSeq.PrintStats() ;
    _waveletSeq.PrintStats() ;
  }
} ;
}

#endif
