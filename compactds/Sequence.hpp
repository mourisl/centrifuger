#ifndef _MOURISL_COMPACTDS_SEQUENCE
#define _MOURISL_COMPACTDS_SEQUENCE

#include "Utils.hpp"
#include "Alphabet.hpp"
#include "FixedSizeElemArray.hpp"

// The maximum number of queries in the batch functions
#define SEQUENCE_BATCH_SIZE 128

namespace compactds {
class Sequence
{
protected:
  size_t _space ;
  Alphabet _alphabets ;
  size_t _n ; // sequence length
public:
  Sequence() {_space = 0 ; _n = 0 ;}
  ~Sequence() {}

  void SetAlphabet(const Alphabet &a)
  {
    _alphabets = a ;  
  }

  size_t GetLength() const
  {
    return _n ;
  }

  virtual void Save(FILE *fp)
  {
    SAVE_VAR(fp, _space) ;
    SAVE_VAR(fp, _n) ;
    _alphabets.Save(fp) ;
  }

  virtual void Load(FILE *fp)
  {
    LOAD_VAR(fp, _space) ;
    LOAD_VAR(fp, _n) ;
    _alphabets.Load(fp) ;
  }
  
  // Some flexible set function allow each sequence class to set its own special parametes
  //    such as the block size for runblock.
  virtual void SetExtraParameter(void *p) 
  {
  }
 
  virtual void Init(const FixedSizeElemArray &S, size_t sequenceLength, const ALPHABET *alphabetMap) = 0 ;
  // Use several threads if the sequence class supports it
  virtual void InitWithThreads(const FixedSizeElemArray &S, size_t sequenceLength, const ALPHABET *alphabetMap, int threadCnt)
  {
    Init(S, sequenceLength, alphabetMap) ;
  }
  virtual void Free() 
  {
    _n = 0 ;
    _space = 0 ;
    _alphabets.Free() ;
  }

  virtual size_t GetSpace() = 0 ; 
  virtual ALPHABET Access(size_t i) const = 0 ;
  virtual size_t Rank(ALPHABET c, size_t i, int inclusive = 1) const = 0 ;
  virtual size_t Select(ALPHABET c, size_t i) const = 0 ;

  // access = S[s..e]
  // The outside caller should allocate enough space for access, i.e., (e - s + 1) elements.
  virtual void ConsecutiveAccess(size_t s, size_t e, ALPHABET *access) const 
  {
    size_t i ;
    for (i = s ; i <= e ; i++)
      access[i - s] = Access(i) ;
  }

  virtual void PairRank(ALPHABET c, size_t i, size_t j, int inclusivei, int inclusivej, size_t &ranki, size_t &rankj) const
  {
    ranki = Rank(c, i, inclusivei) ;
    rankj = Rank(c, j, inclusivej) ;
  }

  // The batch version of RankAndTest(c[k], p[k], isC[k]) for k in [0, m). m is at most SEQUENCE_BATCH_SIZE.
  // The classes that override it prefetch the memory, so most of the time for the cache misses is shared by the queries.
  virtual void RankAndTestBatch(const ALPHABET *c, const size_t *p, int m, size_t *rank, bool *isC) const
  {
    for (int k = 0 ; k < m ; ++k)
    {
      isC[k] = (Access(p[k]) == c[k]) ;
      rank[k] = Rank(c[k], p[k]) ;
    }
  }

  // The batch version of InverseSelect(p[k], c[k])
  virtual void InverseSelectBatch(const size_t *p, int m, size_t *rank, ALPHABET *c) const
  {
    for (int k = 0 ; k < m ; ++k)
    {
      c[k] = Access(p[k]) ;
      rank[k] = Rank(c[k], p[k]) ;
    }
  }

  virtual void PrintStats() = 0 ;
} ;
}

#endif
