#ifndef _MOURISL_COMPACTDS_SUFFIXARRAY_GENERATOR
#define _MOURISL_COMPACTDS_SUFFIXARRAY_GENERATOR

#include <algorithm>
#include <atomic>
#include <vector>

#include "FixedSizeElemArray.hpp"
#include "DifferenceCover.hpp"
#include "ParallelUtils.hpp"

// The class handles the generation of the suffix array by chunks.
//
// The suffixes are split into chunks by cuts, which are suffixes evenly spaced in the sorted
// difference cover. A chunk can be extracted from the text and sorted without the other chunks, so
// the memory is controlled by how many chunks are processed together.
//
// A suffix is represented by its position and a key, which is the next WORD of its text with the
// first character in the highest bits. So most of the comparisons are on integers next to the
// position, and the text is only accessed again for the suffixes sharing the characters in the key.
namespace compactds {
struct _suffixElem
{
  WORD key ;
  WORD info ; // from low to high bits: 48bit for the position, 8bit for the preceding character, flags
} ;

#define SUFFIX_POS_BITS 48
#define SUFFIX_SELECTED_FLAG (1ull<<56)
#define SUFFIX_TIE_FLAG (1ull<<57) // same as the previous one up to the difference cover period

class SuffixArrayGenerator
{
private:
  // The text. It is not owned by this class.
  const WORD *_W ;
  size_t _n ;
  int _charBits ;
  int _keyChars ; // number of characters in a key
  int _keyBits ;
  WORD _charMask ;

  // The variables related to the chunks. The i-th chunk is [_cuts[i], _cuts[i+1]).
  // The first chunk has no lower bound and the last chunk has no upper bound.
  size_t _chunkCnt ;
  std::vector<size_t> _cuts ; // positions on the text
  std::vector<WORD> _cutKeys ;
  std::vector<size_t> _chunkStart ; // the index in the suffix array, has _chunkCnt + 1 elements

  // _cutTable[x]: the last cut whose key is less than any key starting with bits x, 0 if there is no such cut
  static const int _cutTableBits = 14 ; // The table should fit in the cache
  std::vector<uint32_t> _cutTable ;

  // The variables related to the difference cover
  DifferenceCover _dc ;
  size_t _v ;
  size_t _m ; // number of elements in a period
  bool _vIsPower2 ;
  int _vShift ;
  std::vector<int> _dcs ;
  std::vector<int> _dcIndex ; // the index of an element of the difference cover, -1 for others
  std::vector<int> _dcBase ; // _dcBase[d] and _dcBase[d]+d are in the difference cover
  size_t _dcSize ;
  // The rank of the suffixes in the difference cover. Only one of them is used, depending on _dcSize.
  uint32_t *_dcRank32 ;
  uint64_t *_dcRank64 ;

  // Text access ====================================================
  static size_t Pos(const struct _suffixElem &e)
  {
    return e.info & MASK(SUFFIX_POS_BITS) ;
  }

  // Reverse the order of the characters, and put the first one to the highest bits of a key
  WORD ReverseChars(WORD w) const
  {
#ifdef __GNUC__
    if (_charBits == 2)
    {
      w = ((w >> 2) & 0x3333333333333333ull) | ((w & 0x3333333333333333ull) << 2) ;
      w = ((w >> 4) & 0x0f0f0f0f0f0f0f0full) | ((w & 0x0f0f0f0f0f0f0f0full) << 4) ;
      return __builtin_bswap64(w) ;
    }
#endif
    WORD ret = 0 ;
    for (int i = 0 ; i < _keyChars ; ++i, w >>= _charBits)
      ret = (ret << _charBits) | (w & _charMask) ;
    return ret ;
  }

  WORD ReadChars(size_t i, size_t cnt) const
  {
    return Utils::BitsRead(_W, i * _charBits, (i + cnt) * _charBits - 1) ;
  }

  // The next _keyChars characters from i, where the first character is in the lowest bits.
  // It is padded with 0 after the end of the text.
  WORD ReadRawKey(size_t i) const
  {
    if (i + 2 * _keyChars < _n) // The next word exists, so there is no need to test whether it is needed
    {
      const size_t s = i * _charBits ;
      const WORD *w = _W + s / WORDBITS ;
      const int r = s % WORDBITS ;
      return ((w[0] >> r) | ((w[1] << 1) << (WORDBITS - 1 - r))) & MASK_ARRAY[_keyBits] ;
    }
    else if (i < _n)
      return ReadChars(i, MIN((size_t)_keyChars, _n - i)) ;
    return 0 ;
  }

  // The key of T[i..].
  WORD ReadKey(size_t i) const
  {
    return ReverseChars(ReadRawKey(i)) ;
  }

  // Call f(i, key, preceding character) for every i in [s, e)
  template <class Func>
  void ScanKeys(size_t s, size_t e, Func f) const
  {
    if (s >= e)
      return ;
    WORD key = ReadKey(s) ;
    WORD prev = ReadChars(s == 0 ? _n - 1 : s - 1, 1) ;
    size_t next = s + _keyChars ;
    WORD buffer = 0 ;
    int buffered = 0 ;
    const int charBits = _charBits ;
    const WORD charMask = _charMask ;
    const WORD keyMask = MASK_ARRAY[_keyBits] ;
    for (size_t i = s ; i < e ; ++i)
    {
      f(i, key, prev) ;
      prev = key >> (_keyBits - charBits) ;
      if (buffered == 0)
      {
        buffer = 0 ;
        if (next < _n)
          buffer = ReadChars(next, MIN((size_t)_keyChars, _n - next)) ;
        next += _keyChars ;
        buffered = _keyChars ;
      }
      key = ((key << charBits) & keyMask) | (buffer & charMask) ;
      buffer >>= charBits ;
      --buffered ;
    }
  }

  // Difference cover ===============================================
  void InitDifferenceCoverTables()
  {
    size_t i, j ;
    _v = _dc.GetV() ;
    _vIsPower2 = ((_v & (_v - 1)) == 0) ;
    _vShift = Utils::Log2Ceil(_v) ;

    std::vector<size_t> list(_v) ;
    _m = _dc.GetDiffCoverList(_v, list.data()) ;
    _dcs.assign(list.begin(), list.begin() + _m) ;
    _dcIndex.assign(_v, -1) ;
    for (i = 0 ; i < _m ; ++i)
      _dcIndex[_dcs[i]] = i ;
    _dcBase.assign(_v, 0) ;
    for (i = 0 ; i < _m ; ++i)
      for (j = 0 ; j < _m ; ++j)
        _dcBase[(_dcs[j] - _dcs[i] + _v) % _v] = _dcs[i] ;
  }

  size_t DivV(size_t i) const { return _vIsPower2 ? i >> _vShift : i / _v ; }
  size_t ModV(size_t i) const { return _vIsPower2 ? i & (_v - 1) : i % _v ; }

  // The index of position i, which should be in the difference cover, among all the difference cover positions
  size_t CompactIndex(size_t i) const
  {
    return DivV(i) * _m + _dcIndex[ModV(i)] ;
  }

  size_t CompactIndexToPos(size_t i) const
  {
    return i / _m * _v + _dcs[i % _m] ;
  }

  // The smallest known d that i+d and j+d are both in the difference cover
  size_t Delta(size_t i, size_t j) const
  {
    int v = _v ;
    int ri = ModV(i) ;
    int rj = ModV(j) ;
    int d = rj - ri ;
    int a = _dcBase[d < 0 ? d + v : d] - ri ;
    int b = _dcBase[d > 0 ? v - d : -d] - rj ;
    if (a < 0)
      a += v ;
    if (b < 0)
      b += v ;
    return MIN(a, b) ;
  }

  WORD DcRank(size_t i) const
  {
    return _dcRank32 != NULL ? _dcRank32[i] : _dcRank64[i] ;
  }

  // Whether T[a..] < T[b..]. They should be different positions and share the first
  // Delta(a, b) characters, where the characters after the end of the text are regarded as 0.
  bool LessByRank(size_t a, size_t b) const
  {
    size_t delta = Delta(a, b) ;
    if (MAX(a, b) + delta >= _n) // The shorter one is the prefix of the other
      return a > b ;
    return DcRank(CompactIndex(a + delta)) < DcRank(CompactIndex(b + delta)) ;
  }

  // Whether T[a..] < T[b..], when they share the first d characters
  bool LessSuffix(size_t a, size_t b, size_t d) const
  {
    size_t delta = Delta(a, b) ;
    for ( ; d < delta ; d += _keyChars)
    {
      if (MAX(a, b) + d + _keyChars <= _n)
      {
        WORD wa = ReadRawKey(a + d) ;
        WORD wb = ReadRawKey(b + d) ;
        if (wa != wb)
        {
          int shift = Utils::CountTrailingZeros(wa ^ wb) / _charBits * _charBits ;
          return ((wa >> shift) & _charMask) < ((wb >> shift) & _charMask) ;
        }
      }
      else
      {
        WORD ka = ReadKey(a + d) ;
        WORD kb = ReadKey(b + d) ;
        if (ka != kb)
          return ka < kb ;
        return a > b ; // The end of the text is smaller than any character
      }
    }
    return LessByRank(a, b) ;
  }

  // Sorting =====================================================
  static bool CompKey(const struct _suffixElem &a, const struct _suffixElem &b)
  {
    return a.key < b.key ;
  }

  static void InsertionSortByKey(struct _suffixElem *a, size_t m)
  {
    for (size_t i = 1 ; i < m ; ++i)
    {
      struct _suffixElem e = a[i] ;
      size_t j = i ;
      for ( ; j > 0 && e.key < a[j - 1].key ; --j)
        a[j] = a[j - 1] ;
      a[j] = e ;
    }
  }

  // In-place radix sort from the highest bits. Bits higher than shift+8 are the same.
  static void RadixSortByKey(struct _suffixElem *a, size_t m, int shift)
  {
    size_t start[257] ;
    size_t next[256] ;
    int i ;
    while (1)
    {
      memset(start, 0, sizeof(start)) ;
      for (size_t j = 0 ; j < m ; ++j)
        ++start[((a[j].key >> shift) & 255) + 1] ;
      if (start[((a[0].key >> shift) & 255) + 1] < m)
        break ;
      if (shift == 0)
        return ;
      shift = MAX(shift - 8, 0) ;
    }
    for (i = 0 ; i < 256 ; ++i)
    {
      start[i + 1] += start[i] ;
      next[i] = start[i] ;
    }
    for (i = 0 ; i < 256 ; ++i)
    {
      while (next[i] < start[i + 1])
      {
        struct _suffixElem e = a[next[i]] ;
        int c = (e.key >> shift) & 255 ;
        while (c != i)
        {
          std::swap(e, a[next[c]]) ;
          ++next[c] ;
          c = (e.key >> shift) & 255 ;
        }
        a[next[i]] = e ;
        ++next[i] ;
      }
    }
    if (shift == 0)
      return ;
    for (i = 0 ; i < 256 ; ++i)
      SortByKey(a + start[i], start[i + 1] - start[i], MAX(shift - 8, 0)) ;
  }

  static void SortByKey(struct _suffixElem *a, size_t m, int shift)
  {
    if (m <= 24)
      InsertionSortByKey(a, m) ;
    else if (m <= 512)
      std::sort(a, a + m, CompKey) ;
    else
      RadixSortByKey(a, m, shift) ;
  }

  static void SortByKey(struct _suffixElem *a, size_t m)
  {
    int shift = 0 ;
    if (m > 512) // Skip the shared highest bits
    {
      WORD diff = 0 ;
      for (size_t i = 1 ; i < m ; ++i)
        diff |= a[i].key ^ a[0].key ;
      if (diff == 0)
        return ;
      shift = MAX(Utils::CountBits(diff) - 8, 0) ;
    }
    SortByKey(a, m, shift) ;
  }

  size_t MaxDelta(const struct _suffixElem *a, size_t m) const
  {
    size_t ret = 0 ;
    for (size_t i = 0 ; i < m ; ++i)
      for (size_t j = i + 1 ; j < m ; ++j)
        ret = MAX(ret, Delta(Pos(a[i]), Pos(a[j]))) ;
    return ret ;
  }

  // Move the suffixes with at most d characters to the front in the right order. 
  // The keys are padded, so these suffixes can have the same keys as the others.
  // @return: the number of such suffixes
  size_t SortEndedSuffixes(struct _suffixElem *a, size_t m, size_t d) const
  {
    const size_t n = _n ;
    struct _suffixElem *end = std::partition(a, a + m, [n, d](const struct _suffixElem &x) { return Pos(x) + d >= n ; }) ;
    // The shorter suffix is smaller
    std::sort(a, end, [](const struct _suffixElem &x, const struct _suffixElem &y) { return Pos(x) > Pos(y) ; }) ;
    return end - a ;
  }

  // Sort the suffixes that share the first d characters, except that some of them could have ended.
  // dcRankReady: false when sorting the difference cover itself. Then the suffixes sharing
  //   the first _v characters are marked as ties.
  void SortSharedPrefix(struct _suffixElem *a, size_t m, size_t d, bool dcRankReady) const
  {
    size_t i, j ;
    const size_t smallSize = 8 ;
    size_t stop = _v ; // The difference cover can give the order from this depth.
    while (m > 1)
    {
      if (dcRankReady && m == 2)
      {
        if (!LessSuffix(Pos(a[0]), Pos(a[1]), d))
          std::swap(a[0], a[1]) ;
        return ;
      }
      if (dcRankReady && m <= smallSize && stop == _v)
        stop = MaxDelta(a, m) ;

      if (d >= stop)
      {
        size_t endedCnt = SortEndedSuffixes(a, m, d) ;
        a += endedCnt ;
        m -= endedCnt ;
        if (dcRankReady)
          std::sort(a, a + m, [this](const struct _suffixElem &x, const struct _suffixElem &y)
              { return Pos(x) != Pos(y) && LessByRank(Pos(x), Pos(y)) ; }) ;
        else
          for (i = 1 ; i < m ; ++i)
            a[i].info |= SUFFIX_TIE_FLAG ;
        return ;
      }

      WORD diff = 0 ;
      size_t endedCnt = 0 ;
      for (i = 0 ; i < m ; ++i)
      {
        if (i + 8 < m)
          CACHE_PREFETCH(_W + (Pos(a[i + 8]) + d) * _charBits / WORDBITS) ;
        size_t p = Pos(a[i]) + d ;
        if (p >= _n)
          ++endedCnt ;
        a[i].key = ReadRawKey(p) ;
        diff |= a[i].key ^ a[0].key ;
      }

      if (endedCnt > 0)
      {
        SortEndedSuffixes(a, m, d) ;
        a += endedCnt ;
        m -= endedCnt ;
        continue ;
      }

      d += _keyChars ;
      if (diff == 0)
        continue ;
      for (i = 0 ; i < m ; ++i)
        a[i].key = ReverseChars(a[i].key) ;
      SortByKey(a, m) ;

      // Recursion on the groups with the same key. Leave the largest one to this loop, so the recursion is not deep.
      size_t largest = 0, largestSize = 1 ;
      for (i = 0 ; i < m ; i = j)
      {
        for (j = i + 1 ; j < m && a[j].key == a[i].key ; ++j)
          ;
        if (j - i > largestSize)
        {
          if (largestSize > 1)
            SortSharedPrefix(a + largest, largestSize, d, dcRankReady) ;
          largest = i ;
          largestSize = j - i ;
        }
        else if (j - i > 1)
          SortSharedPrefix(a + i, j - i, d, dcRankReady) ;
      }
      a += largest ;
      m = largestSize ;
    }
  }

  // Add the number of suffixes starting with each prefix of prefixWidth characters.
  // a is sorted by the keys, which are for the first characters of the suffixes.
  void CountPrefix(const struct _suffixElem *a, size_t m, int prefixWidth, std::pair<size_t, size_t> *prefixCount) const
  {
    size_t i, j ;
    const int shift = _keyBits - prefixWidth * _charBits ;
    for (i = 0 ; i < m ; i = j)
    {
      const WORD prefix = a[i].key >> shift ;
      for (j = i + 1 ; j < m && (a[j].key >> shift) == prefix ; ++j)
        ;
      // A prefix can be in several chunks
      __atomic_fetch_add(&prefixCount[prefix].second, j - i, __ATOMIC_RELAXED) ;
    }
  }

  // Sort the suffixes, where their keys are for their first characters
  void SortSuffixes(struct _suffixElem *a, size_t m, bool dcRankReady, 
      int prefixWidth = 0, std::pair<size_t, size_t> *prefixCount = NULL) const
  {
    size_t i, j ;
    const size_t ahead = 16 ;
    SortByKey(a, m) ;
    if (prefixCount != NULL)
      CountPrefix(a, m, prefixWidth, prefixCount) ;
    for (i = 0 ; i < m ; i = j)
    {
      if (i + ahead + 1 < m && a[i + ahead].key == a[i + ahead + 1].key)
        CACHE_PREFETCH(_W + (Pos(a[i + ahead]) + _keyChars) * _charBits / WORDBITS) ;
      for (j = i + 1 ; j < m && a[j].key == a[i].key ; ++j)
        ;
      if (j - i > 1)
        SortSharedPrefix(a + i, j - i, _keyChars, dcRankReady) ;
    }
  }

  // Put elements to their chunks from several threads. Each thread has its own object.
  class ChunkFiller
  {
  private:
    static const int _bufferSize = 32 ;
    struct _suffixElem *_elems ;
    std::vector< std::atomic<size_t> > &_filled ;
    std::vector<struct _suffixElem> _buffer ;
    std::vector<int> _buffered ;

    void Flush(size_t chunk)
    {
      size_t s = _filled[chunk].fetch_add(_buffered[chunk], std::memory_order_relaxed) ;
      memcpy(_elems + s, _buffer.data() + chunk * _bufferSize, sizeof(_buffer[0]) * _buffered[chunk]) ;
      _buffered[chunk] = 0 ;
    }
  public:
    // filled: the index in elems of the next element for each chunk
    ChunkFiller(struct _suffixElem *elems, std::vector< std::atomic<size_t> > &filled):
      _elems(elems), _filled(filled), _buffer(filled.size() * _bufferSize), _buffered(filled.size(), 0) {}

    ~ChunkFiller()
    {
      for (size_t i = 0 ; i < _buffered.size() ; ++i)
        Flush(i) ;
    }

    void Add(size_t chunk, WORD key, WORD info)
    {
      struct _suffixElem &e = _buffer[chunk * _bufferSize + _buffered[chunk]] ;
      e.key = key ;
      e.info = info ;
      if (++_buffered[chunk] == _bufferSize)
        Flush(chunk) ;
    }
  } ;

  // The next set bit in B[i..n), n if there is no such bit
  static size_t NextSetBit(const WORD *B, size_t i, size_t n)
  {
    if (i >= n)
      return n ;
    size_t k = i / WORDBITS ;
    WORD w = B[k] >> (i % WORDBITS) << (i % WORDBITS) ;
    while (w == 0)
    {
      ++k ;
      if (k * WORDBITS >= n)
        return n ;
      w = B[k] ;
    }
    return MIN(k * WORDBITS + Utils::CountTrailingZeros(w), n) ;
  }

  static void AtomicBitSet(WORD *B, size_t i)
  {
    __atomic_fetch_or(B + i / WORDBITS, 1ull << (i % WORDBITS), __ATOMIC_RELAXED) ;
  }

  // Call f(s, e) for the groups [s, e) with more than one element, given the starts of the groups in B
  template <class Func>
  static void ForEachTieGroup(const WORD *B, size_t n, int threadCnt, Func f)
  {
    const size_t blockSize = 1<<14 ; // multiple of WORDBITS
    std::atomic<size_t> nextBlock(0) ;
    ParallelUtils::RunThreads(threadCnt, [&](int tid)
    {
      while (1)
      {
        size_t s = nextBlock.fetch_add(1) * blockSize ;
        if (s >= n)
          break ;
        size_t e = MIN(s + blockSize, n) ;
        size_t i = NextSetBit(B, s, e) ;
        while (i < e)
        {
          size_t j = NextSetBit(B, i + 1, n) ;
          if (j - i > 1)
            f(tid, i, j) ;
          i = j ;
        }
      }
    }) ;
  }

  // Sort the suffixes in the difference cover: first by their first _v characters, and then with
  // the prefix doubling method from Larsson and Sadakane.
  // The suffixes are represented by their compact index. _v is the period, so
  // the compact index of position i+k*_v is the compact index of i plus k*_m.
  // batchSize: the number of suffixes that can be held as _suffixElem
  template <class T>
  void SortDifferenceCover(T *sa, T *rank, size_t batchSize, int threadCnt)
  {
    size_t i, j ;
    const size_t dcSize = _dcSize ;
    const int bucketBits = 16 ;
    const int bucketShift = _keyBits - bucketBits ;
    const size_t bucketCnt = 1ull<<bucketBits ;
    const size_t periodCnt = DIV_CEIL(_n, _v) ;
    const size_t periodBlock = MAX((size_t)1, (size_t)(1<<20) / _v) ;

    // Chunks are from the first bits of the key
    std::vector< std::vector<size_t> > threadCount(threadCnt) ;
    std::atomic<size_t> nextBlock(0) ;
    ParallelUtils::RunThreads(threadCnt, [&](int tid)
    {
      std::vector<size_t> &count = threadCount[tid] ;
      count.assign(bucketCnt, 0) ;
      size_t c ;
      while ((c = nextBlock.fetch_add(periodBlock)) < periodCnt)
        ForEachDcPos(c, MIN(c + periodBlock, periodCnt), [&](size_t p) { ++count[ReadKey(p) >> bucketShift] ; }) ;
    }) ;

    const size_t chunkSize = MAX((size_t)1, batchSize / (4 * threadCnt)) ;
    std::vector<size_t> bucketToChunk(bucketCnt) ;
    std::vector<size_t> chunkStart(1, 0) ; // the index in sa
    std::vector<size_t> chunkFirstBucket(1, 0) ;
    size_t sum = 0 ;
    for (i = 0 ; i < bucketCnt ; ++i)
    {
      size_t count = 0 ;
      for (j = 0 ; j < (size_t)threadCnt ; ++j)
        count += threadCount[j][i] ;
      if (sum > chunkStart.back() && sum + count - chunkStart.back() > chunkSize)
      {
        chunkStart.push_back(sum) ;
        chunkFirstBucket.push_back(i) ;
      }
      bucketToChunk[i] = chunkStart.size() - 1 ;
      sum += count ;
    }
    chunkStart.push_back(sum) ;
    chunkFirstBucket.push_back(bucketCnt) ;
    std::vector< std::vector<size_t> >().swap(threadCount) ;

    // groupStart: whether a suffix is different from the previous one considering the current number of characters
    std::vector<WORD> groupStart(Utils::BitsToWords(dcSize), 0) ;
    struct _suffixElem *elems = NULL ;
    size_t elemCapacity = 0 ;
    size_t chunkCnt = chunkStart.size() - 1 ;
    for (i = 0 ; i < chunkCnt ; i = j)
    {
      for (j = i + 1 ; j < chunkCnt && chunkStart[j + 1] - chunkStart[i] <= batchSize ; ++j)
        ;
      size_t batchStart = chunkStart[i] ;
      size_t size = chunkStart[j] - batchStart ;
      if (size > elemCapacity)
      {
        free(elems) ;
        elems = MallocElems(size) ;
        elemCapacity = size ;
      }

      std::vector< std::atomic<size_t> > filled(j - i) ;
      for (size_t k = i ; k < j ; ++k)
        filled[k - i] = chunkStart[k] - batchStart ;
      nextBlock = 0 ;
      ParallelUtils::RunThreads(threadCnt, [&](int tid)
      {
        ChunkFiller filler(elems, filled) ;
        const size_t firstBucket = chunkFirstBucket[i] ;
        const size_t batchBuckets = chunkFirstBucket[j] - firstBucket ;
        size_t c ;
        while ((c = nextBlock.fetch_add(periodBlock)) < periodCnt)
          ForEachDcPos(c, MIN(c + periodBlock, periodCnt), [&](size_t p)
          {
            WORD key = ReadKey(p) ;
            size_t bucket = key >> bucketShift ;
            if (bucket - firstBucket < batchBuckets)
              filler.Add(bucketToChunk[bucket] - i, key, p) ;
          }) ;
      }) ;

      std::atomic<size_t> nextChunk(i) ;
      ParallelUtils::RunThreads(threadCnt, [&](int tid)
      {
        size_t c ;
        while ((c = nextChunk.fetch_add(1)) < j)
        {
          struct _suffixElem *a = elems + (chunkStart[c] - batchStart) ;
          size_t m = chunkStart[c + 1] - chunkStart[c] ;
          SortSuffixes(a, m, false) ;
          for (size_t k = 0 ; k < m ; ++k)
          {
            sa[chunkStart[c] + k] = CompactIndex(Pos(a[k])) ;
            if (!(a[k].info & SUFFIX_TIE_FLAG))
              AtomicBitSet(groupStart.data(), chunkStart[c] + k) ;
          }
        }
      }) ;
    }
    free(elems) ;

    // The rank is the index of the last element in the group.
    // So the rank of other groups does not change when a group is split.
    const size_t rankBlock = 1<<16 ;
    nextBlock = 0 ;
    ParallelUtils::RunThreads(threadCnt, [&](int tid)
    {
      size_t s ;
      while ((s = nextBlock.fetch_add(rankBlock)) < dcSize)
      {
        size_t e = MIN(s + rankBlock, dcSize) ;
        for (size_t k = s ; k < e ; )
        {
          size_t groupEnd = NextSetBit(groupStart.data(), k + 1, dcSize) ;
          size_t r = groupEnd - 1 ;
          for ( ; k < groupEnd && k < e ; ++k)
            rank[sa[k]] = r ;
        }
      }
    }) ;

    std::vector<WORD> newGroupStart(groupStart) ;
    std::vector< std::vector<struct _suffixElem> > threadElems(threadCnt) ;
    for (size_t shift = _m ; ; shift *= 2)
    {
      std::atomic<bool> hasTie(false) ;
      // Sort each group. The ranks can only be updated after all the groups are sorted
      ForEachTieGroup(groupStart.data(), dcSize, threadCnt, [&](int tid, size_t s, size_t e)
      {
        std::vector<struct _suffixElem> &a = threadElems[tid] ;
        size_t k, m = e - s ;
        a.resize(m) ;
        for (k = 0 ; k < m ; ++k)
        {
          size_t x = sa[s + k] ;
          a[k].info = x ;
          a[k].key = x + shift < dcSize ? (WORD)rank[x + shift] + 1 : 0 ;
        }
        SortByKey(a.data(), m) ;
        for (k = 0 ; k < m ; ++k)
        {
          sa[s + k] = a[k].info ;
          if (k > 0)
          {
            if (a[k].key != a[k - 1].key)
              AtomicBitSet(newGroupStart.data(), s + k) ;
            else if (!hasTie)
              hasTie = true ;
          }
        }
      }) ;

      ForEachTieGroup(groupStart.data(), dcSize, threadCnt, [&](int tid, size_t s, size_t e)
      {
        size_t r = e - 1 ;
        for (size_t k = e ; k > s ; --k)
        {
          rank[sa[k - 1]] = r ;
          if (Utils::BitRead(newGroupStart.data(), k - 1))
            r = k - 2 ;
        }
      }) ;
      if (!hasTie)
        break ;
      groupStart = newGroupStart ;
    }
  }

  // Call f(p) for all the difference cover positions in the periods [s, e)
  template <class Func>
  void ForEachDcPos(size_t s, size_t e, Func f) const
  {
    for (size_t c = s ; c < e ; ++c)
    {
      for (size_t i = 0 ; i < _m ; ++i)
      {
        size_t p = c * _v + _dcs[i] ;
        if (p >= _n)
          return ;
        f(p) ;
      }
    }
  }

  // Chunks ======================================================
  template <class T>
  void GenerateCuts(const T *dcSA, size_t chunkSize)
  {
    size_t i ;
    size_t stride = DIV_CEIL(_dcSize, DIV_CEIL(_n, chunkSize)) ;
    _cuts.assign(1, _n) ; // placeholder for the first chunk
    for (i = stride ; i < _dcSize ; i += stride)
      _cuts.push_back(CompactIndexToPos(dcSA[i])) ;
    _chunkCnt = _cuts.size() ;
  }

  void InitCutTables()
  {
    size_t i, j ;
    _cutKeys.assign(_chunkCnt, 0) ;
    for (i = 1 ; i < _chunkCnt ; ++i)
      _cutKeys[i] = ReadKey(_cuts[i]) ;
    size_t tableSize = 1ull<<_cutTableBits ;
    _cutTable.assign(tableSize + 1, _chunkCnt - 1) ;
    j = 0 ;
    for (i = 0 ; i < tableSize ; ++i)
    {
      while (j + 1 < _chunkCnt && _cutKeys[j + 1] < ((WORD)i << (_keyBits - _cutTableBits)))
        ++j ;
      _cutTable[i] = j ;
    }
  }

  // @return: the chunk of the suffix at position p
  size_t FindChunk(size_t p, WORD key) const
  {
    size_t x = key >> (_keyBits - _cutTableBits) ;
    size_t lo = _cutTable[x] ; // the lower bound is no larger than the suffix
    size_t hi = _cutTable[x + 1] ;
    if (lo == hi)
      return lo ;
    lo = (std::lower_bound(_cutKeys.begin() + lo + 1, _cutKeys.begin() + hi + 1, key) - _cutKeys.begin()) - 1 ;
    if (lo == hi || _cutKeys[lo + 1] != key)
      return lo ;

    // Need more characters to compare with the cuts of the same key
    hi = (std::upper_bound(_cutKeys.begin() + lo + 1, _cutKeys.begin() + hi + 1, key) - _cutKeys.begin()) - 1 ;
    while (lo < hi)
    {
      size_t mid = (lo + hi + 1) / 2 ;
      if (p != _cuts[mid] && LessSuffix(p, _cuts[mid], 0))
        hi = mid - 1 ;
      else
        lo = mid ;
    }
    return lo ;
  }

  // Run f(tid, s, e) on the segments [s,e) of the text
  template <class Func>
  void ForEachTextSegment(int threadCnt, Func f) const
  {
    const size_t segmentSize = MAX((size_t)1<<18, DIV_CEIL(_n, 64 * (size_t)threadCnt)) ;
    std::atomic<size_t> next(0) ;
    ParallelUtils::RunThreads(threadCnt, [&](int tid)
    {
      size_t s ;
      while ((s = next.fetch_add(segmentSize)) < _n)
        f(tid, s, MIN(s + segmentSize, _n)) ;
    }) ;
  }

  void SetText(const FixedSizeElemArray &T, size_t n)
  {
    _W = T.GetData() ;
    _n = n ;
    _charBits = T.GetElemLength() ;
    _keyChars = WORDBITS / _charBits ;
    _keyBits = _keyChars * _charBits ;
    _charMask = MASK(_charBits) ;
  }

public:
  SuffixArrayGenerator()
  {
    _W = NULL ;
    _n = 0 ;
    _chunkCnt = 0 ;
    _dcSize = 0 ;
    _dcRank32 = NULL ;
    _dcRank64 = NULL ;
  }

  ~SuffixArrayGenerator()
  {
    Free() ;
  }

  void Free()
  {
    free(_dcRank32) ;
    free(_dcRank64) ;
    _dcRank32 = NULL ;
    _dcRank64 = NULL ;
    _cuts.clear() ;
    _cutKeys.clear() ;
    _chunkStart.clear() ;
    _chunkCnt = 0 ;
  }

  template <class IntType>
  static IntType *MallocDcArray(size_t size)
  {
    IntType *ret = (IntType *)Utils::MallocHuge(sizeof(IntType) * MAX(size, (size_t)1)) ;
    if (ret == NULL)
    {
      Utils::PrintLog("ERROR: failed to allocate the memory for %lu difference cover points. Please try a larger --dcv.", size) ;
      exit(EXIT_FAILURE) ;
    }
    return ret ;
  }

  static struct _suffixElem *MallocElems(size_t size)
  {
    struct _suffixElem *ret = (struct _suffixElem *)Utils::MallocHuge(sizeof(struct _suffixElem) * MAX(size, (size_t)1)) ;
    if (ret == NULL)
    {
      Utils::PrintLog("ERROR: failed to allocate the memory for sorting %lu suffixes. Please try a smaller --bmax.", size) ;
      exit(EXIT_FAILURE) ;
    }
    return ret ;
  }

  // The memory for the ranks of the difference cover in the unit of bytes
  static size_t EstimateDcRankSpace(size_t n, int dcv)
  {
    size_t size = DIV_CEIL(n, dcv) * DifferenceCover::EstimateCoverSize(dcv) ;
    return size * (size <= UINT32_MAX ? sizeof(uint32_t) : sizeof(uint64_t)) ;
  }

  // Sort the difference cover and find the chunks.
  // T has to be available when using this object.
  // chunkSize: the expected chunk size
  // batchSize: the number of suffixes that can be sorted together
  // @return: the number of chunks
  size_t Init(const FixedSizeElemArray &T, size_t n, size_t chunkSize, int dcv, size_t batchSize, int threadCnt)
  {
    size_t i ;
    Free() ;
    SetText(T, n) ;
    _dc.Free() ;
    _dc = DifferenceCover() ; // It could hold a part of a damaged checkpoint
    _dc.Init(dcv) ;
    InitDifferenceCoverTables() ;
    _dcSize = _dc.GetSize(n) ;

    Utils::PrintLog("Start to sort %lu difference cover points.", _dcSize) ;
    if (_dcSize <= UINT32_MAX)
    {
      uint32_t *sa = MallocDcArray<uint32_t>(_dcSize) ;
      uint32_t *rank = MallocDcArray<uint32_t>(_dcSize) ;
      SortDifferenceCover(sa, rank, batchSize, threadCnt) ;
      GenerateCuts(sa, chunkSize) ;
      free(sa) ;
      _dcRank32 = rank ;
    }
    else
    {
      uint64_t *sa = MallocDcArray<uint64_t>(_dcSize) ;
      uint64_t *rank = MallocDcArray<uint64_t>(_dcSize) ;
      SortDifferenceCover(sa, rank, batchSize, threadCnt) ;
      GenerateCuts(sa, chunkSize) ;
      free(sa) ;
      _dcRank64 = rank ;
    }
    InitCutTables() ;

    // Find the size of the chunks
    Utils::PrintLog("Start to calculate the size of %lu chunks.", _chunkCnt) ;
    std::vector< std::vector<size_t> > threadChunkSize(threadCnt) ;
    for (i = 0 ; i < (size_t)threadCnt ; ++i)
      threadChunkSize[i].assign(_chunkCnt, 0) ;
    ForEachTextSegment(threadCnt, [&](int tid, size_t s, size_t e)
    {
      size_t *size = threadChunkSize[tid].data() ;
      ScanKeys(s, e, [&](size_t p, WORD key, WORD prev) { ++size[FindChunk(p, key)] ; }) ;
    }) ;

    _chunkStart.assign(_chunkCnt + 1, 0) ;
    for (i = 0 ; i < _chunkCnt ; ++i)
    {
      _chunkStart[i + 1] = _chunkStart[i] ;
      for (int j = 0 ; j < threadCnt ; ++j)
        _chunkStart[i + 1] += threadChunkSize[j][i] ;
    }
    Utils::PrintLog("Finish initializing suffix array generator.") ;
    return _chunkCnt ;
  }

  size_t GetChunkCount() const
  {
    return _chunkCnt ;
  }

  // The index of the first suffix of the chunk in the suffix array
  size_t GetChunkStart(size_t i) const
  {
    return _chunkStart[i] ;
  }

  static size_t GetPos(const struct _suffixElem &e)
  {
    return Pos(e) ;
  }

  static int GetPrecedingChar(const struct _suffixElem &e)
  {
    return (e.info >> SUFFIX_POS_BITS) & 255 ;
  }

  static bool IsSelected(const struct _suffixElem &e)
  {
    return e.info & SUFFIX_SELECTED_FLAG ;
  }

  // Extract the suffixes in chunks [from, to). They will be put in elems by chunks, without other order.
  // selected: the positions to mark, in increasing order
  void ExtractChunks(size_t from, size_t to, const std::vector<size_t> &selected, int threadCnt,
      struct _suffixElem *elems) const
  {
    std::vector< std::atomic<size_t> > filled(to - from) ;
    for (size_t i = from ; i < to ; ++i)
      filled[i - from] = _chunkStart[i] - _chunkStart[from] ;
    // The suffixes with key out of this range are not in these chunks
    const WORD minKey = from == 0 ? 0 : _cutKeys[from] ;
    const WORD keyRange = (to == _chunkCnt ? MASK_ARRAY[_keyBits] : _cutKeys[to]) - minKey ;

    const size_t segmentSize = MAX((size_t)1<<18, DIV_CEIL(_n, 16 * (size_t)threadCnt)) ;
    std::atomic<size_t> next(0) ;
    ParallelUtils::RunThreads(threadCnt, [&](int tid)
    {
      ChunkFiller filler(elems, filled) ;
      size_t s ;
      while ((s = next.fetch_add(segmentSize)) < _n)
      {
        std::vector<size_t>::const_iterator nextSelected = std::lower_bound(selected.begin(), selected.end(), s) ;
        size_t nextSelectedPos = nextSelected == selected.end() ? _n : *nextSelected ;
        ScanKeys(s, MIN(s + segmentSize, _n), [&](size_t p, WORD key, WORD prev)
        {
          WORD flag = 0 ;
          if (p == nextSelectedPos)
          {
            flag = SUFFIX_SELECTED_FLAG ;
            ++nextSelected ;
            nextSelectedPos = nextSelected == selected.end() ? _n : *nextSelected ;
          }
          if (key - minKey > keyRange)
            return ;
          size_t chunk = FindChunk(p, key) - from ; // It also handles the chunk before from
          if (chunk < to - from)
            filler.Add(chunk, key, p | (prev << SUFFIX_POS_BITS) | flag) ;
        }) ;
      }
    }) ;
  }

  // Sort the suffixes from ExtractChunks. It can be the elements in one chunk.
  // prefixCount: if not NULL, the number of suffixes starting with each prefix of prefixWidth
  //   characters is added to the second value. The first character is in the highest bits of the
  //   index, and a suffix with less characters is padded with 0. 
  void SortChunk(struct _suffixElem *elems, size_t m, int prefixWidth = 0, std::pair<size_t, size_t> *prefixCount = NULL) const
  {
    SortSuffixes(elems, m, true, prefixWidth, prefixCount) ;
  }

  // Use the Theorem 2 from "Fast Lightweight Suffix Array Construction and Checking"
  // The simpler implementation requiring creating ISA, so it is memory intensive
  static bool ValidateSA(const FixedSizeElemArray &T, size_t n, const size_t *sa)
  {
    size_t i ;
    std::vector<size_t> isa(n, n) ;
    for (i = 0 ; i < n ; ++i)
    {
      if (sa[i] >= n || isa[sa[i]] != n)
        return false ;
      isa[sa[i]] = i ;
    }
    for (i = 1 ; i < n ; ++i)
    {
      size_t a = sa[i - 1] ;
      size_t b = sa[i] ;
      if (T.Read(a) > T.Read(b))
        return false ;
      if (T.Read(a) == T.Read(b)
          && (b + 1 == n || (a + 1 < n && isa[a + 1] > isa[b + 1])))
        return false ;
    }
    return true ;
  }

  void Save(FILE *fp)
  {
    _dc.Save(fp) ;
    SAVE_VAR(fp, _dcSize) ;
    if (_dcRank32 != NULL)
      SAVE_ARR(fp, _dcRank32, _dcSize) ;
    else
      SAVE_ARR(fp, _dcRank64, _dcSize) ;
    SAVE_VAR(fp, _chunkCnt) ;
    SAVE_ARR(fp, _cuts.data(), _chunkCnt) ;
    SAVE_ARR(fp, _chunkStart.data(), _chunkCnt + 1) ;
  }

  // T should be the same as in the Init before the Save.
  // @return: whether the file is complete
  bool Load(FILE *fp, const FixedSizeElemArray &T, size_t n)
  {
    Free() ;
    SetText(T, n) ;
    _dc.Load(fp) ;
    InitDifferenceCoverTables() ;
    LOAD_VAR(fp, _dcSize) ;
    if (_dcSize <= UINT32_MAX)
    {
      _dcRank32 = MallocDcArray<uint32_t>(_dcSize) ;
      LOAD_ARR(fp, _dcRank32, _dcSize) ;
    }
    else
    {
      _dcRank64 = MallocDcArray<uint64_t>(_dcSize) ;
      LOAD_ARR(fp, _dcRank64, _dcSize) ;
    }
    LOAD_VAR(fp, _chunkCnt) ;
    _cuts.resize(_chunkCnt) ;
    LOAD_ARR(fp, _cuts.data(), _chunkCnt) ;
    _chunkStart.resize(_chunkCnt + 1) ;
    if (LOAD_ARR(fp, _chunkStart.data(), _chunkCnt + 1) != _chunkCnt + 1)
      return false ;
    InitCutTables() ;
    return true ;
  }
} ;
}

#endif
