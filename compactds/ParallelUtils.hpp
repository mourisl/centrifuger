#ifndef _MOURISL_COMPACTDS_PARALLELUTILS
#define _MOURISL_COMPACTDS_PARALLELUTILS

#include <atomic>
#include <thread>
#include <vector>

#include "Utils.hpp"

namespace compactds {
class ParallelUtils
{
public:
  // Run f(0), ..., f(threadCnt - 1) at the same time
  template <class Func>
  static void RunThreads(int threadCnt, Func f)
  {
    if (threadCnt <= 1)
    {
      f(0) ;
      return ;
    }
    std::vector<std::thread> threads ;
    for (int i = 0 ; i < threadCnt ; ++i)
      threads.push_back(std::thread(f, i)) ;
    for (int i = 0 ; i < threadCnt ; ++i)
      threads[i].join() ;
  }

  // Run f(0), ..., f(n - 1), where a thread takes the next one when it is free
  template <class Func>
  static void ForEach(size_t n, int threadCnt, Func f)
  {
    std::atomic<size_t> next(0) ;
    RunThreads((size_t)threadCnt < n ? threadCnt : (int)n, [&](int tid)
    {
      size_t i ;
      while ((i = next.fetch_add(1)) < n)
        f(i) ;
    }) ;
  }
} ;

// Write consecutive elements of l bits from the start-th element of W. These elements should be 0 before.
// Different threads can write to different ranges, even if the ranges share a WORD.
class PackedRangeWriter
{
private:
  WORD *_W ; // current word
  int _l ;
  int _offset ; // the number of used bits in _w
  WORD _w ;
  bool _shared ; // current word could have elements from the previous range

  void Flush()
  {
    if (_shared)
      __atomic_fetch_or(_W, _w, __ATOMIC_RELAXED) ;
    else
      *_W = _w ;
  }
public:
  PackedRangeWriter(WORD *W, int l, size_t start)
  {
    _W = W + start * l / WORDBITS ;
    _l = l ;
    _offset = start * l % WORDBITS ;
    _w = 0 ;
    _shared = true ;
  }

  // The object should not be copied after Add
  ~PackedRangeWriter()
  {
    _shared = true ;
    if (_w != 0)
      Flush() ;
  }

  void Add(WORD x)
  {
    _w |= x << _offset ;
    _offset += _l ;
    if (_offset >= WORDBITS)
    {
      Flush() ;
      _shared = false ;
      ++_W ;
      _offset -= WORDBITS ;
      _w = _offset > 0 ? x >> (_l - _offset) : 0 ;
    }
  }
} ;
}

#endif
