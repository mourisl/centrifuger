// Compare the BWT and the prefix ranges from FMBuilder with a brute-force suffix array on random small texts.
// The texts are repetitive, and the parameters are small, so all the code for ties, chunks and the end of the text is used.
// Compile: g++ -std=c++11 -O3 -msse4.2 -o suffix_array_test suffix_array_test.cpp -lpthread
// Usage: suffix_array_test [number of cases] [seed]
#include <stdio.h>

#include <algorithm>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "../compactds/FMBuilder.hpp"

using namespace compactds ;

static std::mt19937 rng ;

static size_t Pick(std::initializer_list<size_t> list)
{
  return list.begin()[rng() % list.size()] ;
}

static std::string RandomText(int alphabetSize)
{
  std::string ret ;
  int partCnt = 1 + rng() % 6 ;
  for (int i = 0 ; i < partCnt ; ++i)
  {
    size_t len = Pick({12, 31, 32, 33, 64, 100, 1000, 2000}) ;
    if (ret.size() > 0 && rng() % 3 == 0) // repeat a previous part
    {
      size_t start = rng() % ret.size() ;
      ret += ret.substr(start, len) ;
      continue ;
    }
    size_t unit = Pick({1, 2, 3, 7, 50, 333, len, len}) ;
    std::string s ;
    for (size_t j = 0 ; j < len ; ++j)
      s += j < unit ? (char)(rng() % alphabetSize) : s[j - unit] ;
    for (int j = rng() % 3 ; j > 0 ; --j)
      s[rng() % len] = rng() % alphabetSize ;
    ret += s ;
  }
  return ret ;
}

int main(int argc, char *argv[])
{
  int caseCnt = argc > 1 ? atoi(argv[1]) : 1000 ;
  int seed = argc > 2 ? atoi(argv[2]) : 1 ;
  int failed = 0 ;
  if (freopen("/dev/null", "w", stderr) == NULL) // the log
    return 1 ;
  for (int t = 0 ; t < caseCnt ; ++t)
  {
    rng.seed(seed * 1000003 + t) ;
    const int alphabetSize = rng() % 3 ? 4 : 21 ;
    const int bits = Utils::Log2Ceil(alphabetSize) ;
    std::string s = RandomText(alphabetSize) ;
    const size_t n = s.size() ;
    size_t i ;
    FixedSizeElemArray T, BWT ;
    T.Malloc(bits, n) ;
    for (i = 0 ; i < n ; ++i)
      T.Write(i, s[i]) ;

    struct _FMBuilderParam param ;
    param.printLog = false ;
    param.threadCnt = 1 + rng() % 3 ;
    param.saBlockSize = Pick({1, 1000, 1<<24}) ;
    param.saDcv = Pick({14, 33, 64, 100, 512, 4096}) ;
    param.precomputeWidth = 1 + rng() % (alphabetSize == 4 ? 10 : 3) ;
    param.sampleRate = Pick({1, 3, 16}) ;
    param.selectedISA[n / 2] = 0 ;
    size_t firstISA = 0 ;
    FMBuilder::Build(T, n, alphabetSize, BWT, firstISA, param) ;

    std::vector<size_t> sa(n) ;
    for (i = 0 ; i < n ; ++i)
      sa[i] = i ;
    std::sort(sa.begin(), sa.end(), [&](size_t a, size_t b) { return s.compare(a, n, s, b, n) < 0 ; }) ;
    bool good = true ;
    std::map<size_t, std::pair<size_t, size_t> > ranges ;
    for (i = 0 ; i < n ; ++i)
    {
      size_t p = sa[i] ;
      good = good && (int)BWT.Read(i) == s[p > 0 ? p - 1 : n - 1] ;
      good = good && (p == 0) == (firstISA == i) ;
      good = good && (i % param.sampleRate != 0 || param.sampledSA.Read(i / param.sampleRate) == p) ;
      good = good && (p != n / 2 || (param.selectedSA.size() == 1 && param.selectedSA.count(i) == 1)) ;
      if (p + param.precomputeWidth <= n)
      {
        std::pair<size_t, size_t> &r = ranges[ T.PackRead(p, param.precomputeWidth) ] ;
        if (r.second == 0)
          r.first = i ;
        ++r.second ;
      }
    }
    for (i = 0 ; i < param.precomputeSize ; ++i)
      good = good && param.precomputedRange[i] == (ranges.count(i) ? ranges[i] : std::pair<size_t, size_t>(0, 0)) ;
    param.Free() ;
    if (!good)
    {
      ++failed ;
      printf("case %d of seed %d is wrong: length %lu, alphabet %d, dcv %d, block size %lu, threads %lu\n", 
          t, seed, n, alphabetSize, param.saDcv, param.saBlockSize, param.threadCnt) ;
    }
  }
  printf("%d of %d cases are wrong\n", failed, caseCnt) ;
  return failed > 0 ;
}
