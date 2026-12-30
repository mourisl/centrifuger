// Checks that the batch functions of the FM index give the same results as the one by one functions.
// Compile: g++ -std=c++11 -O3 -msse4.2 -o batch_search_test batch_search_test.cpp -lpthread
// Usage: batch_search_test index_prefix protein(0/1) [seed]
#include <stdio.h>
#include <stdlib.h>

#include <random>
#include <string>
#include <vector>

#include "../compactds/FMIndex.hpp"
#include "../compactds/Sequence_RunBlock.hpp"
#include "../compactds/Sequence_RunBlockOneTree.hpp"

using namespace compactds ;

template <class SeqClass>
int Test(const char *fileName, const char *alphabet, int seed)
{
  FMIndex<SeqClass> fm ;
  FILE *fp = fopen(fileName, "r") ;
  if (fp == NULL)
    return 1 ;
  fm.Load(fp) ;
  fclose(fp) ;

  std::mt19937_64 rng(seed) ;
  const size_t n = fm.GetSize() ;
  const size_t alphabetSize = strlen(alphabet) ;
  size_t i, wrong = 0 ;

  // Strings from the index by walking backward, with some changed or unknown characters
  std::vector<std::string> strings(3000) ;
  for (i = 0 ; i < strings.size() ; ++i)
  {
    size_t p = rng() % n, len = rng() % 200 ;
    std::string &s = strings[i] ;
    while (s.size() < len)
    {
      char c ;
      fm.InverseSelect(p, c) ;
      p = fm.BackwardExtend(p) ;
      s.push_back(rng() % 60 ? c : alphabet[rng() % alphabetSize]) ;
      if (rng() % 300 == 0)
        s.push_back("N?acgt\xff"[rng() % 7]) ;
    }
    s.assign(s.rbegin(), s.rend()) ;
  }

  std::vector<struct _backwardSearchTask> tasks(strings.size()) ;
  for (i = 0 ; i < tasks.size() ; ++i)
  {
    tasks[i].s = strings[i].c_str() ;
    tasks[i].m = strings[i].size() ;
  }
  size_t searchCnt = 0 ;
  fm.BackwardSearchBatch(tasks.data(), tasks.size(), [&](size_t k) -> bool
  {
    struct _backwardSearchTask &t = tasks[k] ;
    size_t sp = 1, ep = 0 ;
    size_t l = fm.BackwardSearch(&strings[k][0], t.m, sp, ep) ;
    ++searchCnt ;
    if (l != t.l || sp != t.sp || ep != t.ep)
      ++wrong ;
    if (t.m <= t.l + 1)
      return false ;
    t.m -= t.l + 1 ;
    return true ;
  }) ;

  std::vector<size_t> positions(20000), sa(positions.size()) ;
  for (i = 0 ; i < positions.size() ; ++i)
    positions[i] = i < 200 && i < n ? i : rng() % n ;
  fm.BackwardToSampledSABatch(positions.data(), positions.size(), sa.data()) ;
  for (i = 0 ; i < positions.size() ; ++i)
  {
    size_t l ;
    if (fm.BackwardToSampledSA(positions[i], l) != sa[i])
      ++wrong ;
  }
  printf("%zu searches and %zu positions, %zu wrong\n", searchCnt, positions.size(), wrong) ;
  return searchCnt < strings.size() || wrong > 0 ;
}

int main(int argc, char *argv[])
{
  if (argc < 3)
    return 1 ;
  std::string fileName = std::string(argv[1]) + ".1.cfr" ;
  int seed = argc > 3 ? atoi(argv[3]) : 1 ;
  if (atoi(argv[2]))
    return Test<Sequence_RunBlockOneTree>(fileName.c_str(), "ACDEFGHIKLMNPQRSTVWY", seed) ;
  return Test<Sequence_RunBlock>(fileName.c_str(), "ACGT", seed) ;
}
