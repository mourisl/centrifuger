#ifndef _MOURISL_COMPACTDS_SEQUENCE_WAVELETTREE
#define _MOURISL_COMPACTDS_SEQUENCE_WAVELETTREE

#include "Utils.hpp"
#include "Sequence.hpp"

#include <string.h>

#include "Bitvector_Plain.hpp"
#include "ParallelUtils.hpp"
#include "Bitvector_RunLength.hpp"

namespace compactds {
template <class BvClass>
struct _sequence_wavelettree_node
{
  BvClass v ;
  WORD prefix ; // the 
  int prefixLen ; // bits in prefix
  int children[2] ;

  void Save(FILE *fp) 
  {
    SAVE_VAR(fp, prefix) ;
    SAVE_VAR(fp, prefixLen) ;
    SAVE_ARR(fp, children, 2) ;
    v.Save(fp) ;
  }

  void Load(FILE *fp)
  {
    LOAD_VAR(fp, prefix) ;
    LOAD_VAR(fp, prefixLen) ;
    LOAD_ARR(fp, children, 2) ;
    v.Load(fp) ;
  }
} ;

// The implementation of wavelet tree in either
// perfect balanced or huffman shape,
// depending on the choice of alphabet.
template <class BvClass = Bitvector_Plain>
class Sequence_WaveletTree: public Sequence
{
private:
  struct _sequence_wavelettree_node<BvClass> *_T ; 
  int _tNodeCnt ;
  int _selectSpeed ;

  // Based on the pos-th bits (0-index, count from leftside)
  // maxPosToRight: record the maximum distance from pos to right side. 
  // return: the number of 1s
  uint64_t ConvertSequenceToBits(const FixedSizeElemArray &S, const ALPHABET *alphabetMap, int pos, WORD *v, int &maxPosToRight)
  {
    size_t i ;
    size_t n = S.GetSize() ;
    uint64_t ret = 0;
    maxPosToRight = 0 ;

    for (i = 0 ; i < n ; ++i)
    { 
      int codeLen = 0 ;
      int b = _alphabets.Encode( alphabetMap[S.Read(i)], codeLen ) ;
      if (codeLen - pos > maxPosToRight)
        maxPosToRight = codeLen - pos ;
      if (b & (1<<(codeLen - pos - 1)))
      {
        Utils::BitSet(v, i) ; // Assume the array is already initated to be all 0
        ++ret ;
      }
    }
    return ret ;
  }
  
  // Assume left and right's memory has been allocated.
  void SplitSequence(const FixedSizeElemArray &orig, WORD *v,
      FixedSizeElemArray &left, FixedSizeElemArray &right)
  {
    size_t i ;
    size_t len = orig.GetSize() ;
   
    size_t leftLen = 0 ;
    size_t rightLen = 0 ;
    for (i = 0 ; i < len ; ++i)
    {
      if (!Utils::BitRead(v, i))
      {
        left.Write(leftLen, orig.Read(i)) ; 
        ++leftLen ;
      }
      else
      {
        right.Write(rightLen, orig.Read(i)) ;
        ++rightLen ;
      }
    }
  }

  // The recursive function that construct the tree.
  // Assumes that the leaf node always has the brother.
  // depth: how many bits has been processed so far
  // tused: the number of wavelet tree node used so far
  // bufferv: preallcoated memory to holding temporary bit array
  // return: node id (index in T)
  int BuildTree(const FixedSizeElemArray &S, const ALPHABET *alphabetMap, int depth, WORD prefix, WORD *bufferv)
  {
    size_t len = S.GetSize() ;
    int ti = _tNodeCnt ;
    ++_tNodeCnt ;
    int remainingBits ;
    
    memset(bufferv, 0, Utils::BitsToWordBytes(len)) ;
    uint64_t onecnt = ConvertSequenceToBits(S, alphabetMap, depth, bufferv, remainingBits) ;
    _T[ti].v.SetSelectSpeed(_selectSpeed) ;
    _T[ti].v.Init(bufferv, len) ;
    _space += _T[ti].v.GetSpace() - sizeof(_T[ti].v) ;
    _T[ti].prefix = prefix ;
    _T[ti].prefixLen = depth ;
    if (remainingBits == 1 || S.GetSize() == 0)
    {
      // Reach leaf.
      _T[ti].children[0] = _T[ti].children[1] = -1 ;
      return ti ;
    }
    FixedSizeElemArray leftS, rightS ; // the memory should be automatically released
    leftS.Malloc(S.GetElemLength(), len - onecnt) ;
    rightS.Malloc(S.GetElemLength(), onecnt) ;
    SplitSequence(S, bufferv, leftS, rightS) ;

    _T[ti].children[0] = BuildTree(leftS, alphabetMap, depth + 1, prefix << 1, bufferv) ;
    _T[ti].children[1] = BuildTree(rightS, alphabetMap, depth + 1, (prefix << 1) | 1ull, bufferv) ;

    return ti ;
  }
  
  // Allocate the nodes of the tree when all the codes have the same length, in the same order as BuildTree.
  // cnt: the number of elements for each code
  // nodeIdx: the node id for each prefix. The prefix of length d is put at 2^d-1+prefix.
  int AllocateTree(const std::vector<size_t> &cnt, int codeLen, int depth, WORD prefix, std::vector<int> &nodeIdx)
  {
    int ti = _tNodeCnt ;
    ++_tNodeCnt ;
    nodeIdx[(1<<depth) - 1 + prefix] = ti ;

    size_t len = 0 ;
    for (size_t i = prefix << (codeLen - depth) ; i < (prefix + 1) << (codeLen - depth) ; ++i)
      len += cnt[i] ;
    _T[ti].v.SetSelectSpeed(_selectSpeed) ;
    _T[ti].v.Malloc(len) ;
    _T[ti].prefix = prefix ;
    _T[ti].prefixLen = depth ;
    if (depth == codeLen - 1 || len == 0)
      _T[ti].children[0] = _T[ti].children[1] = -1 ;
    else
    {
      _T[ti].children[0] = AllocateTree(cnt, codeLen, depth + 1, prefix << 1, nodeIdx) ;
      _T[ti].children[1] = AllocateTree(cnt, codeLen, depth + 1, (prefix << 1) | 1ull, nodeIdx) ;
    }
    return ti ;
  }

  int AccessInNode(int ti, size_t i) const
  {
    return _T[ti].v.Access(i) ;
  }

  // Calculate the rank(type, i) in T[ti]
  size_t RankInNode(int ti, int type, size_t i, int inclusive = 1) const
  {
    return _T[ti].v.Rank(type, i, inclusive) ;
  }

  size_t SelectInNode(int ti, int type, size_t i) const
  {
    return _T[ti].v.Select(type, i);
  }

  // Recursive function for Select
  // c: the code for the alphabet.
  // l: the length of the code
  // i: the select we want to query. The ith chracter c.
  // ti: tree node idx
  // depth: the recursive depth
  size_t RecursiveSelect(WORD c, int l, size_t i, int ti, int depth ) const
  {
    int b = (c >> (l-depth-1)) & 1 ;
    if (depth >= l - 1)
    {
      return SelectInNode(ti, b, i) ;
    }
    
    // Need the +1 to convert the index from Select to the rank as the input to Select
    return SelectInNode(ti, b, RecursiveSelect(c, l, i, _T[ti].children[b], depth + 1) + 1 ) ;
  }
public:
  Sequence_WaveletTree() 
  {
    _tNodeCnt = 0 ;
    _selectSpeed = BITVECTOR_DEFAULT_SELECT_SPEED ;
  }

  ~Sequence_WaveletTree() {Free() ;}
  
  void Free() 
  {
    if (_tNodeCnt)
    {
      delete[] _T ;
      _T = NULL ;
      _tNodeCnt = 0 ;
      Sequence::Free() ;
    }
  }

  void SetSelectSpeed(int speed)
  {
    _selectSpeed = speed ;
  }

  size_t GetSpace() {return _space + _alphabets.GetSpace() - sizeof(_alphabets) + sizeof(this) ;} 
  
  // We compactly represent the input sequence as fixed-size element array in a plain fashion
  // just to save some memory when construct the tree.
  void Init(const FixedSizeElemArray &S, size_t sequenceLength, const ALPHABET *alphabetMap)
  {
    _space = 0 ;
    this->_n = sequenceLength ;
    
    if (_alphabets.GetSize() == 0)
      _alphabets.InitFromList(alphabetMap, strlen(alphabetMap)) ;
     
    _T = new struct _sequence_wavelettree_node<BvClass>[_alphabets.GetAlphabetCapacity() - 1] ; 
    _tNodeCnt = 0 ;
    _space += sizeof(*_T) * (_alphabets.GetAlphabetCapacity() - 1) ;
    
    WORD *bufferv = Utils::MallocByBits(sequenceLength) ; 
    BuildTree(S, alphabetMap, 0, 0, bufferv) ;
    free(bufferv) ;
  }

  // The parallel version of Init, which does not need extra memory for the sequence.
  // It requires that BvClass is Bitvector_Plain, and all the characters have the same code length.
  // The sequence is the concatenation of segmentCnt segments, and generate(i, f) should call
  // f(element) for the elements in the i-th segment. It is called twice for each segment.
  template <class Generator>
  void InitFromSegments(size_t segmentCnt, Generator generate, size_t sequenceLength, const ALPHABET *alphabetMap, int threadCnt)
  {
    size_t i, j ;
    this->_n = sequenceLength ;
    if (_alphabets.GetSize() == 0)
      _alphabets.InitFromList(alphabetMap, strlen(alphabetMap)) ;

    const size_t alphabetSize = strlen(alphabetMap) ;
    int codeLen = 0 ;
    std::vector<WORD> codes(alphabetSize) ;
    for (i = 0 ; i < alphabetSize ; ++i)
      codes[i] = _alphabets.Encode(alphabetMap[i], codeLen) ;
    const size_t codeCnt = 1ull<<codeLen ;

    // start: the number of elements for each code before each segment
    std::vector< std::vector<size_t> > start(segmentCnt + 1) ;
    start[0].assign(codeCnt, 0) ;
    ParallelUtils::ForEach(segmentCnt, threadCnt, [&](size_t seg)
    {
      std::vector<size_t> cnt(codeCnt, 0) ;
      generate(seg, [&](WORD c) { ++cnt[codes[c]] ; }) ;
      start[seg + 1].swap(cnt) ;
    }) ;
    for (i = 0 ; i < segmentCnt ; ++i)
      for (j = 0 ; j < codeCnt ; ++j)
        start[i + 1][j] += start[i][j] ;

    _T = new struct _sequence_wavelettree_node<BvClass>[_alphabets.GetAlphabetCapacity() - 1] ; 
    _tNodeCnt = 0 ;
    std::vector<int> nodeIdx(codeCnt - 1, -1) ;
    AllocateTree(start[segmentCnt], codeLen, 0, 0, nodeIdx) ;

    ParallelUtils::ForEach(segmentCnt, threadCnt, [&](size_t seg)
    {
      std::vector<PackedRangeWriter> writers ;
      writers.reserve(codeCnt - 1) ;
      for (int d = 0 ; d < codeLen ; ++d)
      {
        const size_t width = codeCnt >> d ; // the number of codes with the same prefix
        for (size_t p = 0 ; p < codeCnt ; p += width)
        {
          size_t s = 0 ;
          for (size_t k = p ; k < p + width ; ++k)
            s += start[seg][k] ;
          int ti = nodeIdx[(1<<d) - 1 + p / width] ;
          writers.push_back(PackedRangeWriter(ti >= 0 ? _T[ti].v.GetData() : NULL, 1, s)) ;
        }
      }
      PackedRangeWriter *w = writers.data() ;
      generate(seg, [&](WORD c) 
      {
        const WORD code = codes[c] ;
        for (int d = 0 ; d < codeLen ; ++d)
          w[(1<<d) - 1 + (code >> (codeLen - d))].Add( (code >> (codeLen - d - 1)) & 1 ) ;
      }) ;
    }) ;

    ParallelUtils::ForEach(_tNodeCnt, threadCnt, [&](size_t ti) { _T[ti].v.Init() ; }) ;
    _space = sizeof(*_T) * (_alphabets.GetAlphabetCapacity() - 1) ;
    for (i = 0 ; i < (size_t)_tNodeCnt ; ++i)
      _space += _T[i].v.GetSpace() - sizeof(_T[i].v) ;
  }

  // Return: the alphabet at position i.
  ALPHABET Access(size_t i) const 
  {
    int l = 0 ;
    WORD code = 0 ;
    int ti = 0 ;
    for (l = 0 ; ti != -1 ; ++l)
    {
      int b = AccessInNode(ti, i) ;
      code = (code << 1) | b ;
      // Need -1 to convert the rank number to array index.
      // There is no need to check the negativity from -1,
      // because we know the current bit is 0, so rank>=1.
      //i = _T[ti].v.Rank(b, i) - 1 ;
      i = RankInNode(ti, b, i) - 1 ;
      ti = _T[ti].children[b] ;
    }
    return _alphabets.Decode(code, l) ;
  }

  // Return: the number of alphabet c's in [0..i]  
  size_t Rank(ALPHABET c, size_t i, int inclusive = 1) const 
  {
    int l = 0 ; // l: the length of the code
    WORD code = _alphabets.Encode(c, l) ;
    int depth = 0 ;
    int ti = 0 ;
    if (!inclusive) // Since in the wavelet tree, the non-inclusive operation should only
        // happen in the leaf node, so we directly modify i here for simplicity.
    {
      if (i == 0)
        return 0 ;
      else
        --i ;
    }
    for (depth = 0 ; depth < l ; ++depth)
    {
      int b = (code >> (l - depth - 1)) & 1 ;
      
      //i = _T[ti].v.Rank(b, i) ;
      i = RankInNode(ti, b, i) ;
      
      if (i == 0 || depth == l - 1)
        break ;
      // R count the number of 1's (or 0's), so we need to -1 to change it to 0-based index
      //  as in the bitvector.
      --i ; 
      ti = _T[ti].children[b] ;
    }
    return i ;
  }

  // Return: rank of c in [0..i] (inclusive), 
  //  also test whether T[i]==c, return through isC
  size_t RankAndTest(ALPHABET c, size_t i, bool &isC) const
  { 
    int l = 0 ; // l: the length of the code
    WORD code = _alphabets.Encode(c, l) ;
    int depth = 0 ;
    int ti = 0 ;

    isC = true ;
    for (depth = 0 ; depth < l ; ++depth)
    {
      int b = (code >> (l - depth - 1)) & 1 ;
      if (isC && b != AccessInNode(ti, i))
        isC = false ;

      //i = _T[ti].v.Rank(b, i) ;
      i = RankInNode(ti, b, i) ;

      if (i == 0 || depth == l - 1)
        break ;
      // R count the number of 1's (or 0's), so we need to -1 to change it to 0-based index
      //  as in the bitvector.
      --i ; 
      ti = _T[ti].children[b] ;
    }
    return i ;
  }

  // Always inclusive, equivalent to Rank(T[i], i)
  // While finding the rank, also get the character.
  size_t InverseSelect(size_t i, ALPHABET &c) const
  {
    WORD code = 0 ;
    int depth = 0 ;
    int ti = 0 ;

    for (depth = 0 ; ti != -1 ; ++depth)
    {
      int b = AccessInNode(ti, i) ;
      code = (code << 1) | b ;
      
      //i = _T[ti].v.Rank(b, i) ;
      i = RankInNode(ti, b, i) ;

      // R count the number of 1's (or 0's), so we need to -1 to change it to 0-based index
      //  as in the bitvector.
      --i ; 
      ti = _T[ti].children[b] ;
    }
    c = _alphabets.Decode(code, depth) ;
    return i + 1 ;
  }

  // Prefetch the root for a query on position i
  void Prefetch(size_t i) const
  {
    _T[0].v.Prefetch(i) ;
  }

  // The batch functions go through the tree level by level for all the queries. 
  // They assume the root is already prefetched for the queries. 
  void RankAndTestBatch(const ALPHABET *c, const size_t *p, int m, size_t *rank, bool *isC) const
  {
    WORD code[SEQUENCE_BATCH_SIZE] ;
    int codeLen[SEQUENCE_BATCH_SIZE] ;
    int node[SEQUENCE_BATCH_SIZE] ;
    int active[SEQUENCE_BATCH_SIZE] ;
    int i, depth, activeCnt = m ;
    for (i = 0 ; i < m ; ++i)
    {
      code[i] = _alphabets.Encode(c[i], codeLen[i]) ;
      node[i] = 0 ;
      rank[i] = p[i] ;
      isC[i] = true ;
      active[i] = i ;
    }

    for (depth = 0 ; activeCnt > 0 ; ++depth)
    {
      int nextCnt = 0 ;
      for (i = 0 ; i < activeCnt ; ++i)
      {
        const int k = active[i] ;
        const BvClass &v = _T[node[k]].v ;
        const int b = (code[k] >> (codeLen[k] - depth - 1)) & 1 ;
        isC[k] = isC[k] && (v.Access(rank[k]) == b) ;
        rank[k] = v.Rank(b, rank[k]) ;
        if (rank[k] == 0 || depth == codeLen[k] - 1)
          continue ;
        --rank[k] ;
        node[k] = _T[node[k]].children[b] ;
        _T[node[k]].v.Prefetch(rank[k]) ;
        active[nextCnt] = k ;
        ++nextCnt ;
      }
      activeCnt = nextCnt ;
    }
  }

  void InverseSelectBatch(const size_t *p, int m, size_t *rank, ALPHABET *c) const
  {
    WORD code[SEQUENCE_BATCH_SIZE] ;
    int node[SEQUENCE_BATCH_SIZE] ;
    int active[SEQUENCE_BATCH_SIZE] ;
    int i, depth, activeCnt = m ;
    for (i = 0 ; i < m ; ++i)
    {
      code[i] = 0 ;
      node[i] = 0 ;
      rank[i] = p[i] ;
      active[i] = i ;
    }

    for (depth = 0 ; activeCnt > 0 ; ++depth)
    {
      int nextCnt = 0 ;
      for (i = 0 ; i < activeCnt ; ++i)
      {
        const int k = active[i] ;
        const BvClass &v = _T[node[k]].v ;
        const int b = v.Access(rank[k]) ;
        code[k] = (code[k] << 1) | b ;
        rank[k] = v.Rank(b, rank[k]) ;
        node[k] = _T[node[k]].children[b] ;
        if (node[k] == -1)
        {
          c[k] = _alphabets.Decode(code[k], depth + 1) ;
          continue ;
        }
        --rank[k] ;
        _T[node[k]].v.Prefetch(rank[k]) ;
        active[nextCnt] = k ;
        ++nextCnt ;
      }
      activeCnt = nextCnt ;
    }
  }

  void PairRank(ALPHABET c, size_t i, size_t j, int inclusivei, int inclusivej, size_t &ranki, size_t &rankj) const
  {
    int l = 0 ; // l: the length of the code
    WORD code = _alphabets.Encode(c, l) ;
    int depth = 0 ;
    int ti = 0 ;
    bool izero = false ;

    if (inclusivei == 0)
    {
      if (i > 0)
        --i ;
      else
        izero = true ;
    }

    if (inclusivej == 0)
    {
      if (j > 0)
        --j ;
      else
      {
        ranki = 0 ;
        rankj = 0 ;
        return ;
      }
    }

    for (depth = 0 ; depth < l ; ++depth)
    {
      int b = (code >> (l - depth - 1)) & 1 ;
      
      //i = _T[ti].v.Rank(b, i, inclusivei) ;
      //j = _T[ti].v.Rank(b, j, inclusivej) ;
      //i = RankInNode(ti, b, i, inclusivei) ;
      //j = RankInNode(ti, b, j, inclusivej) ;
      if (!izero)
        _T[ti].v.PairRank(b, i, j, 1, 1, i, j) ;
      else
        j = RankInNode(ti, b, j) ;

      if (depth == l - 1)
        break ;
      // R count the number of 1's (or 0's), so we need to -1 to change it to 0-based index
      //  as in the bitvector.
      if (i > 0)
        --i ; 
      else
        izero = true ;

      if (j > 0)
        --j ; 
      else
        break ;
      ti = _T[ti].children[b] ;
    }
    ranki = i ;
    rankj = j ;
  }

  void PairRankAndTest(ALPHABET c, size_t i, size_t j, size_t &ranki, size_t &rankj, bool &isiC, bool &isjC) const
  {
    int l = 0 ; // l: the length of the code
    WORD code = _alphabets.Encode(c, l) ;
    int depth = 0 ;
    int ti = 0 ;
    bool izero = false ; // This is different from the index i.

    isiC = true ;
    isjC = true ;
    for (depth = 0 ; depth < l ; ++depth)
    {
      int b = (code >> (l - depth - 1)) & 1 ;
      
      if (isiC && !izero && b != AccessInNode(ti, i))
        isiC = false ;
      if (isjC && b != AccessInNode(ti, j))
        isjC = false ;
      
      //i = _T[ti].v.Rank(b, i, inclusivei) ;
      //j = _T[ti].v.Rank(b, j, inclusivej) ;
      //i = RankInNode(ti, b, i, inclusivei) ;
      //j = RankInNode(ti, b, j, inclusivej) ;
      if (!izero)
        _T[ti].v.PairRank(b, i, j, 1, 1, i, j) ;
      else
        j = RankInNode(ti, b, j) ;

      if (depth == l - 1)
        break ;
      // R count the number of 1's (or 0's), so we need to -1 to change it to 0-based index
      //  as in the bitvector.
      if (i > 0)
        --i ; 
      else
        izero = true ;

      if (j > 0)
        --j ; 
      else
        break ;
      ti = _T[ti].children[b] ;
    }
    ranki = i ;
    rankj = j ;
  }

  // return: the index of the ith (1-based) c 
  size_t Select(ALPHABET c, size_t i) const 
  {
    int l = 0 ;
    WORD code = _alphabets.Encode(c, l) ;
    return RecursiveSelect(code, l, i, 0, 0) ;
  }

  void ConsecutiveAccess(size_t s, size_t e, ALPHABET *access) const
  {
    size_t *rankInNode = (size_t *)malloc(_tNodeCnt * sizeof(size_t)) ; // The rank 1 used so far in each node.
    size_t i, k ;
    for (i = 0 ; i < (size_t)_tNodeCnt ; ++i)
      rankInNode[i] = _n + 1 ;

    for (k = s ; k <= e ; ++k)
    {
      int l = 0 ;
      WORD code = 0 ;
      int ti = 0 ;
      i = k ;
      for (l = 0 ; ti != -1 ; ++l)
      {
        int b = AccessInNode(ti, i) ; // Bitvector access
        code = (code << 1) | b ;
       
        size_t rank ;
        if (rankInNode[ti] > _n) // The first time we access this node.
        {
          rankInNode[ti] = RankInNode(ti, 1, i) ;
          if (b == 0)
            rank = i + 1 - rankInNode[ti] ;
          else
            rank = rankInNode[ti] ;
        }
        else
        {
          if (b == 0)
            rank = i + 1 - rankInNode[ti] ;
          else
          {
            ++rankInNode[ti] ;
            rank = rankInNode[ti] ;
          }
        }
        i = rank - 1 ;
        ti = _T[ti].children[b] ;
      }
      access[k - s] = _alphabets.Decode(code, l) ; 
    }
    free(rankInNode) ;
  }

  void Save(FILE *fp)
  {
    Sequence::Save(fp) ;
    SAVE_VAR(fp, _tNodeCnt) ;
    SAVE_VAR(fp, _selectSpeed) ;
    int i ;
    for (i = 0 ; i < _tNodeCnt ; ++i)
      _T[i].Save(fp) ;
  }

  void Load(FILE *fp)
  {
    Free() ;
    Sequence::Load(fp) ;
    LOAD_VAR(fp, _tNodeCnt) ;
    LOAD_VAR(fp, _selectSpeed) ;

    if (_alphabets.GetSize() == 0) //empty tree
      return ;

    _T = new struct _sequence_wavelettree_node<BvClass>[_tNodeCnt] ; 
    int i ;
    for (i = 0 ; i < _tNodeCnt ; ++i)
      _T[i].Load(fp) ;
  }

  void PrintStats()
  {
    Utils::PrintLog("Sequence_WaveletTree: total_length: %lu node_cnt: %lu", _n, _tNodeCnt) ;
  }

} ;
}

#endif
