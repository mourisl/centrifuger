#ifndef _MOURISL_CLASSIFIER_HEADER
#define _MOURISL_CLASSIFIER_HEADER

#include <string.h>

#include <algorithm>
#include <string>
#include <vector>

#include "Taxonomy.hpp"
#include "compactds/FMIndex.hpp"
#include "compactds/Sequence_RunBlock.hpp"
#include "compactds/Sequence_RunBlockOneTree.hpp"
#include "compactds/SimpleVector.hpp"

using namespace compactds ;

//#define LI_DEBUG

struct _classifierParam 
{
  int maxResult ; // the number of entries in the results    
  int minHitLen ;
  int maxResultPerHitFactor ; // Get the SA/tax id for at most maxResultPerHitsFactor * maxResult entries for each hit 
  bool outputExpandedResult ; // for each entry in the result, whether to output the children tax information. Might be useful for quantification

  // Force merge parameter: there are cases like best and secondary result are extremely close, and their difference could be caused by the underlying variant distributions that force the quadratic function in favor of one sequence. This affects longer matches more, so we only consider when the match length is long. 
  size_t considerSecondaryHitLen ; 
  double considerSecondaryScoreFactor ; // Consider the secondary hit if the score is x*primary score. Default is 0.995

  _classifierParam()
  {
    maxResult = 1 ;
    minHitLen = 0 ;
    maxResultPerHitFactor = 40 ;
    outputExpandedResult = false ;

    considerSecondaryHitLen = 2000 ;
    considerSecondaryScoreFactor = 0.995 ;
  }
} ;

// classification result for one read
struct _classifierResult
{
  size_t score ;
  size_t secondaryScore ;
  int hitLength ;
  int queryLength ;
  std::vector<std::string> seqStrNames ; // sequence names 
  std::vector<uint64_t> taxIds ; // taxonomy ids (original, not compacted)
  std::vector< std::string > expandedTaxIdStrings ; // the children taxonomy ids (orginal, not compacted) that result in the final taxIds. It's empty if the taxIds is sequence-level hit

  void Clear()
  {
    score = secondaryScore = 0 ;
    hitLength = queryLength = 0 ;
    seqStrNames.clear() ;
    taxIds.clear() ;
    expandedTaxIdStrings.clear() ;
  }
} ;

// The hit result for each sequence ID
struct _seqHitRecord
{
  size_t seqId ;
  size_t score ;
  int hitLength ;
} ;

// Each individual hit on BWT string
struct _BWTHit
{
  size_t sp, ep ; //[sp, ep] range on BWT 
  int l ; // hit length
  int strand ; // -1: minus strand, 0: unkonwn, 1: plus strand
  int offset ; // 0-based offset to the end of the read (because the search is in backward fashion)
  
  _BWTHit(size_t isp, size_t iep, int il, int ioffset, int istrand)
  {
    sp = isp ;
    ep = iep ;
    l = il ;
    offset = ioffset ;
    strand = istrand ;
  }
} ;

// Resolve the positions of the hits after collecting this many
#define POSITION_BATCH_SIZE 65536

template <class FMseqclass>
class Classifier
{
private:
  FMIndex<FMseqclass> _fm ;
  Taxonomy _taxonomy ;
  std::map<size_t, size_t> _seqLength ;
  _classifierParam _param ;
  int _scoreHitLenAdjust ;
  char _compChar[256] ;
  bool _protein ;
  
  void ReverseComplement(char *r, int len)
  {
    int i, j ;
    for (i = 0, j = len - 1 ; i < j ; ++i, --j)
    {
      char tmp ;
      tmp = r[i] ;
      r[i] = r[j] ;
      r[j] = tmp ;
    }
    for (i = 0 ; i < len ; ++i)
      r[i] = _compChar[(int)r[i]] ; 
  }

  void InferMinHitLen()
  {
    int mhl = 23 ; // Though centrifuge uses 22, but internally it filter length <= 22, so in our implementation, it should corresponds to 23.
    if (_protein)
      mhl = 11 ; // Default in kaiju

    int alphabetSize = _fm.GetAlphabetSize() ; 
    uint64_t kmerspace = Utils::PowerInt(alphabetSize, mhl) / 2 ;
    uint64_t n = _fm.GetSize() ;
    for ( ; mhl <= 32 ; ++mhl)
    {
      if (kmerspace >= 100 * n)
        break ;
      kmerspace *= alphabetSize ;
    }
    _param.minHitLen = mhl ;
  }

  char DnaToAa( char a, char b, char c )
  {
    if ( a == 'N' || b == 'N' || c == 'N' )
      return '?' ;

    if ( a == 'A' )
    {
      if ( b == 'A' )
      {
        if ( c == 'A' || c == 'G' )
          return 'K' ;
        else
          return 'N' ;
      }
      else if ( b == 'C' )
      {
        return 'T' ;
      }
      else if ( b == 'G' )
      {
        if ( c == 'A' || c == 'G' )
          return 'R' ;
        else
          return 'S' ;
      }
      else
      {
        if ( c == 'G' )
          return 'M' ;
        else 
          return 'I' ;
      }
    }
    else if ( a == 'C' )
    {
      if ( b == 'A' )
      {
        if ( c == 'A' || c == 'G' )
          return 'Q' ;
        else
          return 'H' ;

      }
      else if ( b == 'C' )
      {
        return 'P' ;
      }
      else if ( b == 'G' )
      {
        return 'R' ;
      }
      else
      {
        return 'L' ;
      }
    }
    else if ( a == 'G' )
    {
      if ( b == 'A' )
      {
        if ( c == 'A' || c == 'G' )
          return 'E' ;
        else
          return 'D' ;
      }
      else if ( b == 'C' )
      {
        return 'A' ;
      }
      else if ( b == 'G' )
      {
        return 'G' ;
      }
      else
      {
        return 'V' ;
      }
    }
    else
    {
      if ( b == 'A' )
      {
        if ( c == 'A' || c == 'G' )
          return '_' ;
        else
          return 'Y' ;
      }
      else if ( b == 'C' )
      {
        return 'S' ;
      }
      else if ( b == 'G' )
      {
        if ( c == 'A' )
          return '_' ;
        else if ( c == 'G' )
          return 'W' ;
        else
          return 'C' ;

      }
      else
      {
        if ( c == 'A' || c == 'G' )
          return 'L' ;
        else
          return 'F' ;
      }
    }
  }

  //l: hit length
  size_t CalculateHitScore(int l)
  {
    if (l < _param.minHitLen)
      return 0 ;
    //const int quadMaxL = 1000000000 ;
    //if (l <= quadMaxL)
    return (size_t)(l - _scoreHitLenAdjust) * (size_t)(l - _scoreHitLenAdjust) ;
    //else
    //  return (size_t)(quadMaxL - _scoreHitLenAdjust) * (size_t)(quadMaxL - _scoreHitLenAdjust) + l - quadMaxL ;
  }

  // one hit
  size_t CalculateHitScore(const struct _BWTHit &hit)
  {
    return CalculateHitScore(hit.l) ;
  }

  // hit list
  size_t CalculateHitsScore(const SimpleVector<struct _BWTHit> &hits)
  {
    int i ;
    int hitCnt = hits.Size() ;
    size_t score = 0 ;
    for (i = 0 ; i < hitCnt ; ++i)
    {
      score += CalculateHitScore(hits[i]) ; 
    }
    return score ;
  }

  // The strings to search for a read, and their hits
  struct _readSearch
  {
    int strandStringCnt ; // 1 for DNA. The three reading frames for protein
    std::string s[2][3] ; // 0: minus strand, 1: plus strand
    SimpleVector<struct _BWTHit> hits[2][3] ;
  } ;

  void InitReadSearch(char *r, struct _readSearch &search)
  {
    int k, i, frame ;
    const int len = strlen(r) ;
    std::string strands[2] ;
    strands[1].assign(r, len) ;
    strands[0] = strands[1] ;
    if (len > 0)
      ReverseComplement(&strands[0][0], len) ;
    search.strandStringCnt = _protein ? 3 : 1 ;
    for (k = 0 ; k < 2 ; ++k)
    {
      for (frame = 0 ; frame < 3 ; ++frame)
        search.hits[k][frame].Clear() ;
      if (!_protein)
      {
        search.s[k][0].swap(strands[k]) ;
        continue ;
      }
      const std::string &nt = strands[k] ;
      for (frame = 0 ; frame < 3 ; ++frame)
      {
        // The backward search will handle the unknown characters.
        std::string &aa = search.s[k][frame] ;
        aa.clear() ;
        for (i = frame ; i + 2 < len ; i += 3)
          aa.push_back( DnaToAa(nt[i], nt[i + 1], nt[i + 2]) ) ;
      }
    }
  }

  // Find the hits for all the strings together
  void SearchHits(std::vector<struct _readSearch> &searches, size_t searchCnt)
  {
    size_t i ;
    std::vector<struct _backwardSearchTask> tasks ;
    std::vector< std::pair<const std::string *, SimpleVector<struct _BWTHit> *> > taskStrings ; 
    for (i = 0 ; i < searchCnt ; ++i)
      for (int k = 0 ; k < 2 ; ++k)
        for (int j = 0 ; j < searches[i].strandStringCnt ; ++j)
        {
          const std::string &s = searches[i].s[k][j] ;
          if ((int)s.size() < _param.minHitLen)
            continue ;
          struct _backwardSearchTask t ;
          memset(&t, 0, sizeof(t)) ;
          t.s = s.c_str() ;
          t.m = s.size() ;
          tasks.push_back(t) ;
          taskStrings.push_back( std::make_pair(&s, &searches[i].hits[k][j]) ) ;
        }

    _fm.BackwardSearchBatch(tasks.data(), tasks.size(), [&](size_t k) -> bool
    {
      struct _backwardSearchTask &t = tasks[k] ;
      if ((int)t.l >= _param.minHitLen && t.sp <= t.ep)
      {
        struct _BWTHit nh(t.sp, t.ep, t.l, taskStrings[k].first->size() - t.m, 0) ;
        taskStrings[k].second->PushBack(nh) ;
      }
      // +1 is to skip the base
      if (t.m < t.l + 1 + _param.minHitLen)
        return false ;
      t.m -= (t.l + 1) ;
      return true ;
    }) ;
  }

  // The hit search method has strand bias, so we shall use the other strand
  //   information to mitigate the bias. This is important if some strain's 
  //   sequence is reverse-complemented.
  //  
  // E.g.: 100bp read: 90bp-N-9bp from two strains, one forward, one rc 
  //   Forward search probably would be ~20bp random hits + ~80 real hit
  //   Reverse-complement search: will be 90bp real hit
  //   As a result, we will lose the forward candidate
  void AdjustHitBoundaryFromStrandHits(char *r, char *rc, int len, 
      SimpleVector<struct _BWTHit> *strandHits)
  {
    int i, j, k ;
    if (!strandHits[0].Size() || !strandHits[1].Size())
      return ;
    int hitSize[2] = {strandHits[0].Size(), strandHits[1].Size()} ;
  
    size_t sp, ep ;
    int l ;
    j = hitSize[0] - 1 ;
    bool needFix[2] = {false, false} ;
    for (i = 0 ; i < hitSize[1] ; ++i)
    {
      int left, right ; // range on the read, original read
      right = len - strandHits[1][i].offset - 1 ; 
      left = right - strandHits[1][i].l + 1 ;
      for ( ; j >= 0 ; --j)
      {
        int rcLeft, rcRight ;
        rcLeft = strandHits[0][j].offset ;
        rcRight = rcLeft + strandHits[0][j].l - 1 ;
        
        if (rcLeft >= right) // no overlap yet 
          continue ;
        if (left >= rcRight) // already passed
          break ;
        if (left == rcLeft && right == rcRight) // both hits are good
          break ;
        if (left < rcLeft && rcRight < right) // forward hit contains reverse hit
          break ;
        if (rcLeft < left && right < rcRight) // reverse hit contains forward hit
          break ;
        if (rcRight > right)
        {
          l = _fm.BackwardSearch(r, rcRight + 1, sp, ep) ;
          if (rcRight - l + 1 == left && sp <= ep)
          {
            struct _BWTHit nh(sp, ep, l, len - rcRight - 1, 1) ;
            strandHits[1][i] = nh ;
            needFix[1] = true ;
          }
        }

        if (left < rcLeft)
        {
          l = _fm.BackwardSearch(rc, len - left, sp, ep) ;
          if (left + l - 1 == rcRight && sp <= ep)
          {
            struct _BWTHit nh(sp, ep, l, left, -1) ;
            strandHits[0][j] = nh ;
            needFix[0] = true ;
          }
        }
      }
    }

    // Trim the hit if there is overlapped caused by boundary adjustment
    for (k = 0 ; k <= 1 ; ++k)
    {
      //for (i = 0 ; i < hitSize[k] ; ++i)
      //  printf("%d %d: %d %d\n", k, i, strandHits[k][i].offset,
      //      strandHits[k][i].offset + strandHits[k][i].l - 1) ;
      if (!needFix[k])
        continue ;
      for (i = 0 ; i < hitSize[k] - 1 ; ++i)
      {
        int starti = strandHits[k][i].offset ; // with respect to the read end (due to backward search) on that strand. Boundary adjustment is moving ahead of the "offset", so it's always the starti moves towards the read end.
        int endi =  starti + strandHits[k][i].l - 1 ;
        for (j = i + 1 ; j < hitSize[k] ; ++j)
        {
          int startj = strandHits[k][j].offset ;
          if (startj > endi)
            break ;
          int endj = startj + strandHits[k][j].l - 1 ;

          // The two hits overlaps
          if (strandHits[k][j].l >= strandHits[k][i].l)
          {
            // Shrink i
            strandHits[k][i].l = (startj - starti) ;
            break ;
          }
          else 
          {
            // Shrink j
            if (endj <= endi) // if j is contained in i
              strandHits[k][j].l = 0 ;
            else
            {
              strandHits[k][j].offset = endi + 1 ;
              strandHits[k][j].l = (endj - (endi + 1) + 1) ;
              break ;
            }
          }
        } // for j
      } // for i
    } // for k
  }

  // Get the hits of a read for each strand from the search results
  void GetStrandHits(char *r, struct _readSearch &search, SimpleVector<struct _BWTHit> *strandHits)
  {
    int k, frame ;
    if (!_protein)
    {
      for (k = 0 ; k < 2 ; ++k)
        strandHits[k].PushBack(search.hits[k][0]) ;
      AdjustHitBoundaryFromStrandHits(r, &search.s[0][0][0], search.s[0][0].size(), strandHits) ;
      return ;
    }

    for (k = 0 ; k < 2 ; ++k)
    {
      // Use the frame with the highest score
      size_t maxScore = 0 ;
      int maxTag = 0 ;
      for (frame = 0 ; frame < 3 ; ++frame)
      {
        size_t score = CalculateHitsScore(search.hits[k][frame]) ;
        if (score > maxScore)
        {
          maxScore = score ;
          maxTag = frame ;
        }
      }
      strandHits[k].PushBack(search.hits[k][maxTag]) ;
    }
  }

  // Combine the hits of the read pair and select the strand
  // search1, search2: the search results of r1 and r2
  //@return: the size of the hits after selecting the strand 
  size_t SelectHits(char *r1, char *r2, struct _readSearch &search1, struct _readSearch *search2, SimpleVector<struct _BWTHit> &hits)
  {
    int i, k ;
    SimpleVector<struct _BWTHit> strandHits[2] ; // 0: minus strand, 1: postive strand
    GetStrandHits(r1, search1, strandHits) ;
    if (r2)
    {
      SimpleVector<struct _BWTHit> r2StrandHits[2] ; // 0: minus strand, 1: postive strand
      GetStrandHits(r2, *search2, r2StrandHits) ;
      for (i = 0 ; i <= 1 ; ++i)
        strandHits[i].PushBack(r2StrandHits[1 - i]) ;
    }
    
    size_t strandScore[2] ;
    for (k = 0 ; k < 2 ; ++k)
    {
      int size = strandHits[k].Size() ;
      for (i = 0 ; i < size ; ++i)
        strandHits[k][i].strand = 2 * k - 1 ; // the strand is with respect to the template, not read
      strandScore[k] = CalculateHitsScore(strandHits[k]) ;
    }
#ifdef LI_DEBUG
    printf("%s %lu %lu\n", __func__, strandScore[0], strandScore[1]) ;    
#endif

    if (strandScore[1] > strandScore[0] + strandScore[0] / 100)
      hits = strandHits[1] ;
    else if (strandScore[0] > strandScore[1] + strandScore[1] / 100)
      hits = strandHits[0] ;
    else
    {
      hits = strandHits[1] ;
      hits.PushBack(strandHits[0]) ;
    }
    return hits.Size() ;
  }

  // Add the BWT positions that represent the hit to positions
  void GetHitPositions(const struct _BWTHit &hit, std::vector<size_t> &positions)
  {
    size_t j ;
    if (hit.l < _param.minHitLen)
      return ;
    const size_t maxEntries = _param.maxResult * _param.maxResultPerHitFactor ;
    if (hit.ep - hit.sp + 1 <= maxEntries 
        || _param.maxResultPerHitFactor <= 0
        || _param.maxResult <= 0)
    {
      for (j = hit.sp ; j <= hit.ep ; ++j)
        positions.push_back(j) ;
    }
    else
    {
      // Since the first entry and last entry are likely to be more different
      //   taxonomy-wisely, we shall search "bidirectionally" to make sure 
      //   both end is covered
      size_t rangeSize = hit.ep - hit.sp + 1 ;
      size_t step = DIV_CEIL(rangeSize, maxEntries) ;
      size_t resolvedCnt = 0 ;
      for (j = hit.sp ; j <= hit.ep ; j += step)
      {
        positions.push_back(j) ;
        ++resolvedCnt ;
      }

      for (j = hit.ep ; j >= hit.sp && j <= hit.ep ; j -= step)
      {
        positions.push_back(j) ;
        ++resolvedCnt ;
        if (resolvedCnt >= maxEntries)
          break ;
      }
    }
  }

  // hitSeqIds: the sequence IDs for the positions from GetHitPositions
  // hitSeqIdStart: the sequence IDs for the i-th hit is in [hitSeqIdStart[i], hitSeqIdStart[i + 1]). They will be sorted. 
  size_t GetClassificationFromHits(const SimpleVector<struct _BWTHit> &hits, std::vector<size_t> &hitSeqIds, const size_t *hitSeqIdStart, struct _classifierResult &result)
  {
    int i, k ;
    int hitCnt = hits.Size() ;
    std::map<size_t, struct _seqHitRecord > seqIdStrandHitRecord[2] ;
    
    struct _seqHitRecord prevUniqHitRecord ; // record information from previous unique hit 
    prevUniqHitRecord.seqId = 0 ;
    prevUniqHitRecord.hitLength = 0 ;
    prevUniqHitRecord.score = 0 ;

    bool mixStrand = false ;
    for (i = 1 ; i < hitCnt ; ++i)
    {
      if (hits[i].strand != hits[i - 1].strand)
      {
        mixStrand = true ;
        break ;
      }
    }

    // The hit seqId need to consider the strand separately.
    //   Because sometimes a read can hit both the plus and minus strand and will artifically double the hit length.
    for (i = 0 ; i < hitCnt ; ++i)
    {
      if (hits[i].l < _param.minHitLen)
        continue ;
      
      size_t score = CalculateHitScore(hits[i]) ;
      k = (hits[i].strand + 1) / 2 ;
#ifdef LI_DEBUG
      printf("hit: %d %d sp-ep: %lu %lu %lu offset_l: %d %d\n", i, k, hits[i].sp, hits[i].ep, hits[i].ep - hits[i].sp + 1, hits[i].offset, hits[i].l) ;
#endif
      std::vector<size_t>::iterator idBegin = hitSeqIds.begin() + hitSeqIdStart[i] ;
      std::vector<size_t>::iterator idEnd = hitSeqIds.begin() + hitSeqIdStart[i + 1] ;
      std::sort(idBegin, idEnd) ;
      idEnd = std::unique(idBegin, idEnd) ;

      // Update the scores for each seqid
      for (std::vector<size_t>::iterator iter = idBegin ; iter != idEnd ; ++iter)
      {
        size_t seqId = *iter ;
        if (!mixStrand && i > 0 && hits[i].ep == hits[i].sp && 
            hits[i - 1].ep == hits[i - 1].sp && 
            hits[i - 1].strand == hits[i].strand &&
            hits[i - 1].offset + hits[i - 1].l + 1 == hits[i].offset && // the other strand adjustication may cause overlaps of the hit regions. Make sure the two hits only separate by 1 base.
            seqId == prevUniqHitRecord.seqId) // Merge adjacent unique hits
        {
          seqIdStrandHitRecord[k][seqId].score -= prevUniqHitRecord.score ;

          prevUniqHitRecord.hitLength += hits[i].l ;
          prevUniqHitRecord.score = CalculateHitScore(prevUniqHitRecord.hitLength) ;
          seqIdStrandHitRecord[k][seqId].score += prevUniqHitRecord.score ;
          seqIdStrandHitRecord[k][seqId].hitLength += hits[i].l ;
        }
        else // Regularly update the score
        {
          if (seqIdStrandHitRecord[k].find(seqId) == seqIdStrandHitRecord[k].end())
          {
            seqIdStrandHitRecord[k][seqId].seqId = seqId ;
            seqIdStrandHitRecord[k][seqId].score = score ;
            seqIdStrandHitRecord[k][seqId].hitLength = hits[i].l ;
          }
          else
          {
            seqIdStrandHitRecord[k][seqId].score += score ;
            seqIdStrandHitRecord[k][seqId].hitLength += hits[i].l ;
          }
        
          if (hits[i].ep == hits[i].sp)
          {
            prevUniqHitRecord.seqId = seqId ;
            prevUniqHitRecord.score = score ;
            prevUniqHitRecord.hitLength = hits[i].l ;
          }
        }
      }
    }

    // Select the best score
    size_t bestScore = 0 ;
    size_t secondBestScore = 0 ;
    size_t bestScoreHitLength = 0 ;
    size_t secondBestScoreHitLength = 0 ;
    for (k = 0 ; k <= 1 ; ++k)
    {
      for (std::map<size_t, struct _seqHitRecord>::iterator iter = seqIdStrandHitRecord[k].begin() ; 
          iter != seqIdStrandHitRecord[k].end() ; ++iter)
      {
#ifdef LI_DEBUG
        printf("score: %lu %s(%lu) %lu %d\n", _taxonomy.GetOrigTaxId( _taxonomy.SeqIdToTaxId(iter->first)), _taxonomy.SeqIdToName(iter->first).c_str(), iter->first, iter->second.score, iter->second.hitLength) ;
#endif
        if (iter->second.score > bestScore)
        {
          secondBestScore = bestScore ;
          secondBestScoreHitLength = bestScoreHitLength ;
          bestScore = iter->second.score ;
          bestScoreHitLength = iter->second.hitLength ;
        }
        else if (iter->second.score > secondBestScore)
        {
          secondBestScore = iter->second.score ;
          secondBestScoreHitLength = iter->second.hitLength ;
        }
      }
    }

    // Collect match corresponding to the best score.
    result.score = bestScore ;
    result.secondaryScore = secondBestScore ;
    result.hitLength = bestScoreHitLength ;

    SimpleVector<size_t> bestSeqIds ;
    std::map<size_t, int> bestSeqIdUsed ;
    for (k = 0 ; k <= 1 ; ++k)
    {
      for (std::map<size_t, struct _seqHitRecord>::iterator iter = seqIdStrandHitRecord[k].begin() ; 
          iter != seqIdStrandHitRecord[k].end() ; ++iter)
      {
        if (iter->second.score == bestScore && 
            bestSeqIdUsed.find(iter->first) == bestSeqIdUsed.end())
        {
          bestSeqIds.PushBack(iter->first) ;
          bestSeqIdUsed[iter->first] = 1 ;
        }
      }
    }

    if (bestSeqIds.Size() > 1)
      result.secondaryScore = bestScore ;
   
    // In case the secondary score is super close
    if (secondBestScoreHitLength >= _param.considerSecondaryHitLen 
        && secondBestScore < bestScore 
        && secondBestScore >= (size_t)(_param.considerSecondaryScoreFactor * bestScore))
    {
      for (k = 0 ; k <= 1 ; ++k)
      {
        for (std::map<size_t, struct _seqHitRecord>::iterator iter = seqIdStrandHitRecord[k].begin() ; 
            iter != seqIdStrandHitRecord[k].end() ; ++iter)
        {
          if (iter->second.score == secondBestScore && 
              bestSeqIdUsed.find(iter->first) == bestSeqIdUsed.end())
          {
            bestSeqIds.PushBack(iter->first) ;
            bestSeqIdUsed[iter->first] = 1 ;
          }
        }
      }
      result.secondaryScore = secondBestScore ;
    }


    if (bestSeqIds.Size() <= _param.maxResult
        || _param.maxResult <= 0)
    {
      int size = bestSeqIds.Size() ;
      for (i = 0 ; i < size ; ++i)
      {
        result.seqStrNames.push_back( _taxonomy.SeqIdToName(bestSeqIds[i]) ) ;
        result.taxIds.push_back( _taxonomy.GetOrigTaxId(_taxonomy.SeqIdToTaxId( bestSeqIds[i] )) ) ;
        if (_param.outputExpandedResult)
        {
          result.expandedTaxIdStrings.push_back( std::string("") ) ;
        }
      }
    }
    else
    {
      int size = bestSeqIds.Size() ;
      SimpleVector<size_t> bestSeqTaxIds ;
      bestSeqTaxIds.Reserve(size) ;
      for (i = 0 ; i < size ; ++i)
        bestSeqTaxIds.PushBack( _taxonomy.SeqIdToTaxId(bestSeqIds[i]) ) ;

      SimpleVector<size_t> taxIds ;
      std::vector< std::vector<size_t> > expandedTaxIds ;
      _taxonomy.ReduceTaxIds(bestSeqTaxIds, taxIds, _param.maxResult, 
          _param.outputExpandedResult ? &expandedTaxIds : NULL) ;

      // Centrifuge will promote to canonical tax levels here. 
      //   Maybe we will do the same in some future version.
      //_taxonomy.PromoteToCanonicalTaxRank(taxIds, /*dedup=*/true) ;

      size = taxIds.Size() ;
      for (i = 0 ; i < size ; ++i)
      {
        std::string rankName(_taxonomy.GetTaxRankString( _taxonomy.GetTaxIdRank(taxIds[i])) ) ;
        result.seqStrNames.push_back( rankName ) ;
        result.taxIds.push_back( _taxonomy.GetOrigTaxId(taxIds[i]) ) ;
        if (_param.outputExpandedResult)
        {
          if ((int)expandedTaxIds.size() == size)
          {
            // Taxonomy.hpp should include the sstream
            std::ostringstream streams ; 
            int j ;
            int expandedTaxIdsSize = expandedTaxIds[i].size() ;
            for (j = 0 ; j < expandedTaxIdsSize ; ++j)
            {
              if (j != 0)
                streams << "," ;
              streams << _taxonomy.GetOrigTaxId(expandedTaxIds[i][j]) ;
            }
            result.expandedTaxIdStrings.push_back(streams.str()) ;
          }
          else
            result.expandedTaxIdStrings.push_back(std::string("")) ;
        }
      }
    }
    return result.taxIds.size() ;
  }
  
public:
  Classifier() 
  {
    _scoreHitLenAdjust = 15 ;
    int i ;
    for (i = 0 ; i < 256 ; ++i)
      _compChar[i] = 'N' ;
    _compChar['A'] = 'T' ;
    _compChar['C'] = 'G' ;
    _compChar['G'] = 'C' ;
    _compChar['T'] = 'A' ;
  }

  ~Classifier() {Free() ;}

  void Free()
  {
    _fm.Free() ;
    _taxonomy.Free() ;
    _seqLength.clear() ;
  }

  bool IsProteinDatabase(char *idxPrefix)
  {
    bool ret = false ;

    // .4.cfr file for some plain text index descrition. We can get the sequence type there
    char key[128] ;
    char val[128] ;
    char *nameBuffer = (char *)malloc(sizeof(char) * (strlen(idxPrefix) + 17))  ;  
    sprintf(nameBuffer, "%s.4.cfr", idxPrefix) ;
    FILE *fp = fopen(nameBuffer, "r") ;
    if (fp == NULL) // no .4 file exist
    {
      free(nameBuffer) ;
      return ret ;
    }

    while (fscanf(fp, "%s %s", key, val) != EOF)
    {
      if (!strcmp(key, "sequence_type"))
      {
        if (!strcmp(val, "amino_acid"))
          ret = true ;
      }
    }
    fclose(fp) ;
    
    free(nameBuffer) ;
    return ret ;
  }

  bool IsProteinDatabase()
  {
    return _protein ;
  }

  void Init(char *idxPrefix, struct _classifierParam param)
  {
    FILE *fp ;
    char *nameBuffer = (char *)malloc(sizeof(char) * (strlen(idxPrefix) + 17))  ;  
 
    // .1.cfr file for FM index
    sprintf(nameBuffer, "%s.1.cfr", idxPrefix) ;
    fp = fopen(nameBuffer, "r") ;
    _fm.Load(fp) ;
    fclose(fp) ;

    // .2.cfr file is for taxonomy structure
    sprintf(nameBuffer, "%s.2.cfr", idxPrefix) ;
    fp = fopen(nameBuffer, "r") ;
    _taxonomy.SetNeedSeqNameToId(false) ;
    _taxonomy.Load(fp) ;
    fclose(fp) ;

    // .3.cfr file is for sequence length. It's not used for now
    /*sprintf(nameBuffer, "%s.3.cfr", idxPrefix) ;
    fp = fopen(nameBuffer, "r") ;
    size_t tmp[2] ;
    while (fread(tmp, sizeof(tmp[0]), 2, fp))
    {
      _seqLength[tmp[0]] = tmp[1] ;
    }
    fclose(fp) ;*/

    _protein = IsProteinDatabase(idxPrefix) ;
    if (_protein)
    {
      _scoreHitLenAdjust /= 3 ;
      Utils::PrintLog("This is a protein database and will use translated search.") ;
    }
    
    Utils::PrintLog("Finishes loading index.") ;
    
    _param = param ;
    if (_param.minHitLen <= 0)
    {
      InferMinHitLen() ;
      Utils::PrintLog("Inferred --min-hitlen: %d", _param.minHitLen) ;
    }

    free(nameBuffer) ;
  }

  // Main function to return the classification results 
  void Query(char *r1, char *r2, struct _classifierResult &result)
  {
    struct _classifierResult *pResult = &result ;
    QueryBatch(&r1, &r2, &pResult, 1) ;
  }

  // Classify cnt reads or read pairs together. It is faster for the index that is larger than the cache.
  // r2[i]: NULL if there is no mate
  void QueryBatch(char **r1, char **r2, struct _classifierResult **results, int cnt)
  {
    int i, j ;
    std::vector<struct _readSearch> searches(2 * cnt) ;
    std::vector<int> searchIdx(cnt) ;
    int searchCnt = 0 ;
    for (i = 0 ; i < cnt ; ++i)
    {
      searchIdx[i] = searchCnt ;
      InitReadSearch(r1[i], searches[searchCnt]) ;
      ++searchCnt ;
      if (r2[i])
      {
        InitReadSearch(r2[i], searches[searchCnt]) ;
        ++searchCnt ;
      }
    }
    SearchHits(searches, searchCnt) ;

    std::vector< SimpleVector<struct _BWTHit> > hits(cnt) ;
    std::vector<size_t> positions ;
    std::vector<size_t> positionStart(1, 0) ; // for each hit
    std::vector<size_t> firstHit(cnt) ; // the index of the first hit in positionStart for each read
    int resolved = 0 ; // the reads before this one have their results
    for (i = 0 ; i < cnt ; ++i)
    {
      SelectHits(r1[i], r2[i], searches[searchIdx[i]], r2[i] ? &searches[searchIdx[i] + 1] : NULL, hits[i]) ;
      firstHit[i] = positionStart.size() - 1 ;
      const int hitCnt = hits[i].Size() ;
      for (j = 0 ; j < hitCnt ; ++j)
      {
        GetHitPositions(hits[i][j], positions) ;
        positionStart.push_back(positions.size()) ;
      }

      // Usually all the reads are resolved together. The limit is for hits with a huge number of positions (e.g. -k 0) 
      if (i < cnt - 1 && positions.size() < POSITION_BATCH_SIZE)
        continue ;
      std::vector<size_t> seqIds(positions.size()) ;
      _fm.BackwardToSampledSABatch(positions.data(), positions.size(), seqIds.data()) ;
      for ( ; resolved <= i ; ++resolved)
      {
        struct _classifierResult &result = *results[resolved] ;
        result.Clear() ;
        GetClassificationFromHits(hits[resolved], seqIds, positionStart.data() + firstHit[resolved], result) ;
        result.queryLength = strlen(r1[resolved]) + (r2[resolved] ? strlen(r2[resolved]) : 0) ;
      }
      positions.clear() ;
      positionStart.assign(1, 0) ;
    }
  }

  const Taxonomy &GetTaxonomy()
  {
    return _taxonomy ;
  }
} ;
#endif 
