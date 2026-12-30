#ifndef _MOURISL_COMPACTDS_SEQUENCECOMPACTOR
#define _MOURISL_COMPACTDS_SEQUENCECOMPACTOR

// The class that handles convert the raw sequence to FixedSizeElemArray
// I put this class in compactds because FM and Sequence classes assumes 
//  the input is from compact representation
#include "FixedSizeElemArray.hpp"
#include "Alphabet.hpp"

namespace compactds {
class SequenceCompactor
{
private:
  bool _capitalize ;
  ALPHABET _missingReplace ; 
  ALPHABET _endingAlphabet ; // the alphabet represent the end of a text, this alphaet needs to be in the alphabetList!
  Alphabet _alphabets ;
  bool _setEndingAlphabet ;
  int _code[256] ; // The code for each input character. -1 if it is ignored.

  void InitCode()
  {
    for (int i = 0 ; i < 256 ; ++i)
    {
      char c = i ;
      if (_capitalize && c >= 'a' && c <= 'z')
        c = c - 'a' + 'A' ;
      if (!_alphabets.IsIn(c) && _missingReplace != '\0')
        c = _missingReplace ;
      _code[i] = _alphabets.IsIn(c) ? (int)_alphabets.Encode(c) : -1 ;
    }
  }
public: 
  SequenceCompactor() 
  {
    _capitalize = false ;
    _missingReplace = '\0' ;  
    _endingAlphabet = '\0' ;
    _setEndingAlphabet = false ;
  };

  ~SequenceCompactor() {} ;

  void SetEndingAlphabet(ALPHABET c)
  {
    _setEndingAlphabet = true ;
    _endingAlphabet = c ;
  }
  
  void Init(const char *alphabetList)
  {
    _alphabets.InitFromList(alphabetList, strlen(alphabetList)) ;
    InitCode() ;
  }

  void Init(const char *alphabetList, FixedSizeElemArray &compactSeq, size_t reserveLength)
  {
    int alphabetCodeLen = _alphabets.InitFromList(alphabetList, strlen(alphabetList)) ;
    InitCode() ;
    compactSeq.Malloc(alphabetCodeLen, reserveLength) ; 
    compactSeq.SetSize(0) ;
  }

  void SetCapitalize(bool c)
  {
    _capitalize = c ;
    InitCode() ;
  }

  void SetMissingReplace(ALPHABET c)
  {
    _missingReplace = c ;
    InitCode() ;
  }

  // @return: number of chars added to seq
  size_t Compact(const char *rawseq, FixedSizeElemArray &seq) 
  {
    size_t i ;
    size_t origLen = seq.GetSize() ;
    size_t size = origLen ;
    const int l = seq.GetElemLength() ;
    const int elemPerWord = WORDBITS / l ;
    WORD w = 0 ; // The elements that are not written yet
    int wElem = 0 ;
    seq.Reserve(origLen + strlen(rawseq) + 1) ; // plus one for the ending alphabet
    for (i = 0 ; rawseq[i] ; ++i)
    {
      int code = _code[(unsigned char)rawseq[i]] ;
      if (code < 0)
        continue ;
      w |= (WORD)code << (wElem * l) ;
      ++wElem ;
      if (wElem == elemPerWord)
      {
        seq.PackWrite(size, w, wElem) ;
        size += wElem ;
        w = 0 ;
        wElem = 0 ;
      }
    }
    if (wElem > 0)
      seq.PackWrite(size, w, wElem) ;
    seq.SetSize(size + wElem) ;
    if (_setEndingAlphabet)
      seq.PushBack( _alphabets.Encode(_endingAlphabet) ) ;
    return seq.GetSize() - origLen ;
  }
} ;
} 
#endif
