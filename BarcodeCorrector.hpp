#ifndef _MOURISL_BARCODECORRECTOR_HEADER
#define _MOURISL_BARCODECORRECTOR_HEADER

#include <stdio.h>
#include "ReadFiles.hpp"
#include "compactds/SimpleVector.hpp"
#include "defs.h"
#include "ReadFormatter.hpp"

struct _trie
{
	struct _trie *next[4] ;

	bool end ;
	int count ;
} ;

class Trie
{
private:
	struct _trie head ;	
	char nucToNum[26] ; 
  int elemCnt ;

	void ReleaseMemory(struct _trie *node)
	{
		for (int i = 0 ; i < 4 ; ++i)
		{
			if (node->next[i] != NULL)
			{
				ReleaseMemory(node->next[i]) ;
				delete node->next[i] ;
				node->next[i] = NULL ;
			}
		}
	}

	// @return: -1 if c is not one of A,C,G,T
	int GetNucCode(char c)
	{
		return (c >= 'A' && c <= 'Z') ? nucToNum[c - 'A'] : -1 ;
	}

	void InitNode(struct _trie &node)
	{
		for (int i = 0 ; i < 4 ; ++i)
			node.next[i] = NULL ;
		node.end = false ;
		node.count = 0 ;
	}
public:
	Trie()
	{
		InitNode(head) ;

    elemCnt = 0 ;
		memset(nucToNum, -1, sizeof(nucToNum)) ;
		nucToNum['A' - 'A'] = 0 ;
		nucToNum['C' - 'A'] = 1 ;
		nucToNum['G' - 'A'] = 2 ;
		nucToNum['T' - 'A'] = 3 ;
	}

	~Trie()
	{
		ReleaseMemory(&head) ;
	}
  
  int GetElemCount()
  {
    return elemCnt ;
  }

	void Insert(const char *s, int weight)
	{
		int i ;
    bool newElem = false ;
		struct _trie *p = &head ;
		for (i = 0 ; s[i] ; ++i)
			if (GetNucCode(s[i]) == -1)
				return ;
	
		for (i = 0 ; s[i] ; ++i)
		{
			int tag = GetNucCode(s[i]) ;
			if (p->next[tag] == NULL) 
			{
				p->next[tag] = new struct _trie ;
				InitNode(*(p->next[tag])) ;
        newElem = true ;
			}
			p = p->next[tag] ;
		}
		p->end = true ;
		p->count += weight ;
	  if (newElem)
      ++elemCnt ;
  }

	int SearchAndUpdate(const char *s, int weight) // Return the count after the update: -1 not found.
	{
		int i ;
		struct _trie *p = &head ;
		for (i = 0 ; s[i] ; ++i)
			if (GetNucCode(s[i]) == -1)
				return -1 ;
		
		for (i = 0 ; s[i] ; ++i)
		{
			int tag = GetNucCode(s[i]) ;
			if (p->next[tag] == NULL)
				return -1 ;
			p = p->next[tag] ;
		}
		p->count += weight ;
		return p->count ;
	}
} ;

class BarcodeCorrector
{
private:
	Trie barcodeFreq ;
public:
	BarcodeCorrector() {}
	~BarcodeCorrector() {}
	
	void SetWhitelist(char *whitelist)
	{
		/*FILE *fp = fopen(whitelist, "r") ;
		char buffer[256] ;
		while ( fscanf(fp, "%s", buffer) != EOF)
			barcodeFreq.Insert(buffer, 1) ;
		fclose(fp) ;*/
		
		char buffer[256] ;
		gzFile fp = gzopen(whitelist, "r") ;
		if (fp == NULL)
		{
			fprintf(stderr, "ERROR: cannot open the barcode whitelist %s\n", whitelist) ;
			exit(EXIT_FAILURE) ;
		}
		while (gzgets(fp, buffer, sizeof(buffer)) != NULL)
		{
			int len = strlen(buffer) ;
			while (len > 0 && (buffer[len - 1] == '\n' || buffer[len - 1] == '\r'))
			{
				buffer[len - 1] = '\0' ;
				--len ;
			}
			if (len > 0)
				barcodeFreq.Insert(buffer, 1) ;
		}
		gzclose(fp) ;
	}

  int GetWhitelistSize()
  {
    return barcodeFreq.GetElemCount() ;
  }

	void CollectBackgroundDistribution(ReadFiles &barcodeFile, ReadFormatter &readFormatter, int caseCnt = 2000000) 
	{
		int readCnt = 0 ;
		bool inComment = readFormatter.IsInComment(FORMAT_BARCODE) ;
		while (barcodeFile.Next())
		{	
			barcodeFreq.SearchAndUpdate(readFormatter.Extract(inComment ? barcodeFile.comment : barcodeFile.seq, 
						FORMAT_BARCODE, true, true), 1) ;
			readCnt += 1 ;
			if (readCnt >= caseCnt) 
				break ;
		}
		barcodeFile.Rewind() ;
	}
	
	// return: -1: could not correct. 0: no need for correction. 1: corrected
	int Correct(char *barcode, char *qual)
	{
		if (barcodeFreq.SearchAndUpdate(barcode, 0) != -1)
		{
			return 0 ;
		}
		else
		{
			int i, j ;
			char testChr[5] = "ACGT" ;
			SimpleVector<struct _triple> records ;

			std::string buffer(barcode) ;
			for ( i = 0 ; barcode[i] ; ++i )
			{
				for (j = 0 ; j < 4; ++j)
				{
					if (testChr[j] == barcode[i])
						continue ;
					buffer[i] = testChr[j] ;
					int cnt = barcodeFreq.SearchAndUpdate(buffer.c_str(), 0) ;
					buffer[i] = barcode[i] ;

					if (cnt != -1)
					{
						struct _triple nr ;
						nr.a = i ;
						nr.b = j ;
						nr.c = cnt ;

						records.PushBack(nr) ;
					}
				}
			}	

			int bestCnt = -1 ;
			int bestTag = -1 ;
			int bestLowQual = 255 ; // the lowest quality score within the best candidates

			int recordCnt = records.Size() ;
			if (recordCnt == 0)
				return -1 ;

			for ( i = 0 ; i < recordCnt ; ++i )
			{
				if (records[i].c > bestCnt)
				{
					bestCnt = records[i].c ;
					bestTag = i ;
					if (qual != NULL)
						bestLowQual = qual[ records[i].a ] ;
				}
				else if (records[i].c == bestCnt)
				{
					if (qual != NULL && qual[records[i].a] < bestLowQual)
					{
						bestLowQual = qual[records[i].a] ;
						bestTag = i ;
					}
				}
			}
			// If there is a N in the sequence, all the corrections at other bases will be invalid implicitly
			// If there are more than one Ns, all the corrections are also invalid implicitly.
			// So there is no need to worry about that the correction must fix N.
			barcode[ records[bestTag].a ] = testChr[ records[bestTag].b ] ;
			return 1 ;
		}
	}
} ;


#endif
