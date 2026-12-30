#ifndef _MOURISL_BUILDER_HEADER
#define _MOURISL_BUILDER_HEADER

#include "ReadFiles.hpp"
#include "FileUtils.hpp"
#include "compactds/Sequence_Hybrid.hpp"
#include "compactds/Sequence_RunBlock.hpp"
#include "compactds/Sequence_RunBlockOneTree.hpp"
#include "compactds/FMBuilder.hpp"
#include "compactds/FMIndex.hpp"
#include "compactds/Alphabet.hpp"
#include "compactds/SequenceCompactor.hpp"
#include "Taxonomy.hpp"
#include "Dustmasker.hpp"

// Holds various method regarding building index
using namespace compactds ; 

template <class FMseqclass>
class Builder
{
private:
  FMIndex<FMseqclass> _fmIndex ;
  Taxonomy _taxonomy ;
  std::map<size_t, size_t> _seqLength ; // we use map here is for the case that a seq show up in the conversion table but not in the actual genome file.
  bool _protein ;

  struct _preprocessThreadArg
  {
    int tid ;
    int threadCnt ;
    struct _Read *genomeBatch ;
    int batchSize ;
    Dustmasker *dustmasker ;

    // Preprocess result is the compact genomes
    SequenceCompactor *seqCompactor ;
    FixedSizeElemArray *compactGenomes ;
  } ;

  static void *Preprocess_Thread(void *pArg)
  {
    int i ;
    size_t j, k ;
    struct _preprocessThreadArg &arg = *((struct _preprocessThreadArg *)pArg) ;
    int tid = arg.tid ;
    std::vector<struct _dustmasker_perfect_interval> dustmaskerIntervals ;
    std::vector<struct _dustmasker_perfect_interval> dustmaskerWindowIntervals ; 

    for ( i = 0 ; i < arg.batchSize ; ++i)
    {
      if (i % arg.threadCnt != tid)
        continue ;

      if (arg.dustmasker != NULL)
      {
        arg.dustmasker->MaskWithBuffer(arg.genomeBatch[i].seq, strlen(arg.genomeBatch[i].seq), dustmaskerWindowIntervals, dustmaskerIntervals) ;
        size_t maskRegionSize = dustmaskerIntervals.size() ;
        for (j = 0 ; j < maskRegionSize ; ++j)
        {
          size_t start = dustmaskerIntervals[j].start ;
          size_t end = dustmaskerIntervals[j].end ;
          for (k = start ; k <= end ; ++k)
            arg.genomeBatch[i].seq[k] = 'N' ;
        }
      }

      arg.seqCompactor->Compact(arg.genomeBatch[i].seq, *(arg.compactGenomes + i)) ;
    }
    if (arg.threadCnt > 1)
      pthread_exit(NULL) ;
    else
      return NULL;
  }

  static void PreprocessGenomeBatch(struct _Read *genomeBatch, int batchSize, SequenceCompactor &seqCompactor, Dustmasker *dustmasker, int threadCnt, FixedSizeElemArray *compactGenomes)
  {
    int i ;
    pthread_t *threads = (pthread_t *)malloc(sizeof(pthread_t) * threadCnt) ;
    struct _preprocessThreadArg *threadArgs = (struct _preprocessThreadArg *)malloc(sizeof(struct _preprocessThreadArg) * threadCnt) ; 
    pthread_attr_t attr ;
    pthread_attr_init( &attr ) ;
    pthread_attr_setdetachstate( &attr, PTHREAD_CREATE_JOINABLE ) ;

    for (i = 0 ; i < threadCnt ; ++i)
    {
      threadArgs[i].tid = i ;
      threadArgs[i].threadCnt = threadCnt ;
      threadArgs[i].genomeBatch = genomeBatch ;
      threadArgs[i].batchSize = batchSize ;
      threadArgs[i].dustmasker = dustmasker ;
      threadArgs[i].seqCompactor = &seqCompactor ;
      threadArgs[i].compactGenomes = compactGenomes ;
    }

    for (i = 0 ; i < batchSize ; ++i)
    {
      compactGenomes[i].SetSize(0) ;
    }

    if (threadCnt <= 1)
    {
      Preprocess_Thread((void *)&threadArgs[0]) ;
    }
    else
    {
      for (i = 0 ; i < threadCnt ; ++i)
        pthread_create(&threads[i], &attr, Preprocess_Thread, (void *)&threadArgs[i]) ;
      for (int i = 0 ; i < threadCnt ; ++i)
        pthread_join(threads[i], NULL) ;
    }
    pthread_attr_destroy( &attr ) ;
    free(threads) ;
    free(threadArgs) ;
  }

  // SampledSA need to be processed before FMIndex.Init() because the sampledSA is represented by FixedElemLengthArray, which requires the largest element size
  void TransformSampledSAToSeqId(struct _FMBuilderParam &fmBuilderParam, std::vector<size_t> genomeSeqIds,
      std::vector<size_t> genomeLens, size_t n)
  {
    size_t i ;
    PartialSum lenPsum ;
    lenPsum.Init(genomeLens.data(), genomeLens.size()) ;
    if (!fmBuilderParam.hasEndMarker)
    {
      for (i = 0 ; i < fmBuilderParam.sampleSize ; ++i)
      {
        // The precomputeWidth + 1 here to handle the fuzzy boundary
        if (fmBuilderParam.sampledSA[i] + fmBuilderParam.precomputeWidth + 1 < n)
          fmBuilderParam.sampledSA[i] = genomeSeqIds[lenPsum.Search(
              fmBuilderParam.sampledSA[i] + fmBuilderParam.precomputeWidth + 1)] ;  
        else
          fmBuilderParam.sampledSA[i] = genomeSeqIds[lenPsum.Search(
              fmBuilderParam.sampledSA[i])] ;
      }
      fmBuilderParam.adjustedSA0 = genomeSeqIds[0] ;

      for (std::map<size_t, size_t>::iterator iter = fmBuilderParam.selectedSA.begin() ;
          iter != fmBuilderParam.selectedSA.end() ; ++iter)
      {
        iter->second = genomeSeqIds[lenPsum.Search(iter->second + fmBuilderParam.precomputeWidth + 1)] ; // the selected SA stores the fuzzy start position for the next genome, so we need to plus the adjusted boundary.
      }
    }
    else
    {
      for (i = 0 ; i < fmBuilderParam.sampleSize ; ++i)
      {
        // No need for the fuzzy boundary if the boundary is accurately stored
        fmBuilderParam.sampledSA[i] = genomeSeqIds[lenPsum.Search(
            fmBuilderParam.sampledSA[i])] ;
      }

      // Though $ represents the end of a sequence, its corresponding SA will be assigned to the next seqID, kind of representing the start of the next sequence 
      for (i = 0 ; i < fmBuilderParam.endMarkerCnt ; ++i)
      {
        size_t k = lenPsum.Search(fmBuilderParam.endMarkerSA[i] + 1) ; // This function handles the overflow case
        if (k >= genomeSeqIds.size()) 
          k = genomeSeqIds.size() - 1 ;
        fmBuilderParam.endMarkerSA[i] = genomeSeqIds[k] ;
      }
      fmBuilderParam.adjustedSA0 = genomeSeqIds[0] ;
    }
  }

  static std::string GetIndexFileName(const char *outputPrefix, int i)
  {
    char suffix[32] ;
    sprintf(suffix, ".%d.cfr", i) ;
    return std::string(outputPrefix) + suffix ;
  }

public: 
  Builder() {_protein = false;}
  ~Builder() 
  {
    _fmIndex.Free() ;
    _taxonomy.Free() ;
  }

  void SetRBBWTBlockSize(size_t b)
  {
    _fmIndex.SetSequenceExtraParameter((void *)b) ;
  }

  void Build(ReadFiles &refGenomeFile, char *taxonomyFile, char *nameTable, char *conversionTable, bool conversionTableAtFileLevel, bool concatSameTaxIdSeqs, bool ignoreUncategorizedSeqs, bool dust, uint64_t subsetTax, size_t memoryConstraint, struct _FMBuilderParam &fmBuilderParam, const char *alphabetList)
  {
    size_t i ;
    int k ;
    const int alphabetSize = strlen(alphabetList) ;
  
    _taxonomy.Init(taxonomyFile, nameTable, conversionTable, conversionTableAtFileLevel)  ; 

    FixedSizeElemArray genomes ;
    std::map<size_t, FixedSizeElemArray *> taxIdGenomes ; // the genomes from each tax ID. For the concatSameTaxIdSeqs option.
    SequenceCompactor seqCompactor ;
    if (alphabetList[0] == '$')
    {
      seqCompactor.SetEndingAlphabet('$') ;
      fmBuilderParam.hasEndMarker = true ;
      _protein = true ; // Assume only use $ symbol when indexing protein database
    }
    seqCompactor.Init(alphabetList, genomes, 1000000) ;
    
    std::map<size_t, int> selectedTaxIds ;
    if (subsetTax != 0)
      _taxonomy.GetChildrenTax(_taxonomy.CompactTaxId(subsetTax), selectedTaxIds) ; 
    std::vector<size_t> genomeSeqIds ;
    std::vector<size_t> genomeLens ; 

    // The batches for preprocessing genomes
    struct _Read *genomeBatch = NULL ;
    const int maxBatchSize = 1024 * fmBuilderParam.threadCnt ;
    genomeBatch = (struct _Read *)calloc(sizeof(struct _Read), maxBatchSize) ;
    std::vector<size_t> seqidBatch ;
    FixedSizeElemArray *compactGenomes = new FixedSizeElemArray[maxBatchSize] ;
    for (k = 0 ; k < maxBatchSize ; ++k)
    {
      compactGenomes[k].Malloc(genomes.GetElemLength(), 1000000) ; // genomes is initialized through seqCompactor above, so we can reuse the element length.
    }
    Dustmasker dustmasker ;
    if (dust)
    {
      dustmasker.SetIgnoreLetterCase(true) ;
      dustmasker.Init("ACGT") ;
    }

    while (1)
    {
      int batchSize = 0 ;
      size_t totalSeqLen = 0 ; // The total length of the sequences in the current batch, used to estimate memory usage.
      seqidBatch.clear() ;
      for (batchSize = 0 ; batchSize < maxBatchSize ; )
      {
        int readFileStatus = refGenomeFile.NextWithBuffer(&genomeBatch[batchSize].id, 
            &genomeBatch[batchSize].seq,
            &genomeBatch[batchSize].qual, &genomeBatch[batchSize].comment) ;
        if (readFileStatus == 0)  
          break ;

        size_t seqid = 0 ;
        char fileNameBuffer[1024] ;
        if (conversionTableAtFileLevel)
        {
          Utils::GetFileBaseName(refGenomeFile.GetFileName( refGenomeFile.GetCurrentFileInd() ).c_str(), 
              "fna|fa|fasta|faa", fileNameBuffer) ;
          seqid = _taxonomy.SeqNameToId(fileNameBuffer) ;
        }
        else
          seqid = _taxonomy.SeqNameToId(genomeBatch[batchSize].id) ;

        if (subsetTax != 0)
        {
          size_t taxid = _taxonomy.SeqIdToTaxId(seqid) ;
          if (selectedTaxIds.find(taxid) == selectedTaxIds.end())
            continue ;
        }

        if (!conversionTableAtFileLevel && _seqLength.find(seqid) != _seqLength.end()) // Assume there is no duplicated seqid. Though this happens a lot in the protein database...we handle that by promoting the seqid's corresponding taxID to LCA, so we only need to store that sequence once.
          continue ;

        if (seqid >= _taxonomy.GetSeqCount())
        {
          fprintf(stderr, "WARNING: taxonomy id doesn't exist for %s!\n", 
              conversionTableAtFileLevel ? fileNameBuffer : genomeBatch[batchSize].id) ;
          if (!ignoreUncategorizedSeqs)
            seqid = _taxonomy.AddExtraSeqName(conversionTableAtFileLevel ? fileNameBuffer : genomeBatch[batchSize].id) ;
          else
            continue ;
        }
        else if (ignoreUncategorizedSeqs && !_taxonomy.IsSeqTaxIdInTree(seqid))
          continue ;
        seqidBatch.push_back(seqid) ;
        totalSeqLen += refGenomeFile.GetReadLength() ;
        ++batchSize ; // valid genome sequence is added to the batch
        if (totalSeqLen > (memoryConstraint != 0 ? memoryConstraint / 10 : 1000000000ull))
            break ;
      } 
      if (batchSize == 0)
        break ;
      PreprocessGenomeBatch(genomeBatch, batchSize, seqCompactor, dust ? &dustmasker : NULL, fmBuilderParam.threadCnt, compactGenomes) ;

      // Now put the processed genomes into the final form.
      for (k = 0 ; k < batchSize ; ++k)
      {
        size_t seqid = seqidBatch[k] ;
        size_t len = compactGenomes[k].GetSize() ; 
        
        if (!conversionTableAtFileLevel && _seqLength.find(seqid) != _seqLength.end()) // Do this check again to avoid duplicated seqid in the same batch. 
          continue ;

        if (!concatSameTaxIdSeqs)
        {
          if (len < fmBuilderParam.precomputeWidth + 1ull) // A genome too short
          {
            fprintf(stderr, "WARNING: %s is filtered due to its short length (could be from masker)!\n", genomeBatch[k].id) ;
            continue ;
          }
          genomes.PushBack(compactGenomes[k], len) ;

          if (_seqLength.find(seqid) == _seqLength.end() )
          {
            _seqLength[seqid] = len ;
            genomeSeqIds.push_back(seqid) ;
            genomeLens.push_back(len) ;
          }
          else // This should only happen when conversionTableAtFileLevel is true, and seqid is esstentially filename, so genomeLens can be safely added together.
          {
            _seqLength[seqid] += len ;
            genomeLens[ genomeLens.size() - 1 ] += len ;
          }
        }
        else // concatenate seuqences with the same tax ID
        {
          size_t taxid = _taxonomy.SeqIdToTaxId(seqid) ;
          if (taxIdGenomes.find(taxid) == taxIdGenomes.end())
          {
            FixedSizeElemArray *a = new FixedSizeElemArray ;
            seqCompactor.Init(alphabetList, *a, 10000) ;
            taxIdGenomes[taxid] = a ;
          }

          FixedSizeElemArray *a = taxIdGenomes[taxid] ;
          if (len < fmBuilderParam.precomputeWidth + 1ull) // A genome too short
          {
            fprintf(stderr, "WARNING: %s is filtered due to its short length (could be from masker)!\n", genomeBatch[k].id) ;
            continue ;
          }
          a->PushBack(compactGenomes[k], len) ;
          _seqLength[seqid] = len ;
        }
      } // End of for loop with k
      
      // Check whether the compactGenomes took too much total memory. 
      if (memoryConstraint != 0)
      {
        size_t totalBufferSize = 0 ;
        for (k = 0 ; k < maxBatchSize ; ++k)
          totalBufferSize += compactGenomes[k].GetSpace() ;
        if (totalBufferSize > memoryConstraint / 10)
        {
          for (k = 0 ; k < maxBatchSize ; ++k)
          {
            compactGenomes[k].Free() ;
            compactGenomes[k].Malloc(genomes.GetElemLength(), 1000000) ; // genomes is initialized through seqCompactor above, so we can reuse the element length.
          }
        }
      }
    } // End of while loop for reading genome batches 
  
    // Release the variables related to load genome batches
    refGenomeFile.FreeBatch(genomeBatch, maxBatchSize) ;
    free(genomeBatch) ;
    delete [] compactGenomes ;

    if (concatSameTaxIdSeqs)
    {
      genomes.SetSize(0) ;
      _seqLength.clear() ;

      // In this case, seqId essentially is taxId
      _taxonomy.SetTaxIdAsSeqId() ;

      for ( std::map<size_t, FixedSizeElemArray *>::iterator iter = taxIdGenomes.begin() ;
          iter != taxIdGenomes.end() ; ++iter)
      {
        if (iter->second->GetSize() == 0)
        {
          delete iter->second ;
          continue ;
        }
        genomes.PushBack(*(iter->second), iter->second->GetSize()) ;
        genomeSeqIds.push_back(iter->first) ;
        genomeLens.push_back(iter->second->GetSize()) ;
        _seqLength[iter->first] = iter->second->GetSize() ;
        delete iter->second ;
      }
      Utils::PrintLog("Finish concatenating genomes") ; 
    }

    FixedSizeElemArray BWT ;
    size_t firstISA ;
    
    // Put in the genome boundary information for selected SA in our FM index
    size_t genomeCnt = genomeLens.size() ;
    if (genomeCnt == 0)
    {
      fprintf(stderr, "ERROR: found 0 genomes in the input or after filtering.\n") ;
      exit(EXIT_FAILURE) ;
    }

    if (!fmBuilderParam.hasEndMarker)
    {
      size_t psum = 0 ; // genome length partial sum
      for (i = 0 ; i < genomeCnt - 1 ; ++i)
      {
        psum += genomeLens[i] ;
        if (psum < (size_t)fmBuilderParam.precomputeWidth + 1ull) // default: 12bp fuzzy boundary
          continue ;
        fmBuilderParam.selectedISA[psum - fmBuilderParam.precomputeWidth - 1] ;
      }
    }
    
    size_t totalGenomeSize = genomes.GetSize() ;
    Utils::PrintLog("Found %lu sequences with total length %lu bp.", 
        genomeCnt, totalGenomeSize) ;
    
    if (memoryConstraint != 0)
      FMBuilder::InferParametersGivenMemory(genomes.GetSize(), alphabetSize, memoryConstraint,fmBuilderParam) ;
    /*{
      size_t memoryCost = totalGenomeSize / 4 / WORDBYTES + DIV_CEIL(totalGenomeSize, fmBuilderParam.sampleRate) * Utils::Log2Ceil(genomeCnt) ; // We need to substract other portion out, like the space for the rank structure and the reduced sampled SA. ;
      if (memoryConstraint > adjustMemoryCost) 
      {
        FMBuilder::InferParametersGivenMemory(totalGenomeSize, alphabetSize, 
            memoryConstraint, fmBuilderParam) ; 
      }
      else
      {
        Utils::PrintLog("No enough memory, please increase the memory allocation.") ;
        exit(0) ;
      }
    }*/

    FMBuilder::Build(genomes, totalGenomeSize, alphabetSize, BWT, firstISA, fmBuilderParam) ;

    genomes.Free() ;
    Utils::PrintLog("Start to transform sampled SA to sequence ID.") ;
    TransformSampledSAToSeqId(fmBuilderParam, genomeSeqIds, genomeLens, totalGenomeSize) ;
    Utils::PrintLog("Start to compress BWT with RBBWT.") ;
    _fmIndex.Init(BWT, totalGenomeSize, 
        firstISA, fmBuilderParam, alphabetList, alphabetSize) ;
    Utils::PrintLog("centrifuger-build finishes.") ;
  }

  void OutputBuilderMeta(FILE *fp, const FMIndex<FMseqclass> &fm) 
  {
    fprintf(fp, "version\t" CENTRIFUGER_VERSION "\n") ;
    fprintf(fp, "SA_sample_rate\t%d\n", fm._auxData.sampleRate) ;
    fprintf(fp, "sequence_type\t%s\n", _protein ? "amino_acid" : "nucleotide") ;

    time_t mytime = time(NULL) ;
    struct tm *localT = localtime( &mytime ) ;
    char stime[500] ;
    strftime( stime, sizeof( stime ), "%c", localT ) ;
    fprintf(fp, "build_date\t%s", stime) ;
  }

  // Stop before the construction, which can take days, if the index cannot be saved.
  static void CheckOutput(const char *outputPrefix)
  {
    int i ;
    for (i = 1 ; i <= 4 ; ++i)
      FileUtils::CheckWritable(GetIndexFileName(outputPrefix, i)) ;
  }

  void Save(const char *outputPrefix)
  {
    // .1.cfr file is for the index
    std::string fileName = GetIndexFileName(outputPrefix, 1) ;
    FILE *fpOutput = FileUtils::Open(fileName, "w") ;
    _fmIndex.Save(fpOutput) ;
    FileUtils::CloseWritten(fpOutput, fileName) ;

    // .2.cfr file is for taxonomy structure
    fileName = GetIndexFileName(outputPrefix, 2) ;
    fpOutput = FileUtils::Open(fileName, "w") ;
    _taxonomy.Save(fpOutput) ;
    FileUtils::CloseWritten(fpOutput, fileName) ;

    // .3.cfr file is for sequence length
    fileName = GetIndexFileName(outputPrefix, 3) ;
    fpOutput = FileUtils::Open(fileName, "w") ;
    for (std::map<size_t, size_t>::iterator iter = _seqLength.begin() ; 
        iter != _seqLength.end() ; ++iter)
    {
      size_t tmp[2] = {iter->first, iter->second} ;
      fwrite(tmp, sizeof(tmp[0]), 2, fpOutput) ;
    }
    FileUtils::CloseWritten(fpOutput, fileName) ;

    // .4.cfr file is tsv file for some version information
    fileName = GetIndexFileName(outputPrefix, 4) ;
    fpOutput = FileUtils::Open(fileName, "w") ;
    OutputBuilderMeta(fpOutput, _fmIndex) ;
    FileUtils::CloseWritten(fpOutput, fileName) ;
  }
} ;

#endif
