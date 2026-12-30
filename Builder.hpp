#ifndef _MOURISL_BUILDER_HEADER
#define _MOURISL_BUILDER_HEADER

#include "ReadFiles.hpp"
#include "compactds/Sequence_Hybrid.hpp"
#include "compactds/Sequence_RunBlock.hpp"
#include "compactds/Sequence_RunBlockOneTree.hpp"
#include "compactds/FMBuilder.hpp"
#include "compactds/FMIndex.hpp"
#include "compactds/Alphabet.hpp"
#include "compactds/SequenceCompactor.hpp"
#include "compactds/ParallelUtils.hpp"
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

  // Mask and compact the genomes. The raw sequences in genomeBatch are released. 
  static void PreprocessGenomeBatch(struct _Read *genomeBatch, int batchSize, SequenceCompactor &seqCompactor, int elemLength, Dustmasker *dustmasker, int threadCnt, FixedSizeElemArray *compactGenomes)
  {
    std::atomic<int> next(0) ;
    ParallelUtils::RunThreads(MIN(threadCnt, batchSize), [&](int tid)
    {
      int i ;
      std::vector<struct _dustmasker_perfect_interval> dustmaskerIntervals ;
      std::vector<struct _dustmasker_perfect_interval> dustmaskerWindowIntervals ; 
      while ((i = next.fetch_add(1)) < batchSize)
      {
        char *seq = genomeBatch[i].seq ;
        if (dustmasker != NULL)
        {
          dustmasker->MaskWithBuffer(seq, strlen(seq), dustmaskerWindowIntervals, dustmaskerIntervals) ;
          for (size_t j = 0 ; j < dustmaskerIntervals.size() ; ++j)
            memset(seq + dustmaskerIntervals[j].start, 'N', dustmaskerIntervals[j].end - dustmaskerIntervals[j].start + 1) ;
        }

        compactGenomes[i].Malloc(elemLength, 0) ;
        seqCompactor.Compact(seq, compactGenomes[i]) ;
        free(seq) ;
        genomeBatch[i].seq = NULL ;
      }
    }) ;
  }

  // Convert the selected SAs to sequence ID. The sampled SAs are already converted when building the BWT.
  void TransformSelectedSAToSeqId(struct _FMBuilderParam &fmBuilderParam, const std::vector<size_t> &genomeSeqIds,
      const PartialSum &lenPsum)
  {
    size_t i ;
    if (!fmBuilderParam.hasEndMarker)
    {
      for (std::map<size_t, size_t>::iterator iter = fmBuilderParam.selectedSA.begin() ;
          iter != fmBuilderParam.selectedSA.end() ; ++iter)
      {
        iter->second = genomeSeqIds[lenPsum.Search(iter->second + fmBuilderParam.precomputeWidth + 1)] ; // the selected SA stores the fuzzy start position for the next genome, so we need to plus the adjusted boundary.
      }
    }
    else
    {
      // Though $ represents the end of a sequence, its corresponding SA will be assigned to the next seqID, kind of representing the start of the next sequence 
      for (i = 0 ; i < fmBuilderParam.endMarkerCnt ; ++i)
      {
        size_t k = lenPsum.Search(fmBuilderParam.endMarkerSA[i] + 1) ; // This function handles the overflow case
        if (k >= genomeSeqIds.size()) 
          k = genomeSeqIds.size() - 1 ;
        fmBuilderParam.endMarkerSA[i] = genomeSeqIds[k] ;
      }
    }
    fmBuilderParam.adjustedSA0 = genomeSeqIds[0] ;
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
    size_t maxBatchLen = MIN((size_t)1000000000, fmBuilderParam.threadCnt * 64000000) ;
    if (memoryConstraint != 0)
      maxBatchLen = MIN(maxBatchLen, memoryConstraint / 10) ;
    std::vector<size_t> seqidBatch ;
    FixedSizeElemArray *compactGenomes = new FixedSizeElemArray[maxBatchSize] ;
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
        seqidBatch.push_back(seqid) ;
        totalSeqLen += refGenomeFile.GetReadLength() ;
        ++batchSize ; // valid genome sequence is added to the batch
        if (totalSeqLen > maxBatchLen)
          break ;
      } 
      if (batchSize == 0)
        break ;
      PreprocessGenomeBatch(genomeBatch, batchSize, seqCompactor, genomes.GetElemLength(), dust ? &dustmasker : NULL, fmBuilderParam.threadCnt, compactGenomes) ;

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
      
      for (k = 0 ; k < batchSize ; ++k)
        compactGenomes[k].Free() ;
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
    

    // Store the sequence ID instead of the position for the sampled SA
    PartialSum lenPsum ;
    lenPsum.Init(genomeLens.data(), genomeLens.size()) ;
    // The precomputeWidth + 1 here to handle the fuzzy boundary. No need for it if the boundary is accurately stored
    const size_t fuzzyBoundary = fmBuilderParam.hasEndMarker ? 0 : fmBuilderParam.precomputeWidth + 1 ;
    fmBuilderParam.convertSA = [&lenPsum, &genomeSeqIds, fuzzyBoundary, totalGenomeSize](size_t sa) -> size_t
    {
      return genomeSeqIds[lenPsum.Search(sa + fuzzyBoundary < totalGenomeSize ? sa + fuzzyBoundary : sa)] ;
    } ;
    for (i = 0 ; i < genomeCnt ; ++i)
    {
      fmBuilderParam.convertSAMax = MAX(fmBuilderParam.convertSAMax, genomeSeqIds[i]) ;
      fmBuilderParam.checkpointTag = fmBuilderParam.checkpointTag * 1000003 + genomeSeqIds[i] ;
      fmBuilderParam.checkpointTag = fmBuilderParam.checkpointTag * 1000003 + genomeLens[i] ;
    }

    if (memoryConstraint != 0)
      FMBuilder::InferParametersGivenMemory(totalGenomeSize, alphabetSize, memoryConstraint, fmBuilderParam) ;
    FMBuilder::Build(genomes, totalGenomeSize, alphabetSize, BWT, firstISA, fmBuilderParam) ;

    genomes.Free() ;
    fmBuilderParam.convertSA = nullptr ; // It refers to the local variables
    TransformSelectedSAToSeqId(fmBuilderParam, genomeSeqIds, lenPsum) ;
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

  void Save(const char *outputPrefix)
  {
    char outputFileName[1024] ; 
    // Convert the sampled point to seqID.
    FILE *fpOutput ;
    // .1.cfr file is for the index
    sprintf(outputFileName, "%s.1.cfr", outputPrefix) ;
    fpOutput = fopen(outputFileName, "w") ;
    _fmIndex.Save(fpOutput) ;
    fclose(fpOutput) ;

    // .2.cfr file is for taxonomy structure
    sprintf(outputFileName, "%s.2.cfr", outputPrefix) ;
    fpOutput = fopen(outputFileName, "w") ;
    _taxonomy.Save(fpOutput) ;
    fclose(fpOutput) ;

    // .3.cfr file is for sequence length
    sprintf(outputFileName, "%s.3.cfr", outputPrefix) ;
    fpOutput = fopen(outputFileName, "w") ;
    for (std::map<size_t, size_t>::iterator iter = _seqLength.begin() ; 
        iter != _seqLength.end() ; ++iter)
    {
      size_t tmp[2] = {iter->first, iter->second} ;
      fwrite(tmp, sizeof(tmp[0]), 2, fpOutput) ;
    }
    fclose(fpOutput) ;

    // .4.cfr file is tsv file for some version information
    sprintf(outputFileName, "%s.4.cfr", outputPrefix) ;
    fpOutput = fopen(outputFileName, "w") ;
    OutputBuilderMeta(fpOutput, _fmIndex) ;
    fclose(fpOutput) ;
  }
} ;

#endif
