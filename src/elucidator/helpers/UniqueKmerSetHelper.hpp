#pragma once

// Created by Nicholas Hathaway on 5/25/23.
/* 
    
*/


#include <njhcpp/common.h>
#include <njhseq/BamUtils/StrandBiasKmerCorrector.hpp>
#include <njhseq/objects/kmer.h>
#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <njhseq/IO/SeqIO/MultiSeqIO.hpp>
#include <njhseq/readVectorManipulation/readVectorHelpers/readVecChecker.hpp>

namespace njhseq {


class UniqueKmerSetHelper {
public:

	struct CompareReadToSetPars {
		bool includeRevComp = false;
		uint32_t klen = 19;
		std::string sampleName;
		bool pairsSeparate = false;
		uint32_t hardCountOff = 0;
		double fracCutOff = 0;

		uint32_t finalHardCountOff = 0;
		double finalFracCutOff = 0;

		std::set<std::string> excludeSetNames{"genomeRest"};

		//!@brief look up read k-mers in a k-mer -> set(s) index, otherwise check each set
		bool useInvertedKmerIndex_{true};

		uint32_t initialExcludeHardCountOff = 0;
		double initialExcludeFracCutOff = 0;

		uint32_t kmerLengthForEntropyCalc_{1};
		double entropyFilter_{1.95};

		std::vector<char> allowableCharacters_{'A', 'C', 'G', 'T'};
	};


	struct CompareReadToSetRes {
		std::unordered_set<uint64_t> hashedInputKmers;
		std::unordered_set<uint64_t> hashedInputKmersRevComp;
		//!kmers found per set after the cut offs, every set is present
		std::unordered_map<std::string, uint32_t> foundPerSet;
		std::unordered_map<std::string, uint32_t> foundPerSetRevComp;

		std::string winnerSet = "undetermined";
		double bestFrac = 0;
		bool winnerRevComp = false;
		//!every set with kmers found in either orientation after the cut offs
		std::set<std::string> allHits;


		[[nodiscard]] uint32_t getTotalDetermined() const;

		/**@brief Set the winner to "undetermined" if any other set has k-mers found in the winner's orientation */
		void clearWinnerIfOtherSetsHit();

		static VecStr genOutputHeader(const CompareReadToSetPars &compPars);
		static void writeOutputHeader(std::ostream & out, const CompareReadToSetPars &compPars, const std::string & delim = "\t");

		[[nodiscard]] std::vector<std::vector<std::string>> genOutput(const seqInfo &seq,
										 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
										 const CompareReadToSetPars &pars) const;

		void writeOutput(std::ostream & out, const seqInfo &seq,
										 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
										 const CompareReadToSetPars &pars, const std::string & delim = "\t") const;
		[[nodiscard]] Json::Value toJson() const;
	};


	static CompareReadToSetRes compareReadToSets(PairedRead &pseq,
																							 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																							 const CompareReadToSetPars &compPars);

	static CompareReadToSetRes compareReadToSets(seqInfo &seq,
																							 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																							 const CompareReadToSetPars &compPars);



	struct ProcessReadForExtractingPars {
		CompareReadToSetPars compPars;

		bool filter_on_entropy = false;

		bool filterOnNs = false;
		QualFilteringPars qPars;
		std::shared_ptr<ReadCheckerQualCheck> qual_checker;

		uint32_t smallLenCutOff = 0;
		bool writeOutExclude = false;
		bool doNotWriteUndetermined = false;
		bool writeMultiHitSeparate = false;
		bool doReCheckExcludeSets = false;
		uint32_t addingInKmersCountCutOff = 3;

		bool markReadsPerIteration = false;
		bool writeOutFinalKmerSets = false;

		bool filterMultiHitReads = false;

		//!@brief Also write every read assigned to a set as it was sequenced (not reoriented to the set's strand, not
		//! strand-bias corrected) to the writers named by originalOrientationOutName(). There a pair is kept whole when one
		//! mate is assigned to a set and the other mate to no set or to an excluded set (e.g. genomeRest, the gene's flank).
		bool writeOriginalOrientation = false;
		static std::string originalOrientationOutName(const std::string & setName, bool paired) {
			return njh::pasteAsStr(setName, "-originalOrientation", paired ? "-paired" : "-single");
		}

		//!@brief Optional per-set strand-bias k-mer correctors. When present, a read is corrected
		//! right after its winning set and orientation are determined (so it is already in set
		//! orientation) and before it is written. Built by a prior collection pass over the same
		//! reads, which is where the sequencing strand is known; applying needs no strand.
		std::shared_ptr<const std::unordered_map<std::string, std::shared_ptr<StrandBiasKmerCorrector>>> strandBiasCorrectors;

		/**@brief apply the corrector for a set, if one exists, to a set-oriented sequence*/
		uint32_t correctForSet(const std::string & setName, seqInfo & seq) const {
			if (nullptr == strandBiasCorrectors) { return 0; }
			auto search = strandBiasCorrectors->find(setName);
			if (search == strandBiasCorrectors->end() || nullptr == search->second) { return 0; }
			return search->second->applyToSeq(seq.seq_);
		}
	};

	struct ProcessReadForExtractingCounts{
//		std::unordered_map<std::string, uint32_t> readsPerSet;
//		std::unordered_map<std::string, uint32_t> readsPerSetRevComp;
		ProcessReadForExtractingCounts(){
			readCountsPerSet[false] = std::unordered_map<std::string, uint32_t>{};
			readCountsPerSet[true] = std::unordered_map<std::string, uint32_t>{};
		}

		std::unordered_map<bool, std::unordered_map<std::string, uint32_t>> readCountsPerSet;
		std::unordered_map<std::string, uint32_t> inversePairReadCountsPerSet;// the count of times the paris ended up in same set but in opposite directions
		std::unordered_map<std::string, uint32_t> multiHitReadCounts;// the count of times the extracted hits had more than 1 hit


		uint32_t smallLenCutOffCount = 0;
		uint32_t poorQualityCount = 0;
		uint32_t containsNs = 0;

		uint32_t filteredDissimilarCount = 0;//not to be included final counts

		void addOtherCounts(const ProcessReadForExtractingCounts & otherCounts);
		[[nodiscard]] uint64_t genTotalInversePairCount() const;
		[[nodiscard]] uint64_t genTotalMultihitCount() const;

		[[nodiscard]] uint64_t getTotalCounts() const;
		[[nodiscard]] uint64_t genTotalUndeterminedCount() const;
		[[nodiscard]] uint64_t genTotalDeterminedCount() const;
		static VecStr genOutCountsHeader(const ProcessReadForExtractingPars & extractingPars);
		static void writeOutCountsHeader(std::ostream & out, const ProcessReadForExtractingPars & extractingPars, const std::string & delim = "\t");


		[[nodiscard]] std::vector<std::vector<std::string>> genOutCounts(const ProcessReadForExtractingPars & extractingPars,
												const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
												const std::string & iterName) const;

		void writeOutCounts(std::ostream & out, const ProcessReadForExtractingPars & extractingPars,
											const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
												const std::string & iterName, const std::string & delim = "\t") const;



	};

	static bool readPassesQCChecks(seqInfo &seq,
	                               const ProcessReadForExtractingPars &extractingPars,
	                               ProcessReadForExtractingCounts &counts
	);


	static void processReadForExtracting(PairedRead &pseq,
																			 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																			 const ProcessReadForExtractingPars &extractingPars,
																			 MultiSeqIO &seqOut, ProcessReadForExtractingCounts &counts);

	static void processReadForFilteringPairsSeparate(PairedRead &pseq,
																										const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																										const ProcessReadForExtractingPars &extractingPars,
																										MultiSeqIO &seqOut,
																										ProcessReadForExtractingCounts &counts,
																										const std::string & iterationName,
																										const std::string & filterName,
																										const std::string & keepName);

	static void processReadForFilteringPairsTogether(PairedRead &pseq,
																									 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																									 const ProcessReadForExtractingPars &extractingPars,
																									 MultiSeqIO &seqOut,
																									 ProcessReadForExtractingCounts &counts,
																									 const std::string & iterationName,
																									 const std::string & filterName,
																									 const std::string & keepName);

	static void processReadForFiltering(seqInfo &seq,
																									 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																									 const ProcessReadForExtractingPars &extractingPars,
																									 MultiSeqIO &seqOut,
																									 ProcessReadForExtractingCounts &counts,
																									 const std::string & iterationName,
																									 const std::string & filterName,
																									 const std::string & keepName);

	static void processReadForExtractingPairsSeparate(PairedRead &pseq,
																			 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																			 const ProcessReadForExtractingPars &extractingPars,
																			 MultiSeqIO &seqOut, ProcessReadForExtractingCounts &counts);

	static void processReadForExtractingPairsTogether(PairedRead &pseq,
																			 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																			 const ProcessReadForExtractingPars &extractingPars,
																			 MultiSeqIO &seqOut, ProcessReadForExtractingCounts &counts);

	/**@brief Extract a single read
	 * @param isSecondMate the read is the second mate of a pair read in with its mate reverse complemented, so as
	 * sequenced it is the reverse complement of seq (only used for the original orientation output)
	 */
	static void processReadForExtracting(seqInfo &seq,
																			 const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
																			 const ProcessReadForExtractingPars &extractingPars,
																			 MultiSeqIO &seqOut, ProcessReadForExtractingCounts &counts,
																			 bool isSecondMate = false);


	/**@brief One k-mer -> the set or sets holding it, see njhseq::KmerSetInvertedIndex
	 */
	using InvertedKmerIndex = njhseq::KmerSetInvertedIndex;

	static std::shared_ptr<const InvertedKmerIndex> getInvertedIndex(
			const std::unordered_map<std::string, std::unordered_set<uint64_t>> & sets);

	/**@brief The index for sets, or nullptr when use is false or the index can't be used for sets */
	static std::shared_ptr<const InvertedKmerIndex> getUsableInvertedIndex(
			const std::unordered_map<std::string, std::unordered_set<uint64_t>> & sets, bool use);

	/**@brief Count each hashed k-mer (TwoBitKmerEncoder) of a sequence longer than klen, then of its reverse complement if includeRevComp
	 * @param kmerCounts hashed k-mer to the number of times it was seen, added to
	 */
	static void countReadKmers(const std::string & seq, uint32_t klen, bool includeRevComp, std::unordered_map<uint64_t, uint64_t> & kmerCounts);

	/**@brief Count the hashed k-mers of a pair, mate k-mers already seen in the first mate are not counted again
	 *
	 * The first mate's k-mers are counted, then the mate's, then if includeRevComp the first mate's reverse complement
	 * k-mers and the mate's reverse complement k-mers. Only reads longer than klen add k-mers.
	 * @param kmerCounts hashed k-mer to the number of times it was seen, added to
	 */
	static void countPairedReadKmers(const PairedRead & pseq, uint32_t klen, bool includeRevComp, std::unordered_map<uint64_t, uint64_t> & kmerCounts);

	/**@brief Tally of the k-mers from many reads found in each unique k-mer set, a read k-mer counts toward the first set holding it */
	struct KmerSetTally {
		std::unordered_map<std::string, std::unordered_map<uint64_t, uint64_t>> occurrencesPerSet; ///< set to each k-mer found and the times it was found
		std::unordered_map<std::string, std::vector<uint64_t>> kmersPerReadPerSet; ///< set to, for each read with k-mers in the set, its number of distinct k-mers in the set

		/**@brief Tally one read's k-mers
		 * @param kmerCounts the read's hashed k-mers and the times each occurs in the read
		 * @param uniqueKmersPerSet the sets, checked in turn when invIndex is nullptr
		 * @param invIndex the index for uniqueKmersPerSet, see getUsableInvertedIndex()
		 */
		void addRead(const std::unordered_map<uint64_t, uint64_t> & kmerCounts,
				const std::unordered_map<std::string, std::unordered_set<uint64_t>> & uniqueKmersPerSet,
				const std::shared_ptr<const InvertedKmerIndex> & invIndex);

		void add(const KmerSetTally & other);

		/**@brief Write the header for writeSetRow() */
		static void writeHeader(std::ostream & out);

		/**@brief Write the tab separated row for one set: sample, set, reads, meanPerRead, total, total1, total2, unique, unique1, unique2, uniqueInSet,
		 * meanOccurrence, meanOccurrence1, meanOccurrence2, fracUniqFound, fracUniqFound1, fracUniqFound2, where 1 and 2 count only k-mers found more than once and more than twice
		 */
		void writeSetRow(std::ostream & out, const std::string & sampleName, const std::string & setName,
				const std::unordered_set<uint64_t> & setKmers) const;
	};

	static std::unordered_map<std::string, std::unordered_map<uint64_t, uint32_t>>
	readInNewKmersFromExtractedReads(const bfs::path &directoryIn,
																	 const VecStr &kmerSets,
																	 const ProcessReadForExtractingPars &extractingPars);
	struct FilePositons {
		FilePositons() = default;
		std::ifstream::pos_type r1FnpEnd = 0;
		std::ifstream::pos_type r2FnpEnd = 0;
		std::ifstream::pos_type singleFnpEnd = 0;
	};
	static std::unordered_map<std::string, std::unordered_map<uint64_t, uint32_t>>
	readInNewKmersFromExtractedReads(const bfs::path &directoryIn,
																	 const VecStr &kmerSets,
																	 const ProcessReadForExtractingPars &extractingPars,
																	 const std::unordered_map<std::string, UniqueKmerSetHelper::FilePositons> & positionAfterLastIteration);

	static std::unordered_map<std::string, std::unordered_set<uint64_t>> filterReExtractedKmersForNonUnique(
					const std::unordered_map<std::string, std::unordered_map<uint64_t, uint32_t>> &rawKmersPerInput,
					const ProcessReadForExtractingPars &extractingPars,
					const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
					std::unordered_set<uint64_t> &nonUniqueKmersPerSet) ;

	static std::unordered_map<std::string, std::unordered_set<uint64_t>> filterReExtractedKmersForNonUniqueIncludeExcludedSets(
					const std::unordered_map<std::string, std::unordered_map<uint64_t, uint32_t>> &rawKmersPerInput,
					const ProcessReadForExtractingPars &extractingPars,
					const std::unordered_map<std::string, std::unordered_set<uint64_t>> &uniqueKmersPerSet,
					std::unordered_set<uint64_t> &nonUniqueKmersPerSet) ;


};



}  // namespace njhseq

