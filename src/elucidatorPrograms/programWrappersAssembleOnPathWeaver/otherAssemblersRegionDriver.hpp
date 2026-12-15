#pragma once

/*
 * otherAssemblersRegionDriver.hpp
 *
 * The shared driver for the run<Assembler>OnPathWeaverRegions commands, which run other assemblers on the same regions
 * PathWeaver is run on so they can be compared to it.
 *
 * For each region the driver
 *   1) pulls the region's reads straight from the sample's BAM as they came off the sequencer: every primary alignment
 *      that overlaps the region (expanded by --expandRegionBy), duplicates included, each read put back in the
 *      orientation it was sequenced in, with no strand-bias correction or other changes. Regions deeper than
 *      --maxPerBaseCoverage are sub-sampled (by pair) to that depth, the same cap PathWeaver uses.
 *   2) cuts the region's reference sequence from the genome to trim contigs to
 *   3) hands the reads to an OtherAssemblerAdapter, which runs one assembler and returns its contigs and coverage
 *   4) re-orients and trims the contigs to the reference, drops trimmed contigs that share too few k-mers with the
 *      reference (--minRefKmerSimilarity, pieces from outside the region that the trim forced onto it), gives each a read
 *      count, and adds them to final/allFinal.fasta (region fully assembled) or partial/allPartial.fasta; with
 *      --wholeContigs they are only re-oriented, for circular genomes
 *   5) deletes the region's working directory (unless --keepTemporaryFiles), so a run leaves only the final tables
 *
 * There's nothing to keep from a PathWeaver run beforehand, the reads come from the BAM each time.
 *
 * runOtherAssemblerOnKmerSets() does the same for the k-mer sets of a unique k-mer extraction, using the same adapters.
 *
 */

#include <njhcpp/progutils.h>
#include <njhseq/common.h>
#include <njhseq/programUtils/seqSetUp.hpp>
#include <njhseq/objects/BioDataObject/GenomicRegion.hpp>
#include <njhseq/BamUtils.h>
#include <njhcpp/system.h>

namespace njhseq {

/**@brief Options for pulling a region's raw reads from a BAM
 *
 */
struct RawRegionReadsPars {
	uint32_t expandRegionBy_{150};          //!< reads overlapping the region expanded by this much on each side are taken
	double maxPerBaseCoverage_{2000};       //!< sub-sample a region deeper than this, the same default as PathWeaver
	uint64_t subSampleSeed_{0};             //!< seed for picking reads when sub-sampling, so runs are repeatable
	uint32_t insertSizeMinMapQuality_{20};  //!< pairs used to estimate the insert size need at least this mapping quality
	uint32_t insertSizeHardCutOff_{10000};  //!< and an insert size no larger than this
};

/**@brief A region's raw reads, written by extractRawReadsForRegion()
 *
 * Pairs are written to <prefix>_R1.fastq and <prefix>_R2.fastq, mates in the same order and each as it was sequenced
 * (so R2 is the reverse complement of the R1 strand, as from the sequencer). Reads whose mate wasn't found in the
 * region (mate maps elsewhere) and unpaired reads go to <prefix>.fastq. A path is empty when there were no reads of
 * that kind.
 */
struct RawRegionReads {
	bfs::path pairedR1_;
	bfs::path pairedR2_;
	bfs::path singlesFnp_;

	uint32_t pairs_{0};       //!< pairs written
	uint32_t singles_{0};     //!< unpaired reads and reads without their mate written
	uint32_t pairsInRegion_{0};    //!< pairs found before sub-sampling
	uint32_t singlesInRegion_{0};  //!< singles found before sub-sampling
	uint32_t duplicates_{0};  //!< reads written that are marked as duplicates (kept)

	double perBaseCoverage_{0};  //!< mean per base coverage over the (unexpanded) regions before sub-sampling
	double subSampleFrac_{1};    //!< fraction of reads kept, 1 when not sub-sampled
	double medianReadLength_{0};
	uint32_t insertSizeMedian_{0}; //!< median insert size of the region's pairs, 0 when there were no usable pairs
	double insertSizeSD_{0};

	[[nodiscard]] bool hasPairs() const { return pairs_ > 0; }
	[[nodiscard]] bool hasSingles() const { return singles_ > 0; }
	[[nodiscard]] uint32_t totalReads() const { return pairs_ + singles_; }
	[[nodiscard]] Json::Value toJson() const;
};

/**@brief Write the raw reads overlapping regions from a BAM, see RawRegionReads for what is written
 *
 * @param bReader an open, indexed BAM reader, its region gets changed
 * @param regions the regions (all from one region UID), the reads are taken from these expanded by pars.expandRegionBy_ and the coverage is computed over these unexpanded
 * @param outPrefix prefix for the output fastqs
 * @param pars the extraction options
 * @return the files written and counts
 */
RawRegionReads extractRawReadsForRegion(BamReader & bReader,
		const std::vector<GenomicRegion> & regions,
		const bfs::path & outPrefix,
		const RawRegionReadsPars & pars);

/**@brief What an adapter is given to assemble one region
 *
 */
struct AssemblerRegionInput {
	std::string regionUid_;
	std::string sample_;
	bfs::path workDir_;       //!< the region's working directory, holds the reads; the assembler should write in here, it's deleted afterwards
	RawRegionReads reads_;
	bfs::path refFnp_;          //!< fasta of the region's reference sequence(s), what contigs are trimmed to
	bfs::path expandedRefFnp_;  //!< the same expanded by --expandRegionBy on each side (the span the reads were taken from), for reference-guided tools
	uint32_t minRegionLen_{0};    //!< length of the shortest (unexpanded) region with this UID
	uint32_t minFinalLength_{0};  //!< contigs shorter than this after trimming are dropped
	double minRefKmerSimilarity_{0.40};  //!< trimmed contigs whose 7-mer similarity to the region's reference is below this are dropped
};

/**@brief One set of contigs from an assembler for a region
 *
 * Coverage is used to split the region's reads between its contigs. Give one of
 *   coverage_   : a per base / k-mer coverage per contig (most assemblers), reads are split in proportion to it
 *   readCounts_ : the number of reads per contig (MIRA), used directly as the count
 *   neither     : the assembler gives no coverage (Trinity, PRICE, PenguiN ...), every contig gets an equal share
 *
 * When contigs trim to the same sequence only the longest is kept, with its own coverage.
 */
struct AssembledContigs {
	std::vector<seqInfo> contigs_;
	std::vector<double> coverage_;
	std::vector<double> readCounts_;
	double minCoverage_{0};  //!< contigs with a coverage below this are dropped like short contigs (Velvet's --coverageCutOff)
	std::string error_;      //!< non-empty when this output failed for the region, the region is then marked as failed
};

/**@brief Runs one assembler on a region, one subclass per assembler
 *
 * run() is called from several threads at once (one region each) so it must not change the adapter.
 */
class OtherAssemblerAdapter {
public:
	virtual ~OtherAssemblerAdapter() = default;

	/**@brief name used in the default output directory and in logs, e.g. "megahit" */
	[[nodiscard]] virtual std::string name() const = 0;

	/**@brief Names of the outputs, one per AssembledContigs returned by run(); most assemblers have one.
	 * Velvet has two (VelvetOptimiser's and MetaVelvet's). */
	[[nodiscard]] virtual VecStr outputNames() const {
		return VecStr{name()};
	}

	/**@brief The output directory for output number outputIndex, outputIndex 0 is always the run's --dout */
	[[nodiscard]] virtual bfs::path outputDirectory(uint32_t outputIndex, const bfs::path & mainDirectory) const;

	/**@brief add the assembler's options */
	virtual void setOptions(seqSetUp & setUp) = 0;

	/**@brief throw if a program the assembler needs isn't available, called after the options are set */
	virtual void requirePrograms() const = 0;

	/**@brief Run the assembler on one region's reads
	 *
	 * @param input the region's reads and working directory
	 * @return one AssembledContigs per outputNames(), throws if the assembler fails
	 */
	[[nodiscard]] virtual std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const = 0;
};

/**@brief Run a command, throwing with the end of its log file if it fails
 *
 * @param cmd the command, it should redirect its output to logFnp
 * @param logFnp the command's log, its last lines are added to the error message on failure
 * @param funcName name to report in the error
 * @return the run output, for logging
 */
njh::sys::RunOutput runAssemblerCmdThrow(const std::string & cmd, const bfs::path & logFnp, const std::string & funcName);

/**@brief The last lines of a file, for error messages */
std::string fileTail(const bfs::path & fnp, uint32_t lines);

/**@brief Read a fasta or fastq of contigs, bases upper cased
 *
 * @param fnp the contigs
 * @param includeWhiteSpaceInName keep the full header (when coverage is in the comment) or only up to the first space
 * @return the contigs
 */
std::vector<seqInfo> readContigs(const bfs::path & fnp, bool includeWhiteSpaceInName = true);

/**@brief Break contigs at runs of Ns, pieces get -s<start>-e<end> added to their name (what the Velvet wrapper did)
 *
 * @param contigs the contigs
 * @param coverage per contig coverage, the pieces get their contig's coverage, can be empty
 * @return the pieces and their coverage
 */
std::pair<std::vector<seqInfo>, std::vector<double>> breakUpContigsOnNs(const std::vector<seqInfo> & contigs, const std::vector<double> & coverage);

/**@brief The shared main for every run<Assembler>OnPathWeaverRegions command
 *
 * @param inputCommands the command line
 * @param adapter the assembler to run
 * @return 0 on success
 */
int runOtherAssemblerOnRegions(const njh::progutils::CmdArgs & inputCommands, OtherAssemblerAdapter & adapter);

/**@brief The shared main for every run<Assembler>OnUniqueKmerExtraction command
 *
 * The same as runOtherAssemblerOnRegions() but each unit is a k-mer set of a sample's
 * elucidator extractByCountingUniqKmersFromSets output instead of a BED region:
 *   1) the set's reads are taken from the extraction (by default the --writeOriginalOrientation reads, as sequenced),
 *      sub-sampled to --maxPerBaseCoverage over the set's regions
 *   2) the set's regions (the BED the k-mer set was built from, --setRegions) are cut from the genome
 *   3) the adapter assembles the reads
 *   4) the contigs are re-oriented to the regions; a set built from one region (a single gene) has them trimmed to it,
 *      as a region's are, a set built from several (a gene family) has them kept whole (--trimSets/--noTrimSets change this)
 *   5) results go to final/ and partial/ in the same form as runOtherAssemblerOnRegions(), the set's name as the region name
 *
 * @param inputCommands the command line
 * @param adapter the assembler to run
 * @return 0 on success
 */
int runOtherAssemblerOnKmerSets(const njh::progutils::CmdArgs & inputCommands, OtherAssemblerAdapter & adapter);

}  // namespace njhseq
