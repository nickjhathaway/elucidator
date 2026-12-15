/*
 * otherAssemblersRegionDriver.cpp
 *
 * See otherAssemblersRegionDriver.hpp
 */

#include "otherAssemblersRegionDriver.hpp"
#include "otherAssemblersUtils.hpp"

#include <njhseq/objects/seqObjects/seqKmers.h>
#include <njhseq/readVectorManipulation/readVectorHelpers/readVecTrimmer.hpp>
#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <TwoBit.h>

#include <fcntl.h>
#include <unistd.h>

#include <atomic>
#include <chrono>
#include <random>
#include <thread>
#include <unordered_set>

namespace njhseq {

Json::Value RawRegionReads::toJson() const{
	Json::Value ret;
	ret["class"] = njh::json::toJson(njh::getTypeName(*this));
	ret["pairedR1_"] = njh::json::toJson(pairedR1_);
	ret["pairedR2_"] = njh::json::toJson(pairedR2_);
	ret["singlesFnp_"] = njh::json::toJson(singlesFnp_);
	ret["pairs_"] = njh::json::toJson(pairs_);
	ret["singles_"] = njh::json::toJson(singles_);
	ret["pairsInRegion_"] = njh::json::toJson(pairsInRegion_);
	ret["singlesInRegion_"] = njh::json::toJson(singlesInRegion_);
	ret["duplicates_"] = njh::json::toJson(duplicates_);
	ret["perBaseCoverage_"] = njh::json::toJson(perBaseCoverage_);
	ret["subSampleFrac_"] = njh::json::toJson(subSampleFrac_);
	ret["medianReadLength_"] = njh::json::toJson(medianReadLength_);
	ret["insertSizeMedian_"] = njh::json::toJson(insertSizeMedian_);
	ret["insertSizeSD_"] = njh::json::toJson(insertSizeSD_);
	return ret;
}

RawRegionReads extractRawReadsForRegion(BamReader & bReader,
		const std::vector<GenomicRegion> & regions,
		const bfs::path & outPrefix,
		const RawRegionReadsPars & pars){
	RawRegionReads ret;
	//gather every primary record overlapping the expanded regions (unmapped mates placed next to their mate come with them),
	//each read once even if the regions overlap, and the coverage over the unexpanded regions
	std::vector<BamAlignment> alns;
	std::unordered_set<std::string> seen;
	uint64_t bases = 0;
	uint64_t lenSum = 0;
	for(const auto & region : regions){
		lenSum += region.getLen();
		GenomicRegion expanded = region;
		expanded.start_ = region.start_ > pars.expandRegionBy_ ? region.start_ - pars.expandRegionBy_ : 0;
		expanded.end_ = region.end_ + pars.expandRegionBy_;
		setBamFileRegionThrow(bReader, expanded);
		BamAlignment aln;
		while(bReader.GetNextAlignment(aln)){
			if(!aln.IsPrimaryAlignment() || aln.QueryBases.empty()){
				continue;
			}
			if(aln.IsMapped()){
				const auto alnEnd = aln.GetEndPosition();
				const auto overlapStart = std::max<uint64_t>(aln.Position, region.start_);
				const auto overlapEnd = std::min<uint64_t>(alnEnd, region.end_);
				if(overlapEnd > overlapStart){
					bases += overlapEnd - overlapStart;
				}
			}
			std::string key = aln.Name;
			if(aln.IsPaired()){
				key += aln.IsFirstMate() ? "/1" : "/2";
			}
			if(seen.emplace(key).second){
				alns.emplace_back(aln);
			}
		}
	}
	ret.perBaseCoverage_ = lenSum > 0 ? static_cast<double>(bases) / static_cast<double>(lenSum) : 0;

	//pair up the mates, a mate that wasn't found in the region (maps elsewhere) makes its read a single
	std::vector<std::pair<size_t, size_t>> pairs; //first mate, second mate
	std::vector<size_t> singles;
	{
		std::unordered_map<std::string, size_t> waitingForMate;
		for(size_t pos = 0; pos < alns.size(); ++pos){
			const auto & aln = alns[pos];
			if(!aln.IsPaired()){
				singles.emplace_back(pos);
				continue;
			}
			auto search = waitingForMate.find(aln.Name);
			if(waitingForMate.end() == search){
				waitingForMate.emplace(aln.Name, pos);
			}else{
				if(aln.IsFirstMate()){
					pairs.emplace_back(pos, search->second);
				}else{
					pairs.emplace_back(search->second, pos);
				}
				waitingForMate.erase(search);
			}
		}
		std::vector<size_t> withoutMate;
		withoutMate.reserve(waitingForMate.size());
		for(const auto & waiting : waitingForMate){
			withoutMate.emplace_back(waiting.second);
		}
		//keep the BAM's order so runs are repeatable
		njh::sort(withoutMate);
		addOtherVec(singles, withoutMate);
		njh::sort(singles);
	}
	ret.pairsInRegion_ = pairs.size();
	ret.singlesInRegion_ = singles.size();

	//insert size from the pairs that map facing each other on the same chromosome
	{
		std::vector<uint32_t> insertSizes;
		for(const auto & pair : pairs){
			const auto & aln = alns[pair.first];
			const auto & mate = alns[pair.second];
			if(aln.IsMapped() && mate.IsMapped() && aln.RefID == mate.RefID &&
				 aln.IsReverseStrand() != mate.IsReverseStrand() &&
				 aln.MapQuality >= pars.insertSizeMinMapQuality_ && mate.MapQuality >= pars.insertSizeMinMapQuality_){
				const auto insertSize = static_cast<uint32_t>(std::abs(aln.InsertSize));
				if(insertSize > 0 && insertSize <= pars.insertSizeHardCutOff_){
					insertSizes.emplace_back(insertSize);
				}
			}
		}
		if(!insertSizes.empty()){
			ret.insertSizeMedian_ = static_cast<uint32_t>(vectorMedianRef(insertSizes));
			ret.insertSizeSD_ = vectorStandardDeviationPop(insertSizes);
		}
	}

	//sub-sample deep regions to pars.maxPerBaseCoverage_, a pair is kept or dropped together
	if(pars.maxPerBaseCoverage_ > 0 && ret.perBaseCoverage_ > pars.maxPerBaseCoverage_){
		ret.subSampleFrac_ = pars.maxPerBaseCoverage_ / ret.perBaseCoverage_;
	}
	std::mt19937_64 gen(pars.subSampleSeed_);
	std::uniform_real_distribution<double> dist(0.0, 1.0);
	auto keep = [&ret, &gen, &dist](){
		if(ret.subSampleFrac_ >= 1){
			return true;
		}
		return dist(gen) < ret.subSampleFrac_;
	};

	std::vector<uint32_t> readLens;
	{
		const bfs::path r1Fnp = njh::files::make_path(outPrefix.string() + "_R1.fastq");
		const bfs::path r2Fnp = njh::files::make_path(outPrefix.string() + "_R2.fastq");
		const bfs::path singlesFnp = njh::files::make_path(outPrefix.string() + ".fastq");
		//the writers only make their file on the first write, and are closed at the end of this scope
		SeqOutput r1Writer(SeqIOOptions::genFastqOut(r1Fnp));
		SeqOutput r2Writer(SeqIOOptions::genFastqOut(r2Fnp));
		SeqOutput singlesWriter(SeqIOOptions::genFastqOut(singlesFnp));
		for(const auto & pair : pairs){
			if(!keep()){
				continue;
			}
			//bamAlnToSeqInfo puts each read back the way it was sequenced
			const auto & aln = alns[pair.first];
			const auto & mate = alns[pair.second];
			r1Writer.openWrite(bamAlnToSeqInfo(aln));
			r2Writer.openWrite(bamAlnToSeqInfo(mate));
			readLens.emplace_back(aln.QueryBases.size());
			readLens.emplace_back(mate.QueryBases.size());
			if(aln.IsDuplicate()){
				++ret.duplicates_;
			}
			if(mate.IsDuplicate()){
				++ret.duplicates_;
			}
			++ret.pairs_;
		}
		for(const auto & single : singles){
			if(!keep()){
				continue;
			}
			const auto & aln = alns[single];
			singlesWriter.openWrite(bamAlnToSeqInfo(aln));
			readLens.emplace_back(aln.QueryBases.size());
			if(aln.IsDuplicate()){
				++ret.duplicates_;
			}
			++ret.singles_;
		}
		r1Writer.closeOut();
		r2Writer.closeOut();
		singlesWriter.closeOut();
		if(ret.pairs_ > 0){
			ret.pairedR1_ = r1Fnp;
			ret.pairedR2_ = r2Fnp;
		}
		if(ret.singles_ > 0){
			ret.singlesFnp_ = singlesFnp;
		}
	}
	if(!readLens.empty()){
		ret.medianReadLength_ = vectorMedianRef(readLens);
	}
	return ret;
}

std::string fileTail(const bfs::path & fnp, uint32_t lines){
	if(!bfs::exists(fnp)){
		return "";
	}
	std::deque<std::string> last;
	InputStream in{InOptions(fnp)};
	std::string line;
	while(njh::files::crossPlatGetline(in, line)){
		last.emplace_back(line);
		if(last.size() > lines){
			last.pop_front();
		}
	}
	return njh::conToStr(last, "\n");
}

njh::sys::RunOutput runAssemblerCmdThrow(const std::string & cmd, const bfs::path & logFnp, const std::string & funcName){
	auto runOutput = njh::sys::run({cmd});
	if(!runOutput.success_){
		std::stringstream ss;
		ss << funcName << ", error in running: " << cmd << "\n";
		if(!runOutput.stdErr_.empty()){
			ss << runOutput.stdErr_ << "\n";
		}
		auto tail = fileTail(logFnp, 20);
		if(!tail.empty()){
			ss << "end of " << logFnp << ":\n" << tail << "\n";
		}
		throw std::runtime_error{ss.str()};
	}
	return runOutput;
}

std::vector<seqInfo> readContigs(const bfs::path & fnp, bool includeWhiteSpaceInName){
	if(!bfs::exists(fnp)){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << fnp << " doesn't exist, the assembler made no contigs" << "\n";
		throw std::runtime_error{ss.str()};
	}
	if(bfs::is_empty(fnp)){
		// the assembler ran but wrote no contigs (e.g. none passed its minimum length)
		return {};
	}
	auto opts = njh::endsWith(fnp.string(), ".fastq") || njh::endsWith(fnp.string(), ".fq") ?
			SeqIOOptions::genFastqIn(fnp) : SeqIOOptions::genFastaIn(fnp);
	opts.includeWhiteSpaceInName_ = includeWhiteSpaceInName;
	opts.lowerCaseBases_ = "upper";
	SeqInput reader(opts);
	return reader.readAllReads<seqInfo>();
}

std::pair<std::vector<seqInfo>, std::vector<double>> breakUpContigsOnNs(const std::vector<seqInfo> & contigs, const std::vector<double> & coverage){
	std::pair<std::vector<seqInfo>, std::vector<double>> ret;
	std::regex pat{"N+"};
	for(size_t pos = 0; pos < contigs.size(); ++pos){
		const auto & seq = contigs[pos];
		auto pieces = readVecTrimmer::breakUpSeqOnPat(seq, pat);
		for(auto & piece : pieces){
			if(0 != piece.start_ && len(seq) != piece.end_){
				piece.seqBase_.name_.append(njh::pasteAsStr("-s", piece.start_, "-e", piece.end_));
			}
			ret.first.emplace_back(piece.seqBase_);
			if(!coverage.empty()){
				ret.second.emplace_back(coverage.at(pos));
			}
		}
	}
	return ret;
}

bfs::path OtherAssemblerAdapter::outputDirectory(uint32_t outputIndex, const bfs::path & mainDirectory) const{
	if(0 == outputIndex){
		return mainDirectory;
	}
	auto names = outputNames();
	std::string dirStr = mainDirectory.string();
	while(dirStr.size() > 1 && '/' == dirStr.back()){
		dirStr.pop_back();
	}
	return njh::pasteAsStr(dirStr, "_", names.at(outputIndex));
}

namespace {

/**@brief what happened to one contig piece, for final/contigsInfo.tab.txt */
struct ContigInfoRow {
	std::string contig_;
	std::string assemblerName_;
	uint32_t length_{0};
	uint32_t trimmedLength_{0};
	double coverage_{0};
	double count_{0};
	bool trimStatus_{false};
	double refKmerSimilarity_{0};
	bool passedCutOffs_{false};
};

/**@brief the 7-mer similarity (kmerInfo::compareKmers) of a trimmed contig to the closest of the region's references, either strand */
double refKmerSimilarity(const seqInfo & seq, const RefSeqsWithKmers & refSeqs){
	const uint32_t kLen = refSeqs.refSeqsKmerInfos_.front().kLen_;
	if(len(seq) < kLen){
		return 0;
	}
	kmerInfo seqKInfo(seq.seq_, kLen, false);
	double best = 0;
	for(size_t refPos = 0; refPos < refSeqs.refSeqsKmerInfos_.size(); ++refPos){
		best = std::max(best, refSeqs.refSeqsKmerInfos_[refPos].compareKmers(seqKInfo).second);
		best = std::max(best, refSeqs.revComp_refSeqsKInfos_[refPos].compareKmers(seqKInfo).second);
	}
	return best;
}

struct ProcessedContigs {
	std::vector<seqInfo> aboveCutOff_; //!< trimmed contigs that passed the length and coverage cut offs, named with their meta data and count
	bool allPassTrim_{true};           //!< every contig above the cut offs spanned the region
	uint32_t uniqHaps_{0};
	std::vector<ContigInfoRow> rows_;
};

/**@brief re-orient and trim an assembler's contigs to the region's reference and give each a read count
 *
 * The same steps runMegahitOnPathWeaverRegions did, so every assembler's contigs are handled alike. Contigs are
 * renamed ctg<n> while being processed (so their coverage can be found again after re-orienting and trimming) and get
 * their assembler name back in the meta data.
 *
 * @param trimToRef trim each contig to the reference; when false (a gene family, whose members in other strains differ
 * too much from the references to trim to, or a circular genome, which an assembler can start anywhere) contigs are only
 * re-oriented, kept whole and marked as not trimmed
 */
ProcessedContigs processContigs(const AssembledContigs & assembled,
		const RefSeqsWithKmers & refSeqs,
		const AssemblerRegionInput & input,
		uint32_t reOrientingKmerLength,
		bool trimToRef = true){
	ProcessedContigs ret;
	const auto & contigs = assembled.contigs_;
	if(!assembled.coverage_.empty() && assembled.coverage_.size() != contigs.size()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error coverage size " << assembled.coverage_.size() << " doesn't match contigs size " << contigs.size() << "\n";
		throw std::runtime_error{ss.str()};
	}
	if(!assembled.readCounts_.empty() && assembled.readCounts_.size() != contigs.size()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error read counts size " << assembled.readCounts_.size() << " doesn't match contigs size " << contigs.size() << "\n";
		throw std::runtime_error{ss.str()};
	}
	VecStr assemblerNames;
	std::vector<std::shared_ptr<seqWithKmerInfo>> contigsKmerReads;
	contigsKmerReads.reserve(contigs.size());
	for(size_t pos = 0; pos < contigs.size(); ++pos){
		auto seq = contigs[pos];
		//the assembler's name for the contig, up to the first space, without characters that would confuse the meta data
		auto assemblerName = seq.name_.substr(0, seq.name_.find_first_of(" \t"));
		for(auto & c : assemblerName){
			if('[' == c || ']' == c || ';' == c || '=' == c || ':' == c){
				c = '_';
			}
		}
		assemblerNames.emplace_back(assemblerName);
		seq.name_ = njh::pasteAsStr("ctg", pos);
		contigsKmerReads.emplace_back(std::make_shared<seqWithKmerInfo>(seq));
	}
	auto contigIndex = [](const std::string & name){
		std::smatch match;
		static const std::regex pat{R"(^ctg(\d+).*)"};
		if(!std::regex_match(name, match, pat)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error couldn't get contig number from " << name << "\n";
			throw std::runtime_error{ss.str()};
		}
		return njh::StrToNumConverter::stoToNum<size_t>(match[1]);
	};
	// assemblers that report no coverage get the same placeholder the old wrappers wrote (10), so
	// every contig carries estimatedPerBaseCoverage, which runProcessClustersOnRecon reads as its count field,
	// and the contigs of a region are weighted equally
	constexpr double noCoverageDefault = 10;
	auto coverageFor = [&assembled](size_t pos) -> double {
		return assembled.coverage_.empty() ? noCoverageDefault : assembled.coverage_[pos];
	};

	allSetKmers(contigsKmerReads, reOrientingKmerLength, true);
	//put each contig in the reference's orientation
	for(const auto & seqKmer : contigsKmerReads) {
		uint32_t forwardWinners = 0;
		uint32_t revWinners = 0;
		for (const auto & refSeq : refSeqs.refKmerReads_) {
			auto forDist = refSeq->compareKmers(*seqKmer);
			auto revDist = refSeq->compareKmersRevComp(*seqKmer);
			if (forDist.first < revDist.first) {
				++revWinners;
			} else {
				++forwardWinners;
			}
		}
		if (revWinners > forwardWinners) {
			seqKmer->seqBase_.reverseComplementRead(true, true);
		}
	}
	//longest first, so when two contigs trim to the same sequence the longer one is kept
	njh::sort(contigsKmerReads, [](const std::shared_ptr<seqWithKmerInfo> & seq1, const std::shared_ptr<seqWithKmerInfo> & seq2){
		return len(seq1->seqBase_) > len(seq2->seqBase_);
	});

	//only needed for trimming, its memory grows with the square of the length (about 19 GB at 34 kb)
	std::unique_ptr<aligner> alignerObj;
	if(trimToRef){
		uint64_t maxLen = 0;
		readVec::getMaxLength(refSeqs.refSeqs_, maxLen);
		readVec::getMaxLength(contigsKmerReads, maxLen);
		alignerObj = std::make_unique<aligner>(maxLen, gapScoringParameters(5,1,0,0,0,0), substituteMatrix(2,-2), false);
	}
	std::vector<std::shared_ptr<seqWithKmerInfo>> finalSeqs;
	std::vector<double> finalSeqsRefKmerSimilarity;
	std::unordered_map<std::string, uint32_t> finalSeqCounts;
	for(const auto & seq : contigsKmerReads){
		std::vector<seqInfo> trimmed;
		if(trimToRef){
			trimmed = readVecTrimmer::trimSeqToRefByGlobalAlnBestNoOverlapIncludeRevComp(seq, refSeqs.refSeqs_, refSeqs.revComp_refSeqs_, refSeqs.refSeqsKmerInfos_, refSeqs.revComp_refSeqsKInfos_, *alignerObj, false);
		}else{
			trimmed.emplace_back(seq->seqBase_);
			trimmed.back().on_ = false;
		}
		for(auto & trimmedSeq : trimmed){
			//the trim aligns every contig end to end to the reference with free end gaps, so a contig from outside the
			//region still comes back trimmed to the region's length; drop those, they share few k-mers with the reference
			const double similarity = refKmerSimilarity(trimmedSeq, refSeqs);
			if(similarity < input.minRefKmerSimilarity_){
				const auto pos = contigIndex(trimmedSeq.name_);
				ContigInfoRow row;
				row.contig_ = trimmedSeq.name_;
				row.assemblerName_ = assemblerNames[pos];
				row.length_ = len(contigs[pos]);
				row.trimmedLength_ = len(trimmedSeq);
				row.coverage_ = coverageFor(pos);
				row.trimStatus_ = trimmedSeq.on_;
				row.refKmerSimilarity_ = similarity;
				row.passedCutOffs_ = false;
				ret.rows_.emplace_back(row);
				continue;
			}
			bool found = false;
			for(const auto & finalSeq : finalSeqs){
				if(finalSeq->seqBase_.seq_ == trimmedSeq.seq_){
					found = true;
					break;
				}
			}
			if(!found){
				finalSeqs.emplace_back(std::make_shared<seqWithKmerInfo>(trimmedSeq, 7, false));
				finalSeqsRefKmerSimilarity.emplace_back(similarity);
				++finalSeqCounts[trimmedSeq.name_];
			}
		}
	}

	const double totalReads = input.reads_.totalReads();
	auto finalCoverage = [&](const std::shared_ptr<seqWithKmerInfo> & seq) -> double {
		return coverageFor(contigIndex(seq->seqBase_.name_));
	};
	double totalCoverage = 0;
	for(const auto & seq : finalSeqs){
		totalCoverage += finalCoverage(seq);
	}
	std::unordered_map<std::string, uint32_t> finalSeqCountsWritten;
	for(size_t finalPos = 0; finalPos < finalSeqs.size(); ++finalPos){
		auto & seq = finalSeqs[finalPos];
		const auto pos = contigIndex(seq->seqBase_.name_);
		const double coverage = finalCoverage(seq);
		ContigInfoRow row;
		row.contig_ = seq->seqBase_.name_;
		row.assemblerName_ = assemblerNames[pos];
		row.length_ = len(contigs[pos]);
		row.trimmedLength_ = len(seq->seqBase_);
		row.coverage_ = coverage;
		row.trimStatus_ = seq->seqBase_.on_;
		row.refKmerSimilarity_ = finalSeqsRefKmerSimilarity[finalPos];

		MetaDataInName seqMeta;
		seqMeta.addMeta("assemblerName", assemblerNames[pos]);
		seqMeta.addMeta("trimmedLength", len(seq->seqBase_));
		seqMeta.addMeta("estimatedPerBaseCoverage", coverage);
		if(!assembled.readCounts_.empty()){
			seqMeta.addMeta("assemblerReadCount", assembled.readCounts_[pos]);
		}
		seqMeta.addMeta("trimStatus", seq->seqBase_.on_);
		seqMeta.addMeta("regionUID", input.regionUid_);
		seqMeta.addMeta("sample", input.sample_);
		if(finalSeqCounts[seq->seqBase_.name_] > 1){
			seqMeta.addMeta("seqTrimmedCount", finalSeqCountsWritten[seq->seqBase_.name_]);
			++finalSeqCountsWritten[seq->seqBase_.name_];
		}
		seqMeta.resetMetaInName(seq->seqBase_.name_);
		if(!assembled.readCounts_.empty()){
			seq->seqBase_.cnt_ = assembled.readCounts_[pos];
		}else{
			seq->seqBase_.cnt_ = totalCoverage > 0 ? (coverage / totalCoverage) * totalReads : 0;
		}
		seq->seqBase_.name_ += njh::pasteAsStr("_t", seq->seqBase_.cnt_);
		row.count_ = seq->seqBase_.cnt_;

		const bool belowCutOff = len(seq->seqBase_) < input.minFinalLength_ ||
				(assembled.minCoverage_ > 0 && !assembled.coverage_.empty() && coverage < assembled.minCoverage_);
		row.passedCutOffs_ = !belowCutOff;
		if(!belowCutOff){
			if(seq->seqBase_.on_){
				++ret.uniqHaps_;
			}else{
				ret.allPassTrim_ = false;
			}
			ret.aboveCutOff_.emplace_back(seq->seqBase_);
		}
		ret.rows_.emplace_back(row);
	}
	return ret;
}

struct RegionResult {
	bool success_{false};
	uint32_t uniqHaps_{0};
};

/**@brief one output of the assembler (most have one, Velvet has two) and everything written for it */
struct OutputSet {
	std::string name_;
	bfs::path dir_;
	bfs::path finalDir_;
	bfs::path partialDir_;
	std::unique_ptr<SeqOutput> finalWriter_;
	std::unique_ptr<SeqOutput> partialWriter_;
	std::unique_ptr<OutputStream> contigsInfo_;
	std::mutex mut_;
	std::unordered_map<std::string, RegionResult> results_;
	std::map<std::string, std::string> errors_;

	void addError(const std::string & regionUid, const std::string & message){
		std::lock_guard<std::mutex> lock(mut_);
		auto & err = errors_[regionUid];
		if(!err.empty()){
			err += " | ";
		}
		err += message;
	}
};

/**@brief Ask the system to drop its cached copy of a file so the next read comes from the disk or server */
void dropCachedFile(const bfs::path & fnp){
#if defined(__linux__)
	const int fd = ::open(fnp.c_str(), O_RDONLY | O_CLOEXEC);
	if(fd >= 0){
		::posix_fadvise(fd, 0, 0, POSIX_FADV_DONTNEED);
		::close(fd);
	}
#else
	(void) fnp;
#endif
}

/**@brief error messages go in a one line per region table, so keep them on one line */
std::string oneLine(std::string message){
	for(auto & c : message){
		if('\n' == c || '\t' == c || '\r' == c){
			c = ' ';
		}
	}
	return message;
}

/**@brief one OutputSet per adapter output, with final/ and partial/ made and their files opened; the first output
 * is mainDirectory itself, the others are made (replaced if overWriteDir) next to it */
std::vector<std::unique_ptr<OutputSet>> makeOutputSets(const OtherAssemblerAdapter & adapter, const bfs::path & mainDirectory, bool overWriteDir){
	const auto outputNames = adapter.outputNames();
	std::vector<std::unique_ptr<OutputSet>> outputs;
	for(uint32_t outPos = 0; outPos < outputNames.size(); ++outPos){
		auto out = std::make_unique<OutputSet>();
		out->name_ = outputNames[outPos];
		out->dir_ = adapter.outputDirectory(outPos, mainDirectory);
		if(outPos > 0){
			if(bfs::exists(out->dir_)){
				if(!overWriteDir){
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << ", error " << out->dir_ << " already exists, use --overWriteDir to overwrite" << "\n";
					throw std::runtime_error{ss.str()};
				}
				auto removal = njh::files::rmDirForceRetry(out->dir_);
				if(!removal.removed_){
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << ", error couldn't remove " << out->dir_ << ", " << njh::conToStr(removal.failures_, " | ") << "\n";
					throw std::runtime_error{ss.str()};
				}
			}
			njh::files::makeDirP(njh::files::MkdirPar(out->dir_));
		}
		out->finalDir_ = njh::files::makeDir(out->dir_, njh::files::MkdirPar("final"));
		out->partialDir_ = njh::files::makeDir(out->dir_, njh::files::MkdirPar("partial"));
		out->finalWriter_ = std::make_unique<SeqOutput>(SeqIOOptions::genFastaOut(njh::files::make_path(out->finalDir_, "allFinal.fasta")));
		out->partialWriter_ = std::make_unique<SeqOutput>(SeqIOOptions::genFastaOut(njh::files::make_path(out->partialDir_, "allPartial.fasta")));
		out->finalWriter_->openOut();
		out->partialWriter_->openOut();
		out->contigsInfo_ = std::make_unique<OutputStream>(njh::files::make_path(out->finalDir_, "contigsInfo.tab.txt"));
		(*out->contigsInfo_) << "regionUID\tsample\tcontig\tassemblerName\tlength\ttrimmedLength\tcoverage\tcount\ttrimStatus\trefKmerSimilarity\tpassedCutOffs" << std::endl;
		outputs.emplace_back(std::move(out));
	}
	return outputs;
}

/**@brief write a region's processed contigs to final/ (success) or partial/ and its rows to contigsInfo.tab.txt */
void recordProcessed(OutputSet & out, const std::string & regionUid, const std::string & sample,
		const ProcessedContigs & processed, bool success, uint32_t uniqHaps){
	std::lock_guard<std::mutex> lock(out.mut_);
	if(success){
		out.finalWriter_->write(processed.aboveCutOff_);
	}else{
		out.partialWriter_->write(processed.aboveCutOff_);
	}
	out.results_[regionUid] = RegionResult{success, success ? uniqHaps : 0};
	for(const auto & row : processed.rows_){
		(*out.contigsInfo_) << regionUid
				<< "\t" << sample
				<< "\t" << row.contig_
				<< "\t" << row.assemblerName_
				<< "\t" << row.length_
				<< "\t" << row.trimmedLength_
				<< "\t" << row.coverage_
				<< "\t" << row.count_
				<< "\t" << njh::boolToStr(row.trimStatus_)
				<< "\t" << row.refKmerSimilarity_
				<< "\t" << njh::boolToStr(row.passedCutOffs_) << "\n";
	}
}

/**@brief close an output's fasta files and write its final/basicInfoPerRegion.tab.txt (one line per region of each
 * region UID), final/coiCounts.tab.txt and final/exceptionsMessages.tab.txt */
void finishOutputSet(OutputSet & out, const std::string & sample,
		const std::set<std::string> & regionNames,
		const std::unordered_map<std::string, std::vector<GenomicRegion>> & regionsByUid,
		const std::unordered_map<std::string, RawRegionReads> & readsByUid){
	uint32_t maxExtraFields = 0;
	for(const auto & regions : regionsByUid){
		for(const auto & p : regions.second){
			maxExtraFields = std::max<uint32_t>(maxExtraFields, p.genBedRecordCore().extraFields_.size());
		}
	}
	out.finalWriter_->closeOut();
	out.partialWriter_->closeOut();
	out.contigsInfo_->flush();
	out.contigsInfo_.reset();

	OutputStream basicInfo(njh::files::make_path(out.finalDir_, "basicInfoPerRegion.tab.txt"));
	basicInfo << "#chrom\tstart\tend\tname\tlength\tstrand\tsuccess\tuniqHaps\treadTotal\treadTotalUsed\ttotalPairedReads\tsample"
						<< "\treadsInRegion\tperBaseCoverage\tsubSampleFrac\tduplicatesKept\tinsertSize";
	for(uint32_t t = 0; t < maxExtraFields; ++t){
		basicInfo << "\textraField" << t;
	}
	basicInfo << "\n";
	std::map<uint32_t, uint32_t> coiCounts;
	for(const auto & regionUid : regionNames){
		RegionResult result;
		if(njh::in(regionUid, out.results_)){
			result = out.results_[regionUid];
		}
		++coiCounts[result.uniqHaps_];
		RawRegionReads reads;
		if(njh::in(regionUid, readsByUid)){
			reads = readsByUid.at(regionUid);
		}
		for(const auto & region : njh::mapAt(regionsByUid, regionUid)){
			auto bedOut = region.genBedRecordCore();
			basicInfo << bedOut.toDelimStr()
								<< "\t" << njh::boolToStr(result.success_)
								<< "\t" << result.uniqHaps_
								<< "\t" << reads.totalReads()
								<< "\t" << reads.totalReads()
								<< "\t" << reads.pairs_
								<< "\t" << sample
								<< "\t" << reads.pairsInRegion_ + reads.singlesInRegion_
								<< "\t" << reads.perBaseCoverage_
								<< "\t" << reads.subSampleFrac_
								<< "\t" << reads.duplicates_
								<< "\t" << reads.insertSizeMedian_;
			for(const auto & extra : bedOut.extraFields_){
				basicInfo << "\t" << extra;
			}
			basicInfo << "\n";
		}
	}
	OutputStream coiOut(njh::files::make_path(out.finalDir_, "coiCounts.tab.txt"));
	coiOut << "coi\tcount" << std::endl;
	for(const auto & count : coiCounts){
		coiOut << count.first << "\t" << count.second << std::endl;
	}
	OutputStream exceptionsOut(njh::files::make_path(out.finalDir_, "exceptionsMessages.tab.txt"));
	exceptionsOut << "regionUID\tmessage" << std::endl;
	for(const auto & err : out.errors_){
		exceptionsOut << err.first << "\t" << err.second << std::endl;
	}
}

} // namespace

int runOtherAssemblerOnRegions(const njh::progutils::CmdArgs & inputCommands, OtherAssemblerAdapter & adapter){
	bfs::path bedFile = "";
	bfs::path bamFnp = "";
	bfs::path twoBitFnp = "";
	std::string sample;
	RawRegionReadsPars readPars;
	uint32_t reOrientingKmerLength = 9;
	uint32_t minFinalLength = 40;
	double minRefKmerSimilarity = 0.40;
	uint32_t numThreads = 1;
	bool keepTemporaryFiles = false;
	bool wholeContigs = false;
	uint32_t bamReadRetries = 3;
	uint32_t bamReadRetryWait = 5;

	seqSetUp setUp(inputCommands);
	setUp.processDebug();
	setUp.processVerbose();
	setUp.description_ = njh::pasteAsStr("Run ", adapter.name(), " on each region's reads taken straight from a sample's BAM "
			"(duplicates kept, reads as sequenced, no correction), trim the contigs to the region and write them in the form PathWeaver's results are in, so they can be compared");
	setUp.setOption(bedFile, "--bed", "The regions to assemble", true);
	setUp.setOption(bamFnp, "--bam", "The sample's indexed BAM, each region's reads are taken from here", true);
	setUp.setOption(twoBitFnp, "--genomeTwoBit,--twobitFnp", "The genome's 2bit file, the regions' sequence is cut from it to trim contigs to", true);
	setUp.setOption(sample, "--sample", "sample name", true);
	setUp.setOption(numThreads, "--numThreads", "number of regions to run at once");
	setUp.setOption(readPars.expandRegionBy_, "--expandRegionBy", "Take reads overlapping each region expanded by this much on each side");
	setUp.setOption(readPars.maxPerBaseCoverage_, "--maxPerBaseCoverage", "Sub-sample a region (by pair) when its per base coverage is above this, the same cap PathWeaver uses; 0 to never sub-sample");
	setUp.setOption(readPars.subSampleSeed_, "--subSampleSeed", "Seed for picking the reads when sub-sampling");
	setUp.setOption(minFinalLength, "--minFinalLength", "min Final Length, trimmed contigs shorter than this are dropped");
	setUp.setOption(minRefKmerSimilarity, "--minRefKmerSimilarity", "trimmed contigs whose 7-mer similarity to the region's reference is below this are dropped, they're from outside the region; 0 keeps every contig");
	setUp.setOption(wholeContigs, "--wholeContigs", "Don't trim contigs to the region, only re-orient them; for regions that are a whole circular genome, which an assembler can start anywhere. "
			"Every contig has trimStatus=false, and a region succeeds (goes to final/) when it has any contig");
	setUp.setOption(reOrientingKmerLength, "--reOrientingKmerLength", "re-orienting K-mer Length");
	setUp.setOption(keepTemporaryFiles, "--keepTemporaryFiles", "Keep each region's reads and assembler output, by default they're deleted once the region is done");
	setUp.setOption(bamReadRetries, "--bamReadRetries", "Times to reopen the bam and try a region again after failing to read from the bam");
	setUp.setOption(bamReadRetryWait, "--bamReadRetryWait", "Seconds to wait before the first of the --bamReadRetries, doubles with each retry");
	adapter.setOptions(setUp);
	setUp.processDirectoryOutputName(njh::pasteAsStr(sample, "_", adapter.name(), "_TODAY"), true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);
	adapter.requirePrograms();
	checkBamFilesForIndexesAndAbilityToOpen(std::vector<bfs::path>{bamFnp});

	auto inputRegions = gatherRegions(bedFile.string(), "", setUp.pars_.verbose_);
	sortGRegionsByStart(inputRegions);
	std::unordered_map<std::string, std::vector<GenomicRegion>> regionsByUid;
	std::set<std::string> regionNames;
	for(const auto & reg : inputRegions){
		regionNames.emplace(reg.uid_);
		regionsByUid[reg.uid_].emplace_back(reg);
	}
	njh::concurrent::LockableQueue<std::string> regionsQueue(regionNames);

	//one set of final files per output
	auto outputs = makeOutputSets(adapter, setUp.pars_.directoryName_, setUp.pars_.overWriteDir_);

	std::unordered_map<std::string, RawRegionReads> readsByUid;
	std::mutex readsByUidMut;
	//chromosome lengths, to keep the expanded reference within its chromosome
	const auto chromLens = TwoBit::TwoBitFile(twoBitFnp).getSeqLens();

	std::atomic<uint32_t> bamReadFailures{0};

	std::function<void()> runOnRegions = [&](){
		BamReader bReader;
		bReader.Open(bamFnp.string());
		checkBamOpenThrow(bReader, bamFnp);
		loadBamIndexThrow(bReader, __PRETTY_FUNCTION__);
		TwoBit::TwoBitFile tReader(twoBitFnp);
		std::string regionUid;
		//after one failed read every later read of the open bam fails too, so it has to be reopened before it's used again
		bool bamNeedsReopen = false;
		//the reads are only written once they've all been read, so a failed try leaves nothing behind
		auto extractReads = [&](const std::vector<GenomicRegion> & regions, const bfs::path & outPrefix){
			for(uint32_t attempt = 0;; ++attempt){
				try {
					if(bamNeedsReopen){
						dropCachedFile(bamFnp);
						if(!bReader.Open(bamFnp.string()) || !bReader.LocateIndex()){
							throw BamReadError{"couldn't reopen " + bamFnp.string() + ": " + bReader.GetErrorString()};
						}
						bamNeedsReopen = false;
					}
					return extractRawReadsForRegion(bReader, regions, outPrefix, readPars);
				} catch (const BamReadError & e) {
					bamNeedsReopen = true;
					if(attempt >= bamReadRetries){
						throw;
					}
					const std::chrono::seconds wait(static_cast<uint64_t>(bamReadRetryWait) << std::min<uint32_t>(attempt, 10));
					std::cerr << njh::pasteAsStr(adapter.name(), " region bamReadRetry: ", regionUid, ": retry ", attempt + 1, " of ", bamReadRetries,
							" in ", wait.count(), "s: ", e.what(), "\n") << std::flush;
					std::this_thread::sleep_for(wait);
				}
			}
		};
		while(regionsQueue.getVal(regionUid)){
			const auto & regions = njh::mapAt(regionsByUid, regionUid);
			const auto workDir = njh::files::make_path(setUp.pars_.directoryName_, regionUid);
			try {
				njh::files::makeDirP(njh::files::MkdirPar{workDir, true});
				AssemblerRegionInput input;
				input.regionUid_ = regionUid;
				input.sample_ = sample;
				input.workDir_ = workDir;
				input.minFinalLength_ = minFinalLength;
				input.minRefKmerSimilarity_ = minRefKmerSimilarity;
				input.minRegionLen_ = std::numeric_limits<uint32_t>::max();
				for(const auto & region : regions){
					input.minRegionLen_ = std::min<uint32_t>(input.minRegionLen_, region.getLen());
				}
				input.reads_ = extractReads(regions, njh::files::make_path(workDir, "reads"));
				{
					std::lock_guard<std::mutex> lock(readsByUidMut);
					readsByUid[regionUid] = input.reads_;
				}
				if(0 == input.reads_.totalReads()){
					throw std::runtime_error{"no reads in region"};
				}
				//the region's reference sequence, the contigs are trimmed to this
				auto refFnp = njh::files::make_path(workDir, "allRefs.fasta");
				{
					std::vector<seqInfo> refs;
					for(const auto & region : regions){
						refs.emplace_back(region.extractSeq(tReader));
						refs.back().name_ = region.createUidFromCoordsStrand();
					}
					readVec::handelLowerCaseBases(refs, "upper");
					SeqOutput::write(refs, SeqIOOptions::genFastaOut(refFnp));
				}
				//and expanded by --expandRegionBy, the span the reads came from, for reference-guided tools (SAUTE, CliqueSNV)
				auto expandedRefFnp = njh::files::make_path(workDir, "allRefsExpanded.fasta");
				{
					std::vector<seqInfo> refs;
					for(const auto & region : regions){
						auto expanded = region;
						expanded.start_ = region.start_ > readPars.expandRegionBy_ ? region.start_ - readPars.expandRegionBy_ : 0;
						expanded.end_ = std::min<size_t>(region.end_ + readPars.expandRegionBy_, njh::mapAt(chromLens, region.chrom_));
						refs.emplace_back(expanded.extractSeq(tReader));
						refs.back().name_ = region.createUidFromCoordsStrand();
					}
					readVec::handelLowerCaseBases(refs, "upper");
					SeqOutput::write(refs, SeqIOOptions::genFastaOut(expandedRefFnp));
				}
				input.refFnp_ = refFnp;
				input.expandedRefFnp_ = expandedRefFnp;
				RefSeqsWithKmers refSeqs(refFnp, reOrientingKmerLength);

				auto assembled = adapter.run(input);
				if(assembled.size() != outputs.size()){
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << ", error " << adapter.name() << " returned " << assembled.size() << " outputs but should have returned " << outputs.size() << "\n";
					throw std::runtime_error{ss.str()};
				}
				for(uint32_t outPos = 0; outPos < outputs.size(); ++outPos){
					auto & out = *outputs[outPos];
					if(!assembled[outPos].error_.empty()){
						out.addError(regionUid, oneLine(assembled[outPos].error_));
						continue;
					}
					try {
						auto processed = processContigs(assembled[outPos], refSeqs, input, reOrientingKmerLength, !wholeContigs);
						const bool success = !processed.aboveCutOff_.empty() && (wholeContigs || processed.allPassTrim_);
						const uint32_t uniqHaps = wholeContigs ? static_cast<uint32_t>(processed.aboveCutOff_.size()) : processed.uniqHaps_;
						recordProcessed(out, regionUid, sample, processed, success, uniqHaps);
					} catch (std::exception & e) {
						out.addError(regionUid, oneLine(e.what()));
					}
				}
			} catch (const BamReadError & e) {
				++bamReadFailures;
				for(auto & out : outputs){
					out->addError(regionUid, oneLine(njh::pasteAsStr("bamReadFailed: ", e.what())));
				}
			} catch (std::exception & e) {
				for(auto & out : outputs){
					out->addError(regionUid, oneLine(e.what()));
				}
			}
			//everything for the region is written and closed by now, so remove its working directory
			if(!keepTemporaryFiles && bfs::exists(workDir)){
				auto removal = njh::files::rmDirForceRetry(workDir);
				if(!removal.removed_){
					outputs.front()->addError(regionUid, oneLine("cleanUpFailed: couldn't remove " + workDir.string() + ", " + njh::conToStr(removal.failures_, " | ")));
				}
			}
		}
	};

	njh::concurrent::runVoidFunctionThreaded(runOnRegions, numThreads);

	for(auto & out : outputs){
		finishOutputSet(*out, sample, regionNames, regionsByUid, readsByUid);
	}
	//the region working directories are inside the main output directory and have been removed one by one, nothing else is left over
	//these regions would otherwise look like they just didn't assemble, so fail to let the sample be run again
	if(bamReadFailures > 0){
		std::cerr << adapter.name() << " error, failed to read " << bamReadFailures << " of " << regionNames.size() << " regions from "
				<< bamFnp.string() << ", see exceptionsMessages.tab.txt" << std::endl;
		return 1;
	}
	return 0;
}


namespace {

/**@brief Read the table of k-mer sets and the BED of regions each was built from, the tab separated file with the
 * columns set and bed that elucidator findUniqKmersFromGenomeSubRegionsMultiple takes. Each region's name is changed
 * to its set's name, the name the set's results are reported under.
 */
std::map<std::string, std::vector<GenomicRegion>> readSetRegions(const bfs::path & setRegionsFnp, bool verbose){
	std::map<std::string, std::vector<GenomicRegion>> ret;
	TableReader reader(TableIOOpts::genTabFileIn(setRegionsFnp, true));
	const auto setPos = reader.header_.getColPos("set");
	const auto bedPos = reader.header_.getColPos("bed");
	VecStr row;
	while(reader.getNextRow(row)){
		const auto & setName = row[setPos];
		if(njh::in(setName, ret)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error set " << setName << " is in " << setRegionsFnp << " more than once" << "\n";
			throw std::runtime_error{ss.str()};
		}
		auto regions = gatherRegions(row[bedPos], "", verbose);
		if(regions.empty()){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error set " << setName << "'s bed " << row[bedPos] << " has no regions" << "\n";
			throw std::runtime_error{ss.str()};
		}
		sortGRegionsByStart(regions);
		for(auto & region : regions){
			region.uid_ = setName;
		}
		ret[setName] = regions;
	}
	return ret;
}

/**@brief Where a set's reads are in the extraction's output, a path is empty when the file isn't there */
struct KmerSetReadFiles {
	bfs::path pairedR1_;
	bfs::path pairedR2_;
	bfs::path singles_;
	[[nodiscard]] bool any() const { return !pairedR1_.empty() || !singles_.empty(); }
};

KmerSetReadFiles findKmerSetReads(const bfs::path & readsDir, const std::string & setName){
	KmerSetReadFiles ret;
	const auto r1 = njh::files::make_path(readsDir, setName + "_R1.fastq.gz");
	const auto r2 = njh::files::make_path(readsDir, setName + "_R2.fastq.gz");
	const auto singles = njh::files::make_path(readsDir, setName + ".fastq.gz");
	if(bfs::exists(r1)){
		if(!bfs::exists(r2)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error found " << r1 << " but not its mate file " << r2 << "\n";
			throw std::runtime_error{ss.str()};
		}
		ret.pairedR1_ = r1;
		ret.pairedR2_ = r2;
	}
	if(bfs::exists(singles)){
		ret.singles_ = singles;
	}
	return ret;
}

std::vector<seqInfo> readAllFastqGz(const bfs::path & fnp){
	SeqInput reader(SeqIOOptions::genFastqInGz(fnp));
	return reader.readAllReads<seqInfo>();
}

/**@brief Write a set's reads into its working directory as plain fastq for the assembler, see RawRegionReads.
 *
 * The extraction's reads are used as they are (as sequenced, when they come from --writeOriginalOrientation). The
 * per base coverage is the reads' bases over the summed length of the set's regions, and a set deeper than
 * pars.maxPerBaseCoverage_ is sub-sampled by pair, the same as a region's reads from a BAM.
 */
RawRegionReads writeKmerSetReads(const KmerSetReadFiles & files, uint64_t regionsLength,
		const bfs::path & outPrefix, const RawRegionReadsPars & pars){
	RawRegionReads ret;
	std::vector<seqInfo> r1s;
	std::vector<seqInfo> r2s;
	std::vector<seqInfo> singles;
	if(!files.pairedR1_.empty()){
		r1s = readAllFastqGz(files.pairedR1_);
		r2s = readAllFastqGz(files.pairedR2_);
		if(r1s.size() != r2s.size()){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << files.pairedR1_ << " has " << r1s.size() << " reads but " << files.pairedR2_ << " has " << r2s.size() << "\n";
			throw std::runtime_error{ss.str()};
		}
	}
	if(!files.singles_.empty()){
		singles = readAllFastqGz(files.singles_);
	}
	ret.pairsInRegion_ = r1s.size();
	ret.singlesInRegion_ = singles.size();
	uint64_t bases = 0;
	for(const auto & reads : {&r1s, &r2s, &singles}){
		for(const auto & read : *reads){
			bases += len(read);
		}
	}
	ret.perBaseCoverage_ = regionsLength > 0 ? static_cast<double>(bases) / static_cast<double>(regionsLength) : 0;
	if(pars.maxPerBaseCoverage_ > 0 && ret.perBaseCoverage_ > pars.maxPerBaseCoverage_){
		ret.subSampleFrac_ = pars.maxPerBaseCoverage_ / ret.perBaseCoverage_;
	}
	std::mt19937_64 gen(pars.subSampleSeed_);
	std::uniform_real_distribution<double> dist(0.0, 1.0);
	auto keep = [&ret, &gen, &dist](){
		if(ret.subSampleFrac_ >= 1){
			return true;
		}
		return dist(gen) < ret.subSampleFrac_;
	};
	std::vector<uint32_t> readLens;
	const bfs::path r1Fnp = njh::files::make_path(outPrefix.string() + "_R1.fastq");
	const bfs::path r2Fnp = njh::files::make_path(outPrefix.string() + "_R2.fastq");
	const bfs::path singlesFnp = njh::files::make_path(outPrefix.string() + ".fastq");
	{
		SeqOutput r1Writer(SeqIOOptions::genFastqOut(r1Fnp));
		SeqOutput r2Writer(SeqIOOptions::genFastqOut(r2Fnp));
		SeqOutput singlesWriter(SeqIOOptions::genFastqOut(singlesFnp));
		for(size_t pos = 0; pos < r1s.size(); ++pos){
			if(!keep()){
				continue;
			}
			r1Writer.openWrite(r1s[pos]);
			r2Writer.openWrite(r2s[pos]);
			readLens.emplace_back(len(r1s[pos]));
			readLens.emplace_back(len(r2s[pos]));
			++ret.pairs_;
		}
		for(const auto & single : singles){
			if(!keep()){
				continue;
			}
			singlesWriter.openWrite(single);
			readLens.emplace_back(len(single));
			++ret.singles_;
		}
		r1Writer.closeOut();
		r2Writer.closeOut();
		singlesWriter.closeOut();
	}
	if(ret.pairs_ > 0){
		ret.pairedR1_ = r1Fnp;
		ret.pairedR2_ = r2Fnp;
	}
	if(ret.singles_ > 0){
		ret.singlesFnp_ = singlesFnp;
	}
	if(!readLens.empty()){
		ret.medianReadLength_ = vectorMedianRef(readLens);
	}
	return ret;
}

/**@brief The insert size of the sample's pairs that map in a set's regions: first mates of pairs mapped facing each
 * other on one chromosome, with at least pars.insertSizeMinMapQuality_ mapping quality and an insert size no larger
 * than pars.insertSizeHardCutOff_. Returns {median, standard deviation}, {0, 0} when there are none.
 */
std::pair<uint32_t, double> insertSizeInRegions(BamReader & bReader, const std::vector<GenomicRegion> & regions, const RawRegionReadsPars & pars){
	std::vector<uint32_t> insertSizes;
	std::unordered_set<std::string> seen;
	for(const auto & region : regions){
		setBamFileRegionThrow(bReader, region);
		BamAlignment aln;
		while(bReader.GetNextAlignment(aln)){
			if(!aln.IsPrimaryAlignment() || !aln.IsPaired() || !aln.IsFirstMate() || !aln.IsMapped() || !aln.IsMateMapped() ||
				 aln.RefID != aln.MateRefID || aln.IsReverseStrand() == aln.IsMateReverseStrand() ||
				 aln.MapQuality < pars.insertSizeMinMapQuality_){
				continue;
			}
			const auto insertSize = static_cast<uint32_t>(std::abs(aln.InsertSize));
			if(insertSize > 0 && insertSize <= pars.insertSizeHardCutOff_){
				if(seen.emplace(aln.Name).second){
					insertSizes.emplace_back(insertSize);
				}
			}
		}
	}
	if(insertSizes.empty()){
		return {0, 0};
	}
	return {static_cast<uint32_t>(vectorMedianRef(insertSizes)), vectorStandardDeviationPop(insertSizes)};
}

} // namespace

int runOtherAssemblerOnKmerSets(const njh::progutils::CmdArgs & inputCommands, OtherAssemblerAdapter & adapter){
	bfs::path kmerExtractionDir = "";
	bfs::path readsSubDir = "finalExtraction/originalOrientation";
	bfs::path setRegionsFnp = "";
	bfs::path twoBitFnp = "";
	bfs::path bamFnp = "";
	std::string sample;
	VecStr sets;
	VecStr trimSets;
	VecStr noTrimSets;
	RawRegionReadsPars readPars;
	uint32_t insertSize = 0;
	double insertSizeSD = 0;
	uint32_t reOrientingKmerLength = 9;
	uint32_t minFinalLength = 40;
	double minRefKmerSimilarity = 0.40;
	double minUntrimmedRefKmerSimilarity = 0;
	uint32_t numThreads = 1;
	bool keepTemporaryFiles = false;

	seqSetUp setUp(inputCommands);
	setUp.processDebug();
	setUp.processVerbose();
	setUp.description_ = njh::pasteAsStr("Run ", adapter.name(), " on each set's reads from elucidator extractByCountingUniqKmersFromSets "
			"(by default the reads as sequenced, from its --writeOriginalOrientation output) and write the contigs in the form PathWeaver's results are in, so they can be compared. "
			"A set built from one region (a single gene) has its contigs trimmed to that region, a set built from several (a gene family) has them kept whole");
	setUp.setOption(kmerExtractionDir, "--kmerExtractionDir", "The sample's extractByCountingUniqKmersFromSets output directory", true);
	setUp.setOption(readsSubDir, "--readsSubDir", "Where in --kmerExtractionDir the sets' reads are, <set>_R1.fastq.gz, <set>_R2.fastq.gz and <set>.fastq.gz; finalExtraction has the reads in their set's orientation, which puts a pair on the minus strand out facing away from each other");
	setUp.setOption(setRegionsFnp, "--setRegions", "The k-mer sets and the bed of regions each was built from, a tab separated file with the columns set and bed (what findUniqKmersFromGenomeSubRegionsMultiple takes); the regions' sequences are what contigs are oriented and trimmed to", true);
	setUp.setOption(twoBitFnp, "--genomeTwoBit,--twobitFnp", "The genome's 2bit file, the regions' sequences are cut from it", true);
	setUp.setOption(sample, "--sample", "sample name", true);
	setUp.setOption(sets, "--sets", "Only assemble these sets, default every set in --setRegions (a set with no reads is reported as failed)");
	setUp.setOption(trimSets, "--trimSets", "Trim these sets' contigs to their regions even when built from several regions");
	setUp.setOption(noTrimSets, "--noTrimSets", "Keep these sets' contigs whole even when built from one region");
	setUp.setOption(bamFnp, "--bam", "The sample's indexed BAM, to get each set's insert size from the pairs mapped in its regions (PRICE needs one; Polyte, Velvet and MetaVelvet use it)");
	setUp.setOption(insertSize, "--insertSize", "Insert size to give every set, used instead of --bam");
	setUp.setOption(insertSizeSD, "--insertSizeSD", "Insert size standard deviation to go with --insertSize");
	setUp.setOption(numThreads, "--numThreads", "number of sets to run at once");
	setUp.setOption(readPars.expandRegionBy_, "--expandRefBy", "Expand each region's sequence by this much on each side for reference-guided tools (SAUTE, CliqueSNV)");
	setUp.setOption(readPars.maxPerBaseCoverage_, "--maxPerBaseCoverage", "Sub-sample a set (by pair) when its reads' bases over its regions' length is above this, the same cap PathWeaver uses; 0 to never sub-sample");
	setUp.setOption(readPars.subSampleSeed_, "--subSampleSeed", "Seed for picking the reads when sub-sampling");
	setUp.setOption(readPars.insertSizeMinMapQuality_, "--insertSizeMinMapQuality", "With --bam, pairs used for the insert size need at least this mapping quality");
	setUp.setOption(minFinalLength, "--minFinalLength", "min Final Length, contigs shorter than this (after trimming) are dropped");
	setUp.setOption(minRefKmerSimilarity, "--minRefKmerSimilarity", "trimmed contigs whose 7-mer similarity to the set's regions is below this are dropped, they're from outside the regions; 0 keeps every contig");
	setUp.setOption(minUntrimmedRefKmerSimilarity, "--minUntrimmedRefKmerSimilarity", "the same for the sets whose contigs are kept whole, 0 (the default) keeps every contig");
	setUp.setOption(reOrientingKmerLength, "--reOrientingKmerLength", "re-orienting K-mer Length");
	setUp.setOption(keepTemporaryFiles, "--keepTemporaryFiles", "Keep each set's reads and assembler output, by default they're deleted once the set is done");
	adapter.setOptions(setUp);
	setUp.processDirectoryOutputName(njh::pasteAsStr(sample, "_", adapter.name(), "_kmerSets_TODAY"), true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);
	adapter.requirePrograms();
	if(!bamFnp.empty()){
		if(insertSize > 0){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error give --bam or --insertSize, not both" << "\n";
			throw std::runtime_error{ss.str()};
		}
		checkBamFilesForIndexesAndAbilityToOpen(std::vector<bfs::path>{bamFnp});
	}
	const auto readsDir = njh::files::make_path(kmerExtractionDir, readsSubDir);
	if(!bfs::exists(readsDir)){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << readsDir << " doesn't exist" << "\n";
		throw std::runtime_error{ss.str()};
	}

	auto allSetRegions = readSetRegions(setRegionsFnp, setUp.pars_.verbose_);
	if(sets.empty()){
		sets = njh::getVecOfMapKeys(allSetRegions);
	}
	std::unordered_map<std::string, std::vector<GenomicRegion>> regionsByUid;
	std::set<std::string> regionNames;
	std::unordered_map<std::string, bool> trimSet;
	{
		VecStr missing;
		VecStr named = sets;
		addOtherVec(named, trimSets);
		addOtherVec(named, noTrimSets);
		for(const auto & set : named){
			if(!njh::in(set, allSetRegions)){
				missing.emplace_back(set);
			}
		}
		if(!missing.empty()){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error these sets aren't in " << setRegionsFnp << ": " << njh::conToStr(missing, ",") << "\n";
			throw std::runtime_error{ss.str()};
		}
		for(const auto & set : trimSets){
			if(njh::in(set, noTrimSets)){
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error set " << set << " is in both --trimSets and --noTrimSets" << "\n";
				throw std::runtime_error{ss.str()};
			}
		}
	}
	for(const auto & set : sets){
		regionNames.emplace(set);
		regionsByUid[set] = allSetRegions.at(set);
		trimSet[set] = njh::in(set, trimSets) || (!njh::in(set, noTrimSets) && 1 == allSetRegions.at(set).size());
	}
	njh::concurrent::LockableQueue<std::string> setsQueue(regionNames);

	auto outputs = makeOutputSets(adapter, setUp.pars_.directoryName_, setUp.pars_.overWriteDir_);
	{
		OutputStream setsOut(njh::files::make_path(setUp.pars_.directoryName_, "setsTrimmed.tab.txt"));
		setsOut << "set\tregions\ttrimmedToRegions" << std::endl;
		for(const auto & set : regionNames){
			setsOut << set << "\t" << regionsByUid.at(set).size() << "\t" << njh::boolToStr(trimSet.at(set)) << std::endl;
		}
	}

	std::unordered_map<std::string, RawRegionReads> readsByUid;
	std::mutex readsByUidMut;
	const auto chromLens = TwoBit::TwoBitFile(twoBitFnp).getSeqLens();

	std::function<void()> runOnSets = [&](){
		TwoBit::TwoBitFile tReader(twoBitFnp);
		std::unique_ptr<BamReader> bReader;
		if(!bamFnp.empty()){
			bReader = std::make_unique<BamReader>();
			bReader->Open(bamFnp.string());
			checkBamOpenThrow(*bReader, bamFnp);
			loadBamIndexThrow(*bReader, __PRETTY_FUNCTION__);
		}
		std::string set;
		while(setsQueue.getVal(set)){
			const auto & regions = regionsByUid.at(set);
			const bool trim = trimSet.at(set);
			const auto workDir = njh::files::make_path(setUp.pars_.directoryName_, set);
			try {
				njh::files::makeDirP(njh::files::MkdirPar{workDir, true});
				AssemblerRegionInput input;
				input.regionUid_ = set;
				input.sample_ = sample;
				input.workDir_ = workDir;
				input.minFinalLength_ = minFinalLength;
				input.minRefKmerSimilarity_ = trim ? minRefKmerSimilarity : minUntrimmedRefKmerSimilarity;
				//a family's contigs aren't trimmed, so its members' lengths aren't a lower bound for them
				input.minRegionLen_ = trim ? std::numeric_limits<uint32_t>::max() : 0;
				uint64_t regionsLength = 0;
				for(const auto & region : regions){
					regionsLength += region.getLen();
					if(trim){
						input.minRegionLen_ = std::min<uint32_t>(input.minRegionLen_, region.getLen());
					}
				}
				const auto files = findKmerSetReads(readsDir, set);
				if(!files.any()){
					throw std::runtime_error{"no reads extracted for set"};
				}
				input.reads_ = writeKmerSetReads(files, regionsLength, njh::files::make_path(workDir, "reads"), readPars);
				if(nullptr != bReader){
					auto insert = insertSizeInRegions(*bReader, regions, readPars);
					input.reads_.insertSizeMedian_ = insert.first;
					input.reads_.insertSizeSD_ = insert.second;
				}else{
					input.reads_.insertSizeMedian_ = insertSize;
					input.reads_.insertSizeSD_ = insertSizeSD;
				}
				{
					std::lock_guard<std::mutex> lock(readsByUidMut);
					readsByUid[set] = input.reads_;
				}
				if(0 == input.reads_.totalReads()){
					throw std::runtime_error{"no reads extracted for set"};
				}
				//the set's regions' sequences, the contigs are oriented (and trimmed, when trim) to these
				auto refFnp = njh::files::make_path(workDir, "allRefs.fasta");
				auto expandedRefFnp = njh::files::make_path(workDir, "allRefsExpanded.fasta");
				{
					std::vector<seqInfo> refs;
					std::vector<seqInfo> expandedRefs;
					for(const auto & region : regions){
						refs.emplace_back(region.extractSeq(tReader));
						refs.back().name_ = region.createUidFromCoordsStrand();
						auto expanded = region;
						expanded.start_ = region.start_ > readPars.expandRegionBy_ ? region.start_ - readPars.expandRegionBy_ : 0;
						expanded.end_ = std::min<size_t>(region.end_ + readPars.expandRegionBy_, njh::mapAt(chromLens, region.chrom_));
						expandedRefs.emplace_back(expanded.extractSeq(tReader));
						expandedRefs.back().name_ = region.createUidFromCoordsStrand();
					}
					readVec::handelLowerCaseBases(refs, "upper");
					readVec::handelLowerCaseBases(expandedRefs, "upper");
					SeqOutput::write(refs, SeqIOOptions::genFastaOut(refFnp));
					SeqOutput::write(expandedRefs, SeqIOOptions::genFastaOut(expandedRefFnp));
				}
				input.refFnp_ = refFnp;
				input.expandedRefFnp_ = expandedRefFnp;
				RefSeqsWithKmers refSeqs(refFnp, reOrientingKmerLength);

				auto assembled = adapter.run(input);
				if(assembled.size() != outputs.size()){
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << ", error " << adapter.name() << " returned " << assembled.size() << " outputs but should have returned " << outputs.size() << "\n";
					throw std::runtime_error{ss.str()};
				}
				for(uint32_t outPos = 0; outPos < outputs.size(); ++outPos){
					auto & out = *outputs[outPos];
					if(!assembled[outPos].error_.empty()){
						out.addError(set, oneLine(assembled[outPos].error_));
						continue;
					}
					try {
						auto processed = processContigs(assembled[outPos], refSeqs, input, reOrientingKmerLength, trim);
						//a trimmed set succeeds when every contig spans its region, as a region does; an untrimmed set when
						//it has any contig
						const bool success = !processed.aboveCutOff_.empty() && (!trim || processed.allPassTrim_);
						const uint32_t uniqHaps = trim ? processed.uniqHaps_ : static_cast<uint32_t>(processed.aboveCutOff_.size());
						recordProcessed(out, set, sample, processed, success, uniqHaps);
					} catch (std::exception & e) {
						out.addError(set, oneLine(e.what()));
					}
				}
			} catch (std::exception & e) {
				for(auto & out : outputs){
					out->addError(set, oneLine(e.what()));
				}
			}
			if(!keepTemporaryFiles && bfs::exists(workDir)){
				auto removal = njh::files::rmDirForceRetry(workDir);
				if(!removal.removed_){
					outputs.front()->addError(set, oneLine("cleanUpFailed: couldn't remove " + workDir.string() + ", " + njh::conToStr(removal.failures_, " | ")));
				}
			}
		}
	};

	njh::concurrent::runVoidFunctionThreaded(runOnSets, numThreads);

	for(auto & out : outputs){
		finishOutputSet(*out, sample, regionNames, regionsByUid, readsByUid);
	}
	return 0;
}

}  // namespace njhseq
