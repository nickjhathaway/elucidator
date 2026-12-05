#pragma once

// Created by Nicholas Hathaway on 3/19/22.
/* 
    
*/

#include "elucidator/objects/seqContainers.h"
#include "elucidator/objects/BioDataObject.h"
#include "elucidator/seqToolsUtils/seqToolsUtils.hpp"


#include <njhseq/objects/seqObjects/seqKmers.h>
#include <njhseq/system.h>
#include <njhseq/BamUtils.h>
#include <PathWeaver/objects/bam/RegionInvestigatorInBam.hpp>

namespace njhseq {



struct RefSeqsWithKmers{
	RefSeqsWithKmers(const bfs::path & refFnp, uint32_t reOrientingKmerLength): refFnp_(refFnp){

		SeqInput refReader(SeqIOOptions::genFastaIn(refFnp_));
		refSeqs_ = refReader.readAllReads<seqInfo>();
		refKmerReads_.reserve(refSeqs_.size());
		for (const auto & seq : refSeqs_) {
			refKmerReads_.emplace_back(std::make_shared<seqWithKmerInfo>(seq));
		}
		allSetKmers(refKmerReads_, reOrientingKmerLength, true);
		revComp_refSeqs_.reserve(refSeqs_.size());
		revComp_refSeqsKInfos_.reserve(refSeqs_.size());
		for(const auto & rSeq : refSeqs_){
			revComp_refSeqs_.emplace_back(rSeq);
			revComp_refSeqs_.back().reverseComplementRead(false, true);
			revComp_refSeqsKInfos_.emplace_back(revComp_refSeqs_.back().seq_, 7, false);
		}
		refSeqsKmerInfos_.reserve(refSeqs_.size());
		for(const auto & input : refSeqs_){
			refSeqsKmerInfos_.emplace_back(input.seq_, 7, false);
		}
	}
	bfs::path refFnp_;
	std::vector<seqInfo> refSeqs_;
	std::vector<std::shared_ptr<seqWithKmerInfo>> refKmerReads_;
	std::vector<kmerInfo> refSeqsKmerInfos_;
	std::vector<seqInfo> revComp_refSeqs_;
	std::vector<kmerInfo> revComp_refSeqsKInfos_;
};


inline std::vector<std::shared_ptr<seqWithKmerInfo>> trimToFinalSeqs(const std::vector<std::shared_ptr<seqWithKmerInfo>> & contigsKmerReads, const RefSeqsWithKmers & refSeqs){
	uint64_t maxLen = 0;
	readVec::getMaxLength(refSeqs.refSeqs_, maxLen);
	readVec::getMaxLength(contigsKmerReads, maxLen);
	aligner alignerObj(maxLen, gapScoringParameters(5,1,0,0,0,0), substituteMatrix(2,-2), false);
	std::vector<std::shared_ptr<seqWithKmerInfo>> finalSeqs;
	for(const auto & seq : contigsKmerReads){
		auto trimmed = readVecTrimmer::trimSeqToRefByGlobalAlnBestNoOverlapIncludeRevComp(seq, refSeqs.refSeqs_, refSeqs.revComp_refSeqs_, refSeqs.refSeqsKmerInfos_, refSeqs.revComp_refSeqsKInfos_, alignerObj, true);
		for(auto & trimmedSeq : trimmed){
			bool found = false;
			for(const auto & finalSeq : finalSeqs){
				if(finalSeq->seqBase_.seq_ == trimmedSeq.seq_){
					found = true;
					break;
				}
			}
			if(!found){
				finalSeqs.emplace_back(std::make_shared<seqWithKmerInfo>(trimmedSeq, 7, false));
			}
		}
	}
	return finalSeqs;
}


/*
struct FinalResultFiles{

	bfs::path finalDirectory = njh::files::makeDir(setUp.pars_.directoryName_, njh::files::MkdirPar("final"));
	bfs::path partialDirectory = njh::files::makeDir(setUp.pars_.directoryName_, njh::files::MkdirPar("partial"));
	auto allFinalSeqOpts = SeqIOOptions::genFastaOut(njh::files::make_path(finalDirectory, "allFinal.fasta"));
	auto allPartialSeqOpts = SeqIOOptions::genFastaOut(njh::files::make_path(partialDirectory, "allPartial.fasta"));
	SeqOutput allFinalWriter(allFinalSeqOpts);
	SeqOutput allPartialWriter(allPartialSeqOpts);
	allFinalWriter.openOut();
	allPartialWriter.openOut();
	std::mutex allFinalWriterMut;
	std::mutex allPartialWriterMut;
};
*/


struct ExtractCountsRaw : BamExtractor::ExtractCounts{

	double medianReadLength_ = 0;
};

inline ExtractCountsRaw rawWriteExtractReadsFromBamOnlyMapped(const bfs::path &bamFnp,
																											 const OutOptions &outOpts,
																											 bool keepRefStrainDir = false) {
	ExtractCountsRaw ret;
	BamReader bReader;
	BamAlignment bAln;
	bReader.Open(bamFnp.string());
	checkBamOpenThrow(bReader, bamFnp);
	//loadBamIndexThrow(bReader);
	auto refs = bReader.GetReferenceData();
	BamAlnsCache alnCache;
	auto refData = bReader.GetReferenceData();
	std::unordered_map<std::string, uint32_t> refNameToId;
	for (auto pos : iter::range(refData.size())) {
		refNameToId[refData[pos].RefName] = pos;
	}
	//pair writer
	SeqIOOptions outOptsPaired(outOpts.outFilename_,
														 SeqIOOptions::outFormats::FASTQPAIRED, outOpts);
	SeqOutput pairWriter(outOptsPaired);

	//non paired writer
	SeqIOOptions outOptsSingle(outOpts.outFilename_,
														 SeqIOOptions::outFormats::FASTQ, outOpts);
	SeqOutput writer(outOptsSingle);
	std::vector<uint64_t> readLens;
	while (bReader.GetNextAlignment(bAln)) {
		//skip secondary alignments
		if (!bAln.IsPrimaryAlignment()) {
			continue;
		}
		//won't handled sequences with pairs that have a unmmaped mate, will make them orphan reads
		//should improve upon
		if(!bAln.IsMapped()){
			continue;
		}
		/**@todo consider skipping duplicates */
		if (bAln.IsPaired()) {
			if (!alnCache.has(bAln.Name)) {
				//pair hasn't been added to cache yet so add to cache
				//this only works if mate and first mate have the same name
				alnCache.add(bAln);
				continue;
			} else {
				auto search = alnCache.get(bAln.Name);
				readLens.emplace_back(bAln.QueryBases.size());
				readLens.emplace_back(search->QueryBases.size());
				if (bAln.IsFirstMate()) {
					pairWriter.openWrite(
									PairedRead(bamAlnToSeqInfo(bAln, keepRefStrainDir), bamAlnToSeqInfo(*search, keepRefStrainDir),
														 false));
				} else {
					pairWriter.openWrite(
									PairedRead(bamAlnToSeqInfo(*search, keepRefStrainDir), bamAlnToSeqInfo(bAln, keepRefStrainDir),
														 false));
				}
				++ret.pairedReads_;
				// now that operations have been computed, remove first mate found from cache
				alnCache.remove(search->Name);
				continue;
			}
		} else {
			//unpaired read
			++ret.unpaiedReads_;
			if (bAln.IsMapped()) {
				// do unpaired read operation
				readLens.emplace_back(bAln.QueryBases.size());
				writer.openWrite(bamAlnToSeqInfo(bAln, keepRefStrainDir));
			}
		}
	}
	//save the orphans;
	if (len(alnCache) > 0) {
		auto names = alnCache.getNames();
		for (const auto & name : names) {
			++ret.orphans_;
			auto search = alnCache.get(name);
			readLens.emplace_back(search->QueryBases.size());
			writer.openWrite(bamAlnToSeqInfo(*search, keepRefStrainDir));
			alnCache.remove(name);
		}
	}
	ret.medianReadLength_ = vectorMedianRef(readLens);
	return ret;
}


struct FermiLiteNameParse{

	explicit FermiLiteNameParse(std::string fullname):fullname_(std::move(fullname)){
		std::smatch match;
		if(!std::regex_match(fullname_, match, fermiLiteNamePat_)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in processing " << fullname_ << " for basic assembly info" << "\n";
			throw std::runtime_error{ss.str()};
		}
		shortName_ = match[1];
		coverage_ =  njh::StrToNumConverter::stoToNum<uint32_t>(match[2]);
		modFullname_ = njh::pasteAsStr(match[1], " ", match[2], " ", match[3], " ", match[4]);
	}
	std::string fullname_;
	std::string modFullname_;
	double coverage_{0};
	std::string shortName_;
	std::regex fermiLiteNamePat_ = std::regex(R"((\d+:\d+)\s+(\d+)\s+([\d\.;,]+)\s+([\d\.;,]+)(.*))");
};

struct DefaultAssembleNameInfo{

//	DefaultAssembleNameInfo(const std::string & fullname):fullname_(fullname){
//		setInfoFromName();
//	}

	explicit DefaultAssembleNameInfo(std::string fullname, bool megahit = false):fullname_(std::move(fullname)){
		if(megahit){
			setInfoFromNameMegahit();
		}else{
			setInfoFromName();
		}
	}

	/**@brief set node name, length and coverage if all exists within name, must be in that group order in the regex pattern
	 *
	 * @param fullname
	 * @param pat
	 */
	DefaultAssembleNameInfo(std::string fullname, const std::regex & pat):fullname_(std::move(fullname)){
		std::smatch match;
		if(!std::regex_match(fullname_, match, pat)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in processing " << fullname_ << " for basic assembly info" << "\n";
			throw std::runtime_error{ss.str()};
		}
		nodeName_ = match[1];
		len_ =  njh::StrToNumConverter::stoToNum<uint32_t>(match[2]);
		coverage_ =  njh::StrToNumConverter::stoToNum<double>(match[3]);
	}

	std::string fullname_;

	void setInfoFromName(){
		std::smatch match;
		std::regex pat{R"((NODE_\d+)_length_(\d+)_cov_([0-9.]+).*)"};
		if(!std::regex_match(fullname_, match, pat)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in processing " << fullname_ << " for basic assembly info" << "\n";
			throw std::runtime_error{ss.str()};
		}
		nodeName_ = match[1];
		len_ =  njh::StrToNumConverter::stoToNum<uint32_t>(match[2]);
		coverage_ =  njh::StrToNumConverter::stoToNum<double>(match[3]);
	}
	//k99_0 flag=1 multi=94.5593 len=1027
	void setInfoFromNameMegahit(){
		std::smatch match;
		std::regex pat{R"((k[0-9]+_\d+) flag=\d+ multi=([0-9.]+) len=(\d+).*)"};
		if(!std::regex_match(fullname_, match, pat)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in processing " << fullname_ << " for basic assembly info" << "\n";
			throw std::runtime_error{ss.str()};
		}
		nodeName_ = match[1];

		coverage_ =  njh::StrToNumConverter::stoToNum<double>(match[2]);

		len_ =  njh::StrToNumConverter::stoToNum<uint32_t>(match[3]);
	}

	[[maybe_unused]] std::string nodeName_;
	uint32_t len_ {0};
	double coverage_ {0.0};

};

/**@brief Name info for MetaHipMer2 (MHM2) contigs from final_assembly.fasta
 *
 * MHM2 writes the header as "><name> <depth>", where depth is the contig's mean k-mer depth: ">scaffold_12 35.2" in
 * upstream MHM2 2.2 (printed with 3 significant digits, so a deep contig can be ">scaffold_3 1.23e+03") and
 * ">Contig12 35.000000" in the 2.0 mhm2_staging code. Anything after the depth (e.g. a "_Comp" added by re-orienting,
 * or meta data) is ignored.
 */
struct MHM2AssembleNameInfo{

	explicit MHM2AssembleNameInfo(std::string fullname):fullname_(std::move(fullname)){
		std::smatch match;
		if(!std::regex_match(fullname_, match, mhm2NamePat_)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in processing " << fullname_ << " for basic assembly info" << "\n";
			throw std::runtime_error{ss.str()};
		}
		nodeName_ = match[1];
		coverage_ = njh::StrToNumConverter::stoToNum<double>(match[2]);
	}

	std::string fullname_;
	std::regex mhm2NamePat_ = std::regex(R"((\S+)\s+([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)(.*))");
	[[maybe_unused]] std::string nodeName_;
	double coverage_ {0.0};
};

/**@brief The read files written for MHM2 by writeReadsForMHM2(), an empty path means there were no reads of that kind
 *
 */
struct MHM2InputReads{
	bfs::path interleavedFnp_;
	bfs::path unpairedFnp_;
	uint32_t pairs_{0};
	uint32_t singles_{0};
};

/**@brief Write reads in a form MHM2 can read
 *
 * MHM2 (at least the mhm2_staging 2.0.1 code) can't read gzipped fastq, finds mates by a "/1" "/2" name suffix (or an Illumina
 * "1:N:..." comment) and stops on a name with any other comment, and only takes separate R1/R2 files when every read is the same
 * length. So the pairs are written interleaved into one uncompressed fastq and renamed p<n>/1, p<n>/2, and the singles are
 * renamed s<n>. Both writers are closed before returning, so the files are complete before MHM2 opens them.
 *
 * @param pairedR1 R1 reads, can be gzipped (.gz), skipped if it doesn't exist
 * @param pairedR2 R2 reads, must exist if pairedR1 does
 * @param singles unpaired reads, can be gzipped (.gz), skipped if it doesn't exist
 * @param outDir where to write mhm2_interleaved.fastq and mhm2_unpaired.fastq
 * @return the files written and how many pairs and singles were written
 */
inline MHM2InputReads writeReadsForMHM2(const bfs::path & pairedR1,
																				const bfs::path & pairedR2,
																				const bfs::path & singles,
																				const bfs::path & outDir){
	MHM2InputReads ret;
	auto isGz = [](const bfs::path & fnp){
		return njh::endsWith(fnp.string(), ".gz");
	};
	if(bfs::exists(pairedR1)){
		if(!bfs::exists(pairedR2)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", found: " << pairedR1 << " but couldn't find it's mate file: " << pairedR2 << "\n";
			throw std::runtime_error{ss.str()};
		}
		auto inOpts = isGz(pairedR1) ? SeqIOOptions::genPairedInGz(pairedR1, pairedR2) : SeqIOOptions::genPairedIn(pairedR1, pairedR2);
		bfs::path interleavedFnp = njh::files::make_path(outDir, "mhm2_interleaved.fastq");
		{
			SeqInput reader(inOpts);
			reader.openIn();
			SeqOutput writer(SeqIOOptions::genFastqOut(interleavedFnp));
			writer.openOut();
			PairedRead pseq;
			while(reader.readNextRead(pseq)){
				++ret.pairs_;
				pseq.seqBase_.name_ = njh::pasteAsStr("p", ret.pairs_, "/1");
				pseq.mateSeqBase_.name_ = njh::pasteAsStr("p", ret.pairs_, "/2");
				writer.write(pseq.seqBase_);
				writer.write(pseq.mateSeqBase_);
			}
			writer.closeOut();
		}
		if(ret.pairs_ > 0){
			ret.interleavedFnp_ = interleavedFnp;
		}
	}
	if(bfs::exists(singles)){
		auto inOpts = isGz(singles) ? SeqIOOptions::genFastqInGz(singles) : SeqIOOptions::genFastqIn(singles);
		bfs::path unpairedFnp = njh::files::make_path(outDir, "mhm2_unpaired.fastq");
		{
			SeqInput reader(inOpts);
			reader.openIn();
			SeqOutput writer(SeqIOOptions::genFastqOut(unpairedFnp));
			writer.openOut();
			seqInfo seq;
			while(reader.readNextRead(seq)){
				++ret.singles_;
				seq.name_ = njh::pasteAsStr("s", ret.singles_);
				writer.write(seq);
			}
			writer.closeOut();
		}
		if(ret.singles_ > 0){
			ret.unpairedFnp_ = unpairedFnp;
		}
	}
	if(ret.interleavedFnp_.empty() && ret.unpairedFnp_.empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", no reads found in " << pairedR1 << ", " << pairedR2 << " or " << singles << "\n";
		throw std::runtime_error{ss.str()};
	}
	return ret;
}

/**@brief The options for running MHM2 that the run<X>OnPathWeaverRegions and run<X>OnUniqueKmerExtraction wrappers share
 *
 */
struct MHM2RunPars{
	bfs::path mhm2Py_ = "mhm2.py";
	uint32_t procs_ = 1;
	std::string sharedHeap_;
	std::string extraOptions_;
	bfs::path outDir_ = "mhm2Out";

	/**@brief the mhm2.py command, run from the directory holding the reads
	 *
	 * --min-ctg-print-len is set to minFinalLength because MHM2's default of 500 drops every contig shorter than that, which is
	 * nearly all of them for amplicon sized regions. --checkpoint=false stops MHM2 writing every k-mer round's contigs.
	 *
	 * @param reads the reads written by writeReadsForMHM2(), must be in the directory the command is run from
	 * @param minFinalLength passed as --min-ctg-print-len
	 * @param logName file name for MHM2's stdout and stderr
	 * @return the command
	 */
	[[nodiscard]] std::string genCmd(const MHM2InputReads & reads, uint32_t minFinalLength, const std::string & logName) const {
		std::stringstream cmd;
		cmd << mhm2Py_.string() << " --procs " << procs_;
		if(!sharedHeap_.empty()){
			cmd << " --shared-heap " << sharedHeap_;
		}
		if(!reads.interleavedFnp_.empty()){
			cmd << " -r " << reads.interleavedFnp_.filename().string();
		}
		if(!reads.unpairedFnp_.empty()){
			cmd << " -u " << reads.unpairedFnp_.filename().string();
		}
		cmd << " --min-ctg-print-len " << minFinalLength
				<< " --checkpoint=false"
				<< " " << extraOptions_
				<< " -o " << outDir_.string()
				<< " > " << logName << " 2>&1";
		return cmd.str();
	}

	/**@brief make mhm2Py_ absolute if it's a path rather than a program name, since the command is run after a cd */
	void normalizeProgramPath(){
		if(std::string::npos != mhm2Py_.string().find('/')){
			mhm2Py_ = njh::files::normalize(mhm2Py_);
		}
	}

	void requirePrograms() const {
		njh::sys::requireExternalProgramThrow(mhm2Py_.string());
		njh::sys::requireExternalProgramThrow("upcxx-run");
	}
};

struct MIRAAssembleNameInfo{

//	DefaultAssembleNameInfo(const std::string & fullname):fullname_(fullname){
//		setInfoFromName();
//	}

	explicit MIRAAssembleNameInfo(std::string fullname):fullname_(std::move(fullname)){
		setInfoFromName();
	}

	std::string fullname_;

	void setInfoFromName(){
		std::smatch match;
		std::regex pat{R"(([A-z1-9_]+\d+)\s+cov=([0-9.]+)\s+len=(\d+)\s+gc=([0-9.]+)\s+nseq=(\d+).*)"};
		if(!std::regex_match(fullname_, match, pat)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error in processing " << fullname_ << " for basic assembly info" << "\n";
			throw std::runtime_error{ss.str()};
		}
		nodeName_ = match[1];
		coverage_ =   njh::StrToNumConverter::stoToNum<double>(match[2]);
		len_ =        njh::StrToNumConverter::stoToNum<uint32_t>(match[3]);
		gcContent_ =  njh::StrToNumConverter::stoToNum<double>(match[4]);
		seqNumber_ =  njh::StrToNumConverter::stoToNum<uint32_t>(match[5]);

	}

	[[maybe_unused]] std::string nodeName_;
	[[maybe_unused]] uint32_t len_ {std::numeric_limits<uint32_t>::max()};
	double coverage_{std::numeric_limits<double>::max()};
	[[maybe_unused]] double gcContent_{std::numeric_limits<double>::max()};
	uint32_t seqNumber_ {std::numeric_limits<uint32_t>::max()};

};

/**@brief The directory for MetaVelvet's output next to Velvet's: Velvet's directory name with Velvet swapped for MetaVelvet
 *
 * Only the directory's own name is changed, "Velvet" becomes "MetaVelvet" and failing that "velvet" becomes "metavelvet",
 * and a name with neither gets "_MetaVelvet" added, so it's always a different directory from Velvet's. A trailing / is kept.
 *
 * @param velvetDir Velvet's output directory (setUp.pars_.directoryName_)
 * @return the MetaVelvet output directory
 */
inline bfs::path metaVelvetDirFromVelvetDir(const bfs::path & velvetDir){
	std::string dirStr = velvetDir.string();
	const bool trailingSlash = !dirStr.empty() && '/' == dirStr.back();
	while(dirStr.size() > 1 && '/' == dirStr.back()){
		dirStr.pop_back();
	}
	const bfs::path dir(dirStr);
	const std::string name = dir.filename().string();
	std::string metaName;
	if(std::string::npos != name.find("Velvet")){
		metaName = njh::replaceString(name, "Velvet", "MetaVelvet");
	}else if(std::string::npos != name.find("velvet")){
		metaName = njh::replaceString(name, "velvet", "metavelvet");
	}else{
		metaName = name + "_MetaVelvet";
	}
	std::string ret = (dir.parent_path() / metaName).string();
	if(trailingSlash){
		ret += "/";
	}
	return ret;
}

}  // namespace njhseq

