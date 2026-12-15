//
// Created by Nicholas Hathaway on 5/6/23.
//

#include "kmerSetExp.hpp"
#include <njhseq/objects/kmer/KmerUtils.hpp>
#include <njhseq/objects/kmer.h>


#include "elucidator/objects/MiscUtility/GenomeSeqSearch.hpp"

#include "elucidator/helpers/UniqueKmerSetHelper.hpp"

#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <njhseq/objects/BioDataObject/reading.hpp>
#include <njhseq/objects/BioDataObject/BioRecordsUtils/BedUtility.hpp>
#include <njhseq/objects/counters/DNABaseCounter.hpp>

namespace njhseq {



int kmerSetExpRunner::uniqKmersSetToFasta(const njh::progutils::CmdArgs & inputCommands){

	bfs::path countTable;
	bfs::path nonUniqueKmerTable;
	std::set<std::string> excludeSet{"genomeRest"};
	OutOptions outOpts;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Add unique kmers to set of already determined unique kmers";
	setUp.setOption(countTable, "--kmerTable", "unique kmer sets, 1)set,2)kmer", true);
	setUp.setOption(excludeSet, "--excludeSet", "do not write these kmers");


	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	njh::files::checkExistenceThrow(countTable, __PRETTY_FUNCTION__ );
	if(!nonUniqueKmerTable.empty()){
		njh::files::checkExistenceThrow(nonUniqueKmerTable, __PRETTY_FUNCTION__ );
	}

	uint32_t klen = 0;
	std::unordered_map<std::string, std::unordered_set<uint64_t>> uniqueKmersPerSet = KmerCollectionIO::readHashedCollections(
					countTable, klen);
	for (const auto &set: uniqueKmersPerSet) {
		if(njh::in(set.first, excludeSet)){
			continue;
		}
		const TwoBitKmerEncoder hasher(klen);
		bfs::path outFnp = set.first;
		if (!outOpts.outFilename_.empty()) {
			outFnp = njh::files::nameAppendBeforeExt(outOpts.outFilename_, set.first);
		}
		auto seqOutForSet = SeqIOOptions::genFastaOutGz(outFnp);
		seqOutForSet.out_.transferOverwriteOpts(outOpts);

		SeqOutput writer(seqOutForSet);
		writer.openOut();
		uint32_t kmerCount = 0;
		for(const auto & k : set.second){
			writer.write(seqInfo(estd::to_string(kmerCount), hasher.decode(k)));
			++kmerCount;
		}
	}
	return 0;
}

int kmerSetExpRunner::reportOnUniqKmersSet(const njh::progutils::CmdArgs & inputCommands){

	bfs::path countTable;
	bfs::path nonUniqueKmerTable;

	OutOptions outOpts;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Add unique kmers to set of already determined unique kmers";
	setUp.setOption(nonUniqueKmerTable, "--nonUniqueKmerTable", "non-unique Kmer Table, 1)set,2)kmer");
	setUp.setOption(countTable, "--countTable,--kmerTable", "unique kmer sets, 1)set,2)kmer", true);
	if (nonUniqueKmerTable.empty() && bfs::exists(njh::files::prependFileBasename(countTable, "nonUniqueKmers_"))) {
		nonUniqueKmerTable = njh::files::prependFileBasename(countTable, "nonUniqueKmers_");
	}
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	njh::files::checkExistenceThrow(countTable, __PRETTY_FUNCTION__ );
	if(!nonUniqueKmerTable.empty()){
		njh::files::checkExistenceThrow(nonUniqueKmerTable, __PRETTY_FUNCTION__ );
	}
	OutputStream out(outOpts);
	uint32_t klen = KmerCollectionIO::getKmerLength(countTable);
	std::unordered_map<std::string, std::unordered_set<uint64_t>> uniqueKmersPerSet = KmerCollectionIO::readHashedCollections(
					countTable);
	std::string nonUniqueRegionName = "NON_UNIQUE";
	std::unordered_set<uint64_t> nonUniqueKmersPerSet;
	if (!nonUniqueKmerTable.empty()) {
		nonUniqueKmersPerSet = KmerCollectionIO::readHashedKmers(nonUniqueKmerTable);
	}
	out << "set\tuniquerKmers" << std::endl;
	out << "klen\t" << klen << std::endl;
	auto setNames = njh::getSetOfMapKeys(uniqueKmersPerSet);
	for (const auto &setName: setNames) {
		out << setName << "\t" << uniqueKmersPerSet[setName].size() << std::endl;
	}
	out << nonUniqueRegionName << "\t" << nonUniqueKmersPerSet.size() << std::endl;
	return 0;
}

int kmerSetExpRunner::addToUniqKmersSet(const njh::progutils::CmdArgs & inputCommands){

	bfs::path countTable;
	bfs::path nonUniqueKmerTable;
	bool getRevComp = false;
	std::string inputRegionName;
	OutOptions outOpts;
	KmerGatherer::KmerGathererPars countPars;
	countPars.allUpper_ = false;
	countPars.entropyFilter_ = 0;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Add unique kmers to set of already determined unique kmers";
	setUp.setOption(nonUniqueKmerTable, "--nonUniqueKmerTable", "non-unique Kmer Table, 1)set,2)kmer");
	setUp.setOption(getRevComp, "--getRevComp", "Add Rev Comp kmers");
	countPars.noRevComp_ = !getRevComp;
	setUp.setOption(countPars.allowableCharacters_, "--allowableCharacters",
									"Only count kmers with these allowable Characters");
	setUp.setOption(countPars.entropyFilter_, "--entropyFilter", "entropy Filter cut off, exclusive, will only keep kmers above this entropy level");
	setUp.setOption(countPars.allUpper_, "--changeSeqsToUpper", "change all sequences to upper case, otherwise they will filter off");

	setUp.setOption(countTable, "--kmerTable,--countTable", "unique kmer sets, 1)set,2)kmer", true);
	if (nonUniqueKmerTable.empty() && bfs::exists(njh::files::prependFileBasename(countTable, "nonUniqueKmers_"))) {
		nonUniqueKmerTable = njh::files::prependFileBasename(countTable, "nonUniqueKmers_");
	}
	bfs::path kmerSetFnps;
	bool kmerSetFnpsSet = setUp.setOption(kmerSetFnps, "--kmerSetFnps", "kmer Set Fnps", false);

	setUp.setOption(inputRegionName, "--regionName", "region name for the input, can be a name already in --kmerTable", !kmerSetFnpsSet);
	setUp.processReadInNames(VecStr{"--fasta", "--fastagz", "--fastq", "--fastqgz"}, !kmerSetFnpsSet);


	setUp.processWritingOptions(outOpts);
	bfs::path nonUniqueOutputFnp = njh::files::prependFileBasename(outOpts.outName(), "nonUniqueKmers_");
	setUp.setOption(nonUniqueOutputFnp, "--nonUniqueOutputFnp", "non Unique Output Fnp");
	OutOptions nonUniqKmersOutOpts(nonUniqueOutputFnp);
	nonUniqKmersOutOpts.transferOverwriteOpts(outOpts);
	setUp.finishSetUp(std::cout);

	njh::files::checkExistenceThrow(countTable, __PRETTY_FUNCTION__ );
	if(!nonUniqueKmerTable.empty()){
		njh::files::checkExistenceThrow(nonUniqueKmerTable, __PRETTY_FUNCTION__ );
	}
	OutputStream out(outOpts);
	OutputStream nonUniqKmersOut(nonUniqKmersOutOpts);

	uint32_t klen = KmerCollectionIO::getKmerLength(countTable);
	std::unordered_map<std::string, std::unordered_set<uint64_t>> uniqueKmersPerSet = KmerCollectionIO::readHashedCollections(
					countTable);
	std::string nonUniqueRegionName = "NON_UNIQUE";
	std::unordered_set<uint64_t> nonUniqueKmersPerSet;
	if (!nonUniqueKmerTable.empty()) {
		nonUniqueKmersPerSet = KmerCollectionIO::readHashedKmers(nonUniqueKmerTable);
	}
	std::unordered_map<std::string, SeqIOOptions> inputAddingRegions;
	if (kmerSetFnpsSet) {
		table kmerSetFnpsTable(kmerSetFnps, "\t", true);
		kmerSetFnpsTable.checkForColumnsThrow(VecStr{"set", "fasta"}, __PRETTY_FUNCTION__);
		for (const auto & row : kmerSetFnpsTable) {
			inputAddingRegions[row[kmerSetFnpsTable.getColPos("set")]] = SeqIOOptions::genFastaIn(row[kmerSetFnpsTable.getColPos("fasta")]);
		}
	} else {
		inputAddingRegions[inputRegionName] = setUp.pars_.ioOptions_;
	}

	const TwoBitKmerEncoder hasher(klen);

	countPars.kmerLength_ = klen;
	KmerGatherer kGather(countPars);
	auto rawKmersPerInputPerSet = kGather.getFilteredHashedKmerCollectionsFromSeqInputs(inputAddingRegions);

	//filter for non-unique kmers between the input regions first
	std::unordered_map<std::string, std::unordered_set<uint64_t>> filt_rawKmersPerInputPerSet;
	for(const auto & kmerSet : rawKmersPerInputPerSet){
		for(const auto & kmer : kmerSet.second){
			bool pass = true;
			for(const auto & otherKmerSet : rawKmersPerInputPerSet){
				if(otherKmerSet.first != kmerSet.first){
					if(njh::in(kmer, otherKmerSet.second)){
						pass = false;
						nonUniqueKmersPerSet.emplace(kmer);
						break;
					}
					if (countPars.noRevComp_) {
						auto revCompKmerHash = hasher.revComp(kmer);
						if(njh::in(revCompKmerHash, otherKmerSet.second)){
							pass = false;
							//putting the revCompHash in but could also consider placing the original kmer too
							nonUniqueKmersPerSet.emplace(revCompKmerHash);
							nonUniqueKmersPerSet.emplace(kmer);
							break;
						}
					}
				}
			}
			if(pass){
				filt_rawKmersPerInputPerSet[kmerSet.first].emplace(kmer);
			}
		}
	}

	std::unordered_map<std::string, std::unordered_set<uint64_t>> outputUniqueKmersPerSet;


	//filter the new kmers against the already determined non-unique kmers
	for (const auto & kmerSet : filt_rawKmersPerInputPerSet) {
		for (const auto finalNewKmer: kmerSet.second) {
			bool pass = true;
			if (njh::in(finalNewKmer, nonUniqueKmersPerSet)) {
				pass = false;
			} else {
				//check against the other kmer sets
				for (const auto &set: uniqueKmersPerSet) {
					if (set.first == kmerSet.first) {
						continue;
					}
					if (njh::in(finalNewKmer, set.second)) {
						pass = false;
						nonUniqueKmersPerSet.emplace(finalNewKmer);
						break;
					}
					if (countPars.noRevComp_) {
						auto finalNewKmerRevComp = hasher.revComp(finalNewKmer);
						if (njh::in(finalNewKmerRevComp, set.second)) {
							pass = false;
							nonUniqueKmersPerSet.emplace(finalNewKmerRevComp);
							nonUniqueKmersPerSet.emplace(finalNewKmer);
							break;
						}
					}
				}
			}
			if (pass) {
				outputUniqueKmersPerSet[kmerSet.first].emplace(finalNewKmer);
			}
		}
	}

	//already determined unique kmers stay unique only if no other input region has them on either strand
	for (const auto &set: uniqueKmersPerSet) {
		for(const auto & finalKmer : set.second){
			auto finalKmerRevComp = hasher.revComp(finalKmer);
			bool pass = true;
			for (const auto & kmerSet : rawKmersPerInputPerSet) {
				if (set.first == kmerSet.first) {
					continue;
				}
				if(njh::in(finalKmer, kmerSet.second) || njh::in(finalKmerRevComp, kmerSet.second)) {
					pass = false;
					break;
				}
			}
			if (pass) {
				outputUniqueKmersPerSet[set.first].emplace(finalKmer);
			} else {
				nonUniqueKmersPerSet.emplace(finalKmerRevComp);
				nonUniqueKmersPerSet.emplace(finalKmer);
			}
		}
	}

	KmerCollectionIO::writeHashedCollections(out, outputUniqueKmersPerSet, klen);
	KmerCollectionIO::writeHashedCollection(nonUniqKmersOut, nonUniqueRegionName, nonUniqueKmersPerSet, klen);
	return 0;
}

int kmerSetExpRunner::findUniqKmersFromGenomeSubRegionsMultiple(const njh::progutils::CmdArgs & inputCommands){
	std::string nonUniqueRegionName = "NON_UNIQUE";
	KmerGatherer::KmerGathererPars countPars;
	countPars.entropyFilter_ = 0;
	countPars.kmerLengthForEntropyCalc_ = 2;
	bfs::path genomeFnp;
	bfs::path regionTableFnp;
	bool getReverseCompOfInputRegions = false;
	bool getReverseCompOfGenomeRegions = false;
	bool separateGenomeOutput = false;
	bool doNotWriteOutSeparateGenome = false;
	bool gatherRestOfGenomeInOneGo = false;
	OutOptions outOpts;
	bool filterGenomeRestForEntropyToo = false;
	uint32_t expand = 0;
	std::string lower = "upper";
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Get the unique kmers that appear within the bed region compared to the rest of the genome";
	setUp.setOption(expand, "--expand", "expand this amount out around the regions when creating the rest of genome unique kmers");
	setUp.setOption(filterGenomeRestForEntropyToo, "--filterGenomeRestForEntropyToo", "filter Genome Rest For low Entropy kmers Too");
	setUp.setOption(lower, "--lowerCaseHandling", "lower Case Handling, if this is set to upper than the bed regions, the rest of the genome and the --kmerSetFnps inputs will be changed to upper case, otherwise lower case bases will be left as is unless --changeSeqsToUpper is set");

	setUp.setOption(genomeFnp, "--genomeFnp", "genome file to extract from, a .2bit file needs to exist for the supplied genome", true);
	setUp.setOption(regionTableFnp, "--bedFnp", "sub regions to extract to compare to the rest of the genome", true);
	bfs::path kmerSetFnps;
	bool kmerSetFnpsSet = setUp.setOption(kmerSetFnps, "--kmerSetFnps", "kmer Set Fnps", false);

	setUp.setOption(gatherRestOfGenomeInOneGo, "--gatherRestOfGenomeInOneGo", "gather Rest Of Genome In One Go, can be memory expensive depending on genome");

	setUp.setOption(getReverseCompOfInputRegions, "--getReverseCompOfInputRegions", "get Reverse Comp Of Input Regions");
	setUp.setOption(getReverseCompOfGenomeRegions, "--getReverseCompOfGenomeRegions", "get Reverse Comp Of Genome Regions");

	setUp.processWritingOptions(outOpts);
	// --dout writes a directory: the k-mer tables plus the regions and sequences each set was built from
	setUp.processDirectoryOutputName(false);
	const bool directoryOutput = setUp.commands_.hasFlagCaseInsenNoDash("--dout");
	const std::string dirKmerTableName = "kmerSets.tsv.gz";
	if (directoryOutput) {
		if (setUp.commands_.hasFlagCaseInsenNoDash("--out")) {
			setUp.failed_ = true;
			setUp.addWarning("use either --out or --dout, not both");
		}
		outOpts = OutOptions(njh::files::make_path(setUp.pars_.directoryName_, dirKmerTableName));
		outOpts.overWriteFile_ = true;
	}
	bfs::path nonUniqueOutputFnp = njh::files::prependFileBasename(outOpts.outName(), "nonUniqueKmers_");
	setUp.setOption(nonUniqueOutputFnp, "--nonUniqueOutputFnp", "non Unique Output Fnp");
	OutOptions nonUniqKmersOutOpts(nonUniqueOutputFnp);
	nonUniqKmersOutOpts.transferOverwriteOpts(outOpts);

	bfs::path restOfGenomeKmersOutputFnp = njh::files::prependFileBasename(outOpts.outName(), "restOfGenomeKmers_");
	setUp.setOption(doNotWriteOutSeparateGenome, "--doNotWriteOutSeparateGenome", "do Not Write Out Separate Genome");
	if(setUp.setOption(separateGenomeOutput, "--separateGenomeOutput", "create a separate file for the genome output")) {
		setUp.setOption(restOfGenomeKmersOutputFnp, "--restGenomeOutputFnp", "rest of genome Output Fnp");
	}
	OutOptions restOfGenomeKmersOutOpts(restOfGenomeKmersOutputFnp);
	restOfGenomeKmersOutOpts.transferOverwriteOpts(outOpts);
	std::string restOfGenomeRegionName = "genomeRest";
	setUp.setOption(restOfGenomeRegionName, "--restOfGenomeRegionName", "rest of genome kmer set name");
	if(njh::containsSpecialChars(restOfGenomeRegionName)){
		setUp.failed_ = true;
		setUp.addWarning("restOfGenomeRegionName can't have special characters");
	}
	if(njh::strHasWhitesapce(restOfGenomeRegionName)){
		setUp.failed_ = true;
		setUp.addWarning("restOfGenomeRegionName can't have whitespace characters");
	}

	setUp.setOption(nonUniqueRegionName, "--nonUniqueRegionName", "non unique kmer set name");
	if(njh::containsSpecialChars(nonUniqueRegionName)){
		setUp.failed_ = true;
		setUp.addWarning("nonUniqueRegionName can't have special characters");
	}
	if(njh::strHasWhitesapce(nonUniqueRegionName)){
		setUp.failed_ = true;
		setUp.addWarning("nonUniqueRegionName can't have whitespace characters");
	}
	countPars.setOptions(setUp);
	setUp.finishSetUp(std::cout);
	if (directoryOutput) {
		setUp.startARunLog(setUp.pars_.directoryName_);
	}

	//set up 2bit file
	bfs::path genome2bitFnp = bfs::path(genomeFnp).replace_extension("").string() + ".2bit";
	njh::files::checkExistenceThrow(genome2bitFnp, __PRETTY_FUNCTION__ );
	TwoBit::TwoBitFile tReader(genome2bitFnp);
	auto chromLengths = tReader.getSeqLens();

	std::unordered_map<std::string, std::vector<std::shared_ptr<Bed6RecordCore>>> allBedsByRegion;
	//get input regions
	std::vector<std::shared_ptr<Bed6RecordCore>> allBeds;
	table regionTab(regionTableFnp, "\t", true);
	regionTab.checkForColumnsThrow(VecStr{"set", "bed"},__PRETTY_FUNCTION__ );
	{
		auto setColPos = regionTab.getColPos("set");
		auto bedColPos = regionTab.getColPos("bed");
		VecStr warnings;
		for(const auto & row : regionTab){
			auto regionName = row[setColPos];
			if(njh::containsSpecialChars(regionName)){
				warnings.emplace_back("region name can't have special characters");
			}
			if(njh::strHasWhitesapce(regionName)){
				warnings.emplace_back("region name can't have whitespace characters");
			}
			if(njh::in(regionName, allBedsByRegion)){
				warnings.emplace_back(njh::pasteAsStr("set name : " , regionName, " already read in"));
			}
			auto currentBeds = getBeds(row[bedColPos]);
			allBedsByRegion[regionName] = currentBeds;
			njh::addOtherVec(allBeds, currentBeds);
		}
		if(!warnings.empty()){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error: "  << "\n";
			ss << njh::conToStr(warnings, "\n");
			throw std::runtime_error{ss.str()};
		}
	}

	BedUtility::coordSort(allBeds);

	////check in put
	////// check for overlapping
	VecStr overlappingRegionWarnings;
	if(allBeds.size() > 1){
		for(const auto pos : iter::range(1UL, allBeds.size())){
			if(allBeds[pos]->overlaps(*allBeds[pos - 1], countPars.kmerLength_)){
				overlappingRegionWarnings.emplace_back(njh::pasteAsStr(allBeds[pos]->name_, " overlaps ", allBeds[pos - 1]->name_));
			}
		}
	}
	if(!overlappingRegionWarnings.empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "found the following overlaps" << "\n";
		ss << njh::conToStr(overlappingRegionWarnings, "\n") << "\n";
		throw std::runtime_error{ss.str()};
	}

	////// chroms
	VecStr chromsDoNotExist;
	for(const auto & b : allBeds){
		if(!njh::in(b->chrom_, chromLengths)){
			chromsDoNotExist.emplace_back(b->chrom_);
		}
	}
	njh::sort(chromsDoNotExist);
	if(!chromsDoNotExist.empty()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "the following chroms could not be found within " << genome2bitFnp << "\n";
		ss << njh::conToStr(chromsDoNotExist, ", ") << "\n";
		throw std::runtime_error{ss.str()};
	}
	std::unordered_map<std::string, std::vector<std::shared_ptr<Bed6RecordCore>>> bedsByChromForSubstracting;

	std::vector<std::shared_ptr<Bed6RecordCore>> allBedsForSubtracting;
	for (const auto &region: allBeds) {
		Bed6RecordCore regionToAdd = *region;
		if (expand > 0) {
			BedUtility::extendLeftRight(regionToAdd, expand, expand, chromLengths.at(regionToAdd.chrom_));
		}
		if (!allBedsForSubtracting.empty() && allBedsForSubtracting.back()->overlaps(regionToAdd, 1)) {
			allBedsForSubtracting.back()->chromEnd_ = std::max(allBedsForSubtracting.back()->chromEnd_,
																												 regionToAdd.chromEnd_);
		} else {
			allBedsForSubtracting.emplace_back(std::make_shared<Bed6RecordCore>(regionToAdd));
		}
	}

	for(const auto & bedRegion : allBedsForSubtracting){
		bedsByChromForSubstracting[bedRegion->chrom_].emplace_back(bedRegion);
	}

	//// subtract region to create other regions
	std::vector<Bed6RecordCore> inbetweenRegions;
	for (const auto &chromKey: njh::getSetOfMapKeys(chromLengths)) {

		if (njh::in(chromKey, bedsByChromForSubstracting)) {
			//add front
			if (0 != bedsByChromForSubstracting[chromKey].front()->chromStart_) {
				inbetweenRegions.emplace_back(chromKey, 0, bedsByChromForSubstracting[chromKey].front()->chromStart_,
																			njh::pasteAsStr(chromKey, "-", 0, "-",
																											bedsByChromForSubstracting[chromKey].front()->chromStart_),
																			bedsByChromForSubstracting[chromKey].front()->chromStart_, '+');
			}
			if(bedsByChromForSubstracting[chromKey].size() > 1){
				for(const auto pos : iter::range(bedsByChromForSubstracting[chromKey].size() - 1)){

					auto start = bedsByChromForSubstracting[chromKey][pos]->chromEnd_;
					auto end = bedsByChromForSubstracting[chromKey][pos + 1]->chromStart_;
					//extend k - 1 into both regions, stopping at the chromosome ends, to include kmers spanning the boundaries
					start = start + 1 >= countPars.kmerLength_ ? start + 1 - countPars.kmerLength_ : 0;
					end = std::min<decltype(end)>(end + countPars.kmerLength_ - 1, chromLengths[chromKey]);
					if(start != end){
						inbetweenRegions.emplace_back(chromKey, start, end,
																					njh::pasteAsStr(chromKey, "-", start, "-", end),
																					end - start, '+');
					}
				}
			}
			//add back
			if (chromLengths[chromKey] != bedsByChromForSubstracting[chromKey].back()->chromEnd_) {
				inbetweenRegions.emplace_back(chromKey, bedsByChromForSubstracting[chromKey].back()->chromEnd_, chromLengths[chromKey],
																			njh::pasteAsStr(chromKey, "-", bedsByChromForSubstracting[chromKey].back()->chromEnd_, "-",
																											chromLengths[chromKey]),
																			chromLengths[chromKey] - bedsByChromForSubstracting[chromKey].back()->chromEnd_, '+');
			}
		} else {
			//no bed regions for this chrom
			inbetweenRegions.emplace_back(chromKey, 0, chromLengths[chromKey], chromKey, chromLengths[chromKey], '+');
		}
	}

	//// output
	OutputStream out(outOpts);

	OutputStream nonUniqKmersOut(nonUniqKmersOutOpts);
	//OutputStream restOfGenomeKmersOut(restOfGenomeKmersOutOpts);
	OutputStreamWrap restOfGenomeKmersOut(restOfGenomeKmersOutOpts);
	if(!doNotWriteOutSeparateGenome && separateGenomeOutput){
		restOfGenomeKmersOut.openOut();
	}
	std::set<uint64_t> nonUniqueKmers;
	std::set<uint64_t> restOfGenomeUniqueKmers;
	//// hasher
	const TwoBitKmerEncoder hasher(countPars.kmerLength_);
	//upper case the bed regions, the rest of the genome and the --kmerSetFnps inputs if either --lowerCaseHandling upper or --changeSeqsToUpper is set
	const bool upperCase = "upper" == lower || countPars.allUpper_;
	KmerGatherer::KmerGathererPars inputPars = countPars;
	inputPars.noRevComp_ = !getReverseCompOfInputRegions;
	inputPars.allUpper_ = upperCase;
	KmerGatherer inputGather(inputPars);
	//// get kmers for input bed regions
	std::map<std::string, std::set<uint64_t>> rawKmersPerInput;
	for (const auto &regionBeds: allBedsByRegion) {
		for (const auto &region: regionBeds.second) {
			if(region->length() >=countPars.kmerLength_){
				auto currentSeq = GenomicRegion(*region).extractSeq(tReader);
				if(upperCase){
					njh::strToUpper(currentSeq.seq_);
				}
				inputGather.addFilteredHashedKmers(currentSeq.seq_, rawKmersPerInput[regionBeds.first]);
			}
		}
	}

	if (kmerSetFnpsSet) {
		std::unordered_map<std::string, SeqIOOptions> inputAddingRegions;
		table kmerSetFnpsTable(kmerSetFnps, "\t", true);
		kmerSetFnpsTable.checkForColumnsThrow(VecStr{"set", "fasta"}, __PRETTY_FUNCTION__);
		for (const auto & row : kmerSetFnpsTable) {
			inputAddingRegions[row[kmerSetFnpsTable.getColPos("set")]] = SeqIOOptions::genFastaIn(row[kmerSetFnpsTable.getColPos("fasta")]);
		}
		for (const auto & inputKmers : inputGather.getFilteredHashedKmerCollectionsFromSeqInputs(inputAddingRegions)) {
			rawKmersPerInput[inputKmers.first].insert(inputKmers.second.begin(), inputKmers.second.end());
		}
	}

	std::map<std::string, std::set<uint64_t>> finalKmersPerInput;

	//initial filter to other groups
	if (rawKmersPerInput.size() <= 1) {
		finalKmersPerInput = rawKmersPerInput;
	} else {
		for(const auto & kmerSet : rawKmersPerInput){
			for(const auto & kmer : kmerSet.second){
				bool pass = true;
				for(const auto & otherKmerSet : rawKmersPerInput){
					if(otherKmerSet.first != kmerSet.first){
						if(njh::in(kmer, otherKmerSet.second)){
							pass = false;
							nonUniqueKmers.emplace(kmer);
							break;
						}
						if (!getReverseCompOfInputRegions) {
							auto revCompKmerHash = hasher.revComp(kmer);
							if(njh::in(revCompKmerHash, otherKmerSet.second)){
								pass = false;
								//putting the revCompHash in but could also consider placing the original kmer too
								nonUniqueKmers.emplace(revCompKmerHash);
								nonUniqueKmers.emplace(kmer);
								break;
							}
						}
					}
				}
				if(pass){
					finalKmersPerInput[kmerSet.first].emplace(kmer);
				}
			}
		}
	}

	//// get kmers for the rest of the genome
	KmerGatherer::KmerGathererPars genomePars = countPars;
	if (!filterGenomeRestForEntropyToo) {
		genomePars.entropyFilter_ = 0;
	}
	KmerGatherer genomeGather(genomePars);

	if (gatherRestOfGenomeInOneGo) {
		std::set<uint64_t> kmersPerInbetween;
		std::set<uint64_t> kmersPerInbetween_revCompForFiltering;
		if(setUp.pars_.verbose_){
			for(const auto & finalKmerSet : finalKmersPerInput){
				std::cout << "\t" << "prior to filter for set: " << finalKmerSet.first  << " " << finalKmerSet.second.size() << std::endl;
			}
			std::cout << "\t" << "nonUniqueKmers: " << nonUniqueKmers.size()  << std::endl;
			if(!doNotWriteOutSeparateGenome){
				std::cout << "\t" << "restOfGenomeUniqueKmers: " << restOfGenomeUniqueKmers.size() << std::endl << std::endl;
			}
		}
		for(const auto & region : inbetweenRegions){
			if(region.length()>=countPars.kmerLength_){
				auto currentSeq = GenomicRegion(region).extractSeq(tReader);
				if(upperCase){
					njh::strToUpper(currentSeq.seq_);
				}
				genomeGather.addFilteredHashedKmers(currentSeq.seq_, kmersPerInbetween,
						getReverseCompOfGenomeRegions ? kmersPerInbetween : kmersPerInbetween_revCompForFiltering);
			}
		}

		//filter kmers
		std::map<std::string, std::set<uint64_t> > filterKmers;
		for (const auto &finalKmerSet: finalKmersPerInput) {
			std::vector<uint64_t> uniqueTo_finalKmerSet;
			uniqueTo_finalKmerSet.reserve(finalKmerSet.second.size());
			std::vector<uint64_t> uniqueTo_kmersPerInbetween;
			uniqueTo_kmersPerInbetween.reserve(kmersPerInbetween.size());
			std::vector<uint64_t> shared;
			njh::decompose_sets(finalKmerSet.second.begin(), finalKmerSet.second.end(),
													kmersPerInbetween.begin(), kmersPerInbetween.end(),
													std::back_inserter(uniqueTo_finalKmerSet),
													std::back_inserter(uniqueTo_kmersPerInbetween),
													std::back_inserter(shared));
			if (!getReverseCompOfGenomeRegions && !getReverseCompOfInputRegions) {
				// did not get reverse complement of rest of genome or the input so have to make sure the kmers of
				// the input set are not in the reverse complement of the genome
				std::vector<uint64_t> uniqueTo_finalKmerSet_again;
				uniqueTo_finalKmerSet_again.reserve(uniqueTo_finalKmerSet.size());
				std::vector<uint64_t> uniqueTo_kmersPerInbetween_revCompForFiltering;
				uniqueTo_kmersPerInbetween_revCompForFiltering.reserve(kmersPerInbetween_revCompForFiltering.size());
				//now the non-unique kmers to the whole genome reverse complement gets added to the shared vector again
				njh::decompose_sets(finalKmerSet.second.begin(), finalKmerSet.second.end(),
										kmersPerInbetween_revCompForFiltering.begin(), kmersPerInbetween_revCompForFiltering.end(),
										std::back_inserter(uniqueTo_finalKmerSet_again),
										std::back_inserter(uniqueTo_kmersPerInbetween_revCompForFiltering),
										std::back_inserter(shared));
				uniqueTo_finalKmerSet = uniqueTo_finalKmerSet_again;
			}
			//make sure to add the reverse complement of the shared kmer as well, this will handle when the reverse complement
			//wasn't gotten for either the input or the rest of the genome
			for (const auto k : shared) {
				nonUniqueKmers.emplace(k);
				nonUniqueKmers.emplace(hasher.revComp(k));
			}
			for(const auto & finalKmer: uniqueTo_finalKmerSet){
				if(!njh::in(finalKmer, nonUniqueKmers)){
					filterKmers[finalKmerSet.first].emplace(finalKmer);
				}
			}
		}
		finalKmersPerInput = std::move(filterKmers);

		if(!doNotWriteOutSeparateGenome){
			for(const auto & finalKmer: kmersPerInbetween){
				if(!njh::in(finalKmer, nonUniqueKmers)){
					restOfGenomeUniqueKmers.emplace(finalKmer);
				}
			}
		}

		if(setUp.pars_.verbose_){
			for(const auto & finalKmerSet : finalKmersPerInput){
				std::cout << "\t" << "set: " << finalKmerSet.first  << " " << finalKmerSet.second.size() << std::endl;
			}
			std::cout << "\t" << "nonUniqueKmers: " << nonUniqueKmers.size()  << std::endl;
			if(!doNotWriteOutSeparateGenome){
				std::cout << "\t" << "restOfGenomeUniqueKmers: " << restOfGenomeUniqueKmers.size() << std::endl << std::endl;
			}
		}
	} else {
		// The regions are independent: a set k-mer is dropped if it (or, when no reverse complements were gathered,
		// its reverse complement) is anywhere in the rest of the genome, and a genome k-mer is kept unless it ends
		// up non-unique, which does not depend on the order the regions are seen in. So gather each region's
		// k-mers in parallel, note the set k-mers it shares, and filter once at the end.
		const bool checkRevComp = !getReverseCompOfGenomeRegions && !getReverseCompOfInputRegions;
		std::unordered_set<uint64_t> allSetKmers;
		for (const auto &finalKmerSet: finalKmersPerInput) {
			allSetKmers.insert(finalKmerSet.second.begin(), finalKmerSet.second.end());
		}
		std::vector<Bed6RecordCore> regionsToScan;
		for (const auto &region: inbetweenRegions) {
			if (region.length() >= countPars.kmerLength_) {
				regionsToScan.emplace_back(region);
			}
		}
		njh::concurrent::LockableQueue<Bed6RecordCore> regionQueue(regionsToScan);
		std::vector<uint64_t> genomeKmers;
		std::vector<uint64_t> sharedSetKmers;
		std::mutex mut;
		std::function<void()> scanRegions = [&]() {
			TwoBit::TwoBitFile threadReader(genome2bitFnp);
			std::vector<uint64_t> localGenome;
			std::vector<uint64_t> localShared;
			Bed6RecordCore region;
			while (regionQueue.getVal(region)) {
				std::unordered_set<uint64_t> kmersPerInbetween;
				std::unordered_set<uint64_t> kmersPerInbetween_revCompForFiltering;
				auto currentSeq = GenomicRegion(region).extractSeq(threadReader);
				if (upperCase) {
					njh::strToUpper(currentSeq.seq_);
				}
				genomeGather.addFilteredHashedKmers(currentSeq.seq_, kmersPerInbetween,
						getReverseCompOfGenomeRegions ? kmersPerInbetween : kmersPerInbetween_revCompForFiltering);
				for (const auto k: kmersPerInbetween) {
					if (njh::in(k, allSetKmers)) {
						localShared.emplace_back(k);
					}
				}
				if (checkRevComp) {
					for (const auto k: kmersPerInbetween_revCompForFiltering) {
						if (njh::in(k, allSetKmers)) {
							localShared.emplace_back(k);
						}
					}
				}
				if (!doNotWriteOutSeparateGenome) {
					localGenome.insert(localGenome.end(), kmersPerInbetween.begin(), kmersPerInbetween.end());
				}
			}
			std::lock_guard<std::mutex> lock(mut);
			genomeKmers.insert(genomeKmers.end(), localGenome.begin(), localGenome.end());
			sharedSetKmers.insert(sharedSetKmers.end(), localShared.begin(), localShared.end());
		};
		njh::concurrent::runVoidFunctionThreaded(scanRegions, countPars.numThreads_);

		//make sure to add the reverse complement of the shared kmer as well, this will handle when the reverse complement
		//wasn't gotten for either the input or the rest of the genome
		for (const auto k: sharedSetKmers) {
			nonUniqueKmers.emplace(k);
			nonUniqueKmers.emplace(hasher.revComp(k));
		}
		std::map<std::string, std::set<uint64_t> > filterKmers;
		for (const auto &finalKmerSet: finalKmersPerInput) {
			for (const auto &finalKmer: finalKmerSet.second) {
				if (!njh::in(finalKmer, nonUniqueKmers)) {
					filterKmers[finalKmerSet.first].emplace_hint(filterKmers[finalKmerSet.first].end(), finalKmer);
				}
			}
		}
		finalKmersPerInput = std::move(filterKmers);
		if (!doNotWriteOutSeparateGenome) {
			njh::sort(genomeKmers);
			genomeKmers.erase(std::unique(genomeKmers.begin(), genomeKmers.end()), genomeKmers.end());
			for (const auto k: genomeKmers) {
				if (!njh::in(k, nonUniqueKmers)) {
					restOfGenomeUniqueKmers.emplace_hint(restOfGenomeUniqueKmers.end(), k);
				}
			}
		}
		if (setUp.pars_.verbose_) {
			for (const auto &finalKmerSet: finalKmersPerInput) {
				std::cout << "\t" << "set: " << finalKmerSet.first << " " << finalKmerSet.second.size() << std::endl;
			}
			std::cout << "\t" << "nonUniqueKmers: " << nonUniqueKmers.size() << std::endl;
			if (!doNotWriteOutSeparateGenome) {
				std::cout << "\t" << "restOfGenomeUniqueKmers: " << restOfGenomeUniqueKmers.size() << std::endl << std::endl;
			}
		}
	}


	if(!doNotWriteOutSeparateGenome){
		if(separateGenomeOutput){
			KmerCollectionIO::writeHashedCollection(*restOfGenomeKmersOut.out_, restOfGenomeRegionName, restOfGenomeUniqueKmers, countPars.kmerLength_);
		} else {
			KmerCollectionIO::writeHashedCollection(out, restOfGenomeRegionName, restOfGenomeUniqueKmers, countPars.kmerLength_);
		}
	}
	KmerCollectionIO::writeHashedCollections(out, finalKmersPerInput, countPars.kmerLength_);
	KmerCollectionIO::writeHashedCollection(nonUniqKmersOut, nonUniqueRegionName, nonUniqueKmers, countPars.kmerLength_);

	if (directoryOutput) {
		// beds/<set>.bed, refs/<set>.fasta (the set's regions, strand applied, then any --kmerSetFnps sequences),
		// regions.tsv (the input table pointing at beds/) and setInfo.tsv
		const auto bedsDir = njh::files::make_path(setUp.pars_.directoryName_, "beds");
		const auto refsDir = njh::files::make_path(setUp.pars_.directoryName_, "refs");
		njh::files::makeDirP(njh::files::MkdirPar(bedsDir));
		njh::files::makeDirP(njh::files::MkdirPar(refsDir));
		struct SetSeqInfo {
			uint32_t regions = 0;
			uint32_t seqs = 0;
			uint64_t bases = 0;
		};
		std::map<std::string, SetSeqInfo> setSeqInfos;
		std::map<std::string, std::vector<seqInfo>> setSeqs;
		for (const auto &regionBeds: allBedsByRegion) {
			OutputStream bedOut(njh::files::make_path(bedsDir, regionBeds.first + ".bed"));
			for (const auto &region: regionBeds.second) {
				bedOut << region->toDelimStrWithExtra() << "\n";
				auto seq = GenomicRegion(*region).extractSeq(tReader);
				if (upperCase) {
					njh::strToUpper(seq.seq_);
				}
				setSeqs[regionBeds.first].emplace_back(seq);
			}
			setSeqInfos[regionBeds.first].regions = regionBeds.second.size();
		}
		if (kmerSetFnpsSet) {
			table kmerSetFnpsTable(kmerSetFnps, "\t", true);
			for (const auto &row: kmerSetFnpsTable) {
				SeqInput reader(SeqIOOptions::genFastaIn(row[kmerSetFnpsTable.getColPos("fasta")]));
				reader.openIn();
				seqInfo seq;
				while (reader.readNextRead(seq)) {
					if (upperCase) {
						njh::strToUpper(seq.seq_);
					}
					setSeqs[row[kmerSetFnpsTable.getColPos("set")]].emplace_back(seq);
				}
			}
		}
		for (const auto &set: setSeqs) {
			OutputStream refOut(njh::files::make_path(refsDir, set.first + ".fasta"));
			for (const auto &seq: set.second) {
				refOut << ">" << seq.name_ << "\n" << seq.seq_ << "\n";
				++setSeqInfos[set.first].seqs;
				setSeqInfos[set.first].bases += seq.seq_.size();
			}
		}
		{
			OutputStream regionsOut(njh::files::make_path(setUp.pars_.directoryName_, "regions.tsv"));
			auto columnNames = regionTab.columnNames_;
			const bool addOriginal = !njh::in(std::string("original_bed"), columnNames);
			if (addOriginal) {
				columnNames.emplace_back("original_bed");
			}
			regionsOut << njh::conToStr(columnNames, "\t") << "\n";
			const auto setColPos = regionTab.getColPos("set");
			const auto bedColPos = regionTab.getColPos("bed");
			for (auto row: regionTab) {
				const auto originalBed = row[bedColPos];
				row[bedColPos] = njh::pasteAsStr("beds/", row[setColPos], ".bed");
				if (addOriginal) {
					row.emplace_back(originalBed);
				}
				regionsOut << njh::conToStr(row, "\t") << "\n";
			}
		}
		{
			OutputStream infoOut(njh::files::make_path(setUp.pars_.directoryName_, "setInfo.tsv"));
			infoOut << "set\tregions\trefSeqs\trefBases\tuniqueKmers" << "\n";
			for (const auto &info: setSeqInfos) {
				const auto kmers = njh::in(info.first, finalKmersPerInput) ? finalKmersPerInput.at(info.first).size() : 0;
				infoOut << info.first
								<< "\t" << info.second.regions
								<< "\t" << info.second.seqs
								<< "\t" << info.second.bases
								<< "\t" << kmers << "\n";
			}
		}
	}
	return 0;
}

}  //namespace njhseq

