/*
 * kmerSetExp_buildSpeciesKmerDb.cpp
 *
 *  Created on: Dec 1, 2026
 *      Author: nick
 */

#include "kmerSetExp.hpp"

#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <njhseq/objects/kmer/TwoBitKmerEncoder.hpp>
#include <njhseq/IO/OutputStream.hpp>
#include <njhseq/programUtils/seqSetUp.hpp>
#include <njhcpp/concurrency.h>

#include "elucidator/objects/SortedKmers/SortedKmers.hpp"

namespace njhseq {

int kmerSetExpRunner::writeSortedKmers(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path fasta;
	bfs::path outFnp;
	uint32_t klen = 31;
	uint32_t numThreads = 1;
	bool overWrite = false;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write the sorted, unique canonical k-mers of a fasta as a binary sorted k-mer file "
			"(plus <out>.json describing it), the input to buildSpeciesKmerDb";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --fasta allPf.fasta --kmerLength 31 --out allPf.k31.kmers --numThreads 8");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(fasta, "--fasta", "Fasta (or .fasta.gz) to take k-mers from", true);
	setUp.setOption(outFnp, "--out", "Output sorted k-mer file", true);
	setUp.setOption(klen, "--kmerLength", "k-mer length, 1 to 32");
	setUp.setOption(numThreads, "--numThreads", "Number of threads for sorting");
	setUp.setOption(overWrite, "--overWrite", "Overwrite the output if it exists");
	setUp.finishSetUp(std::cout);

	const auto jsonFnp = bfs::path(outFnp.string() + ".json");
	if (!overWrite && (bfs::exists(outFnp) || bfs::exists(jsonFnp))) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, " << outFnp << " or " << jsonFnp << " already exists, use --overWrite\n";
		throw std::runtime_error{ss.str()};
	}
	njh::stopWatch watch;
	uint64_t kmerPositions = 0;
	const auto codes = sortedCanonicalKmersFromFasta(fasta, klen, numThreads, kmerPositions);
	SortedKmerFile::write(outFnp, klen, SortedKmerFile::canonicalFlag, codes, overWrite);

	Json::Value info;
	info["fasta"] = bfs::absolute(fasta).string();
	info["kmerLength"] = klen;
	info["canonical"] = true;
	info["kmerPositions"] = njh::json::toJson(kmerPositions);
	info["distinctKmers"] = njh::json::toJson(static_cast<uint64_t>(codes.size()));
	OutOptions jsonOpts(jsonFnp);
	jsonOpts.overWriteFile_ = overWrite;
	OutputStream jsonOut(jsonOpts);
	jsonOut << info << std::endl;
	if (setUp.pars_.verbose_) {
		std::cout << fasta << ": " << kmerPositions << " k-mer positions, " << codes.size() << " distinct canonical "
				<< klen << "-mers, " << watch.totalTime() << "s" << std::endl;
	}
	return 0;
}

namespace {

enum class SetRowRole : uint8_t { content, core, subset };

struct SetRow {
	std::string set;
	SetRowRole role{SetRowRole::content};
	std::string name;
	bfs::path kmers;
	uint32_t setIdx{0};
	uint32_t subsetIdx{0};
	SortedKmerFile::Header header;
};

struct KmerSet {
	std::string name;
	bool background{false};
	uint32_t coreRows{0};
	VecStr subsets;

	uint64_t contentKmers{0}; /**< distinct k-mers in the set's content rows */
	uint64_t unique{0}; /**< in no other set's content */
	uint64_t uniqueCore{0};
	std::vector<uint64_t> uniqueInSubset;
	uint64_t sampled{0};
	uint64_t removedSubstitution{0};
	uint64_t removedReadDeletion{0};
	uint64_t removedReadInsertion{0};
	uint64_t final{0};
	uint64_t finalCore{0};
	std::vector<uint64_t> finalInSubset;
};

struct Candidate {
	uint64_t code;
	uint32_t subsetBits;
	uint16_t setIdx;
	bool core;
};

}  // namespace

int kmerSetExpRunner::buildSpeciesKmerDb(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path setsFnp;
	std::set<std::string> backgroundSets{"human"};
	uint64_t sampleEvery = 10;
	bool noEditFilter = false;
	bool noTextTable = false;
	uint32_t numThreads = 1;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Build per-set unique k-mer tables from sorted k-mer files (see writeSortedKmers). A set's "
			"k-mers are those in its content rows that are in no other set's content rows; they are sampled by hash "
			"(keep if mix(code) % sampleEvery == 0) and kept only if no k-mer of another set is one edit away (a "
			"substitution, or an indel in the read). Core rows mark the k-mers found in every core assembly of a set, "
			"subset rows (e.g. mito, apicoplast) mark the k-mers in that subset. Background sets (e.g. human) only "
			"exclude k-mers, no table is written for them";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --sets sets.tsv --backgroundSets human --sampleEvery 10 --dout speciesDb --numThreads 16");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(setsFnp, "--sets", "Table with header, columns: set, role (content, core or subset), name (the "
			"assembly, or the subset's name), kmers (a writeSortedKmers file)", true);
	setUp.setOption(backgroundSets, "--backgroundSets", "Sets that only exclude k-mers from the other sets");
	setUp.setOption(sampleEvery, "--sampleEvery", "Keep a k-mer if mix(code) % sampleEvery == 0, 1 keeps all");
	setUp.setOption(noEditFilter, "--noEditFilter", "Keep k-mers that are one edit from another set's k-mer");
	setUp.setOption(noTextTable, "--noTextTable", "Don't write uniqueKmers.tsv.gz (set, k-mer; both orientations), "
			"the table extractByCountingUniqKmersFromSets reads");
	setUp.setOption(numThreads, "--numThreads", "Number of threads for the edit filter");
	setUp.processDirectoryOutputName(true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	if (0 == sampleEvery) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, --sampleEvery must be at least 1\n";
		throw std::runtime_error{ss.str()};
	}
	njh::stopWatch watch;
	watch.setLapName("reading set table");

	//read the set table
	std::vector<SetRow> rows;
	std::vector<KmerSet> sets;
	std::unordered_map<std::string, uint32_t> setIdxByName;
	{
		TableReader reader(TableIOOpts::genTabFileIn(setsFnp, true));
		reader.header_.checkForColumnsThrow(VecStr{"set", "role", "name", "kmers"}, __PRETTY_FUNCTION__);
		VecStr row;
		while (reader.getNextRow(row)) {
			SetRow setRow;
			setRow.set = row[reader.header_.getColPos("set")];
			const auto role = row[reader.header_.getColPos("role")];
			setRow.name = row[reader.header_.getColPos("name")];
			setRow.kmers = row[reader.header_.getColPos("kmers")];
			if ("content" == role) {
				setRow.role = SetRowRole::content;
			} else if ("core" == role) {
				setRow.role = SetRowRole::core;
			} else if ("subset" == role) {
				setRow.role = SetRowRole::subset;
			} else {
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error, role must be content, core or subset, not " << role << " (set "
						<< setRow.set << ", " << setRow.kmers << ")\n";
				throw std::runtime_error{ss.str()};
			}
			if (!njh::in(setRow.set, setIdxByName)) {
				setIdxByName[setRow.set] = static_cast<uint32_t>(sets.size());
				KmerSet kSet;
				kSet.name = setRow.set;
				kSet.background = njh::in(setRow.set, backgroundSets);
				sets.emplace_back(kSet);
			}
			setRow.setIdx = setIdxByName[setRow.set];
			auto & kSet = sets[setRow.setIdx];
			if (SetRowRole::core == setRow.role) {
				++kSet.coreRows;
			} else if (SetRowRole::subset == setRow.role) {
				const auto subsetPos = std::find(kSet.subsets.begin(), kSet.subsets.end(), setRow.name);
				setRow.subsetIdx = static_cast<uint32_t>(subsetPos - kSet.subsets.begin());
				if (kSet.subsets.end() == subsetPos) {
					kSet.subsets.emplace_back(setRow.name);
				}
			}
			setRow.header = SortedKmerFile::readHeader(setRow.kmers);
			rows.emplace_back(setRow);
		}
	}
	if (rows.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, no rows in " << setsFnp << "\n";
		throw std::runtime_error{ss.str()};
	}
	const uint32_t klen = rows.front().header.klen;
	{
		std::stringstream ss;
		for (const auto & row : rows) {
			if (row.header.klen != klen) {
				ss << row.kmers << " has k-mer length " << row.header.klen << ", " << rows.front().kmers << " has " << klen << "\n";
			}
			if (!row.header.canonical()) {
				ss << row.kmers << " doesn't hold canonical k-mers\n";
			}
		}
		if (klen > 31) {
			ss << "k-mer length must be 31 or less for the edit filter, not " << klen << "\n";
		}
		if (sets.size() > 16) {
			ss << "at most 16 sets, found " << sets.size() << "\n";
		}
		for (const auto & background : backgroundSets) {
			if (!njh::in(background, setIdxByName)) {
				ss << "background set " << background << " isn't in " << setsFnp << "\n";
			}
		}
		for (auto & kSet : sets) {
			if (kSet.subsets.size() > 32) {
				ss << "set " << kSet.name << " has more than 32 subsets\n";
			}
			bool hasContent = false;
			for (const auto & row : rows) {
				hasContent = hasContent || (row.set == kSet.name && SetRowRole::content == row.role);
			}
			if (!hasContent) {
				ss << "set " << kSet.name << " has no content rows\n";
			}
			kSet.uniqueInSubset.assign(kSet.subsets.size(), 0);
			kSet.finalInSubset.assign(kSet.subsets.size(), 0);
		}
		if (!ss.str().empty()) {
			throw std::runtime_error{std::string(__PRETTY_FUNCTION__) + ", error\n" + ss.str()};
		}
	}

	//merge every row's sorted k-mers: the union of the content rows with which sets have each k-mer, and the
	//candidates, k-mers in one non-background set's content that pass sampling
	watch.startNewLap("merging k-mer files");
	std::vector<uint64_t> unionCodes;
	std::vector<uint16_t> unionMasks;
	std::vector<Candidate> candidates;
	uint64_t sharedBetweenSets = 0;
	{
		uint64_t contentTotal = 0;
		for (const auto & row : rows) {
			if (SetRowRole::content == row.role) {
				contentTotal += row.header.count;
			}
		}
		//an upper bound, untouched capacity isn't backed by memory
		unionCodes.reserve(contentTotal);
		unionMasks.reserve(contentTotal);

		std::vector<std::unique_ptr<SortedKmerFile::Reader>> readers;
		using HeapEntry = std::pair<uint64_t, uint32_t>;
		std::priority_queue<HeapEntry, std::vector<HeapEntry>, std::greater<>> heap;
		for (const auto & rowEnum : iter::enumerate(rows)) {
			readers.emplace_back(std::make_unique<SortedKmerFile::Reader>(rowEnum.element.kmers));
			uint64_t code = 0;
			if (readers.back()->next(code)) {
				heap.emplace(code, static_cast<uint32_t>(rowEnum.index));
			}
		}
		std::vector<uint32_t> hitRows;
		while (!heap.empty()) {
			const uint64_t code = heap.top().first;
			hitRows.clear();
			while (!heap.empty() && heap.top().first == code) {
				const uint32_t rowIdx = heap.top().second;
				heap.pop();
				hitRows.emplace_back(rowIdx);
				uint64_t nextCode = 0;
				if (readers[rowIdx]->next(nextCode)) {
					if (nextCode <= code) {
						std::stringstream ss;
						ss << __PRETTY_FUNCTION__ << ", error, " << rows[rowIdx].kmers << " isn't sorted and unique\n";
						throw std::runtime_error{ss.str()};
					}
					heap.emplace(nextCode, rowIdx);
				}
			}
			uint16_t mask = 0;
			for (const auto rowIdx : hitRows) {
				if (SetRowRole::content == rows[rowIdx].role) {
					mask = static_cast<uint16_t>(mask | (1U << rows[rowIdx].setIdx));
				}
			}
			if (0 == mask) {
				continue;
			}
			unionCodes.emplace_back(code);
			unionMasks.emplace_back(mask);
			for (uint32_t setIdx = 0; setIdx < sets.size(); ++setIdx) {
				if (mask & (1U << setIdx)) {
					++sets[setIdx].contentKmers;
				}
			}
			if (0 != (mask & (mask - 1))) {
				++sharedBetweenSets;
				continue;
			}
			const auto setIdx = static_cast<uint16_t>(__builtin_ctz(mask));
			auto & kSet = sets[setIdx];
			++kSet.unique;
			if (kSet.background) {
				continue;
			}
			uint32_t coreHits = 0;
			uint32_t subsetBits = 0;
			for (const auto rowIdx : hitRows) {
				const auto & row = rows[rowIdx];
				if (row.setIdx != setIdx) {
					continue;
				}
				if (SetRowRole::core == row.role) {
					++coreHits;
				} else if (SetRowRole::subset == row.role) {
					subsetBits |= 1U << row.subsetIdx;
				}
			}
			const bool core = kSet.coreRows > 0 && coreHits == kSet.coreRows;
			if (core) {
				++kSet.uniqueCore;
			}
			for (uint32_t subsetIdx = 0; subsetIdx < kSet.subsets.size(); ++subsetIdx) {
				if (subsetBits & (1U << subsetIdx)) {
					++kSet.uniqueInSubset[subsetIdx];
				}
			}
			if (1 == sampleEvery || 0 == TwoBitKmerEncoder::mix(code) % sampleEvery) {
				++kSet.sampled;
				candidates.emplace_back(Candidate{code, subsetBits, setIdx, core});
			}
		}
	}
	if (setUp.pars_.verbose_) {
		std::cout << "union: " << unionCodes.size() << " k-mers, " << sharedBetweenSets << " in more than one set; "
				<< candidates.size() << " sampled unique candidates" << std::endl;
	}

	//the edit filter: drop a candidate if a k-mer one edit away is in another set
	//0 kept, otherwise 1 + the KmerEditType that found another set's k-mer
	std::vector<uint8_t> verdicts(candidates.size(), 0);
	if (!noEditFilter) {
		watch.startNewLap("edit filter");
		const SortedKmerLookup lookup(unionCodes, klen);
		const TwoBitKmerEncoder encoder(klen);
		std::atomic<size_t> nextChunk{0};
		const size_t chunkSize = 4096;
		std::function<void()> checkCandidates = [&]() {
			for (size_t start = (nextChunk++) * chunkSize; start < candidates.size(); start = (nextChunk++) * chunkSize) {
				const size_t end = std::min(candidates.size(), start + chunkSize);
				for (size_t pos = start; pos < end; ++pos) {
					const auto & candidate = candidates[pos];
					const auto otherSets = static_cast<uint16_t>(~(1U << candidate.setIdx));
					auto & verdict = verdicts[pos];
					forEachOneEditSource(candidate.code, klen, [&](uint64_t genomeCode, KmerEditType type) {
						const auto found = lookup.find(encoder.canonical(genomeCode));
						if (SortedKmerLookup::npos != found && (unionMasks[found] & otherSets)) {
							verdict = static_cast<uint8_t>(1 + static_cast<uint8_t>(type));
							return false;
						}
						return true;
					});
				}
			}
		};
		njh::concurrent::runVoidFunctionThreaded(checkCandidates, std::max<uint32_t>(1, numThreads));
	}
	//the union isn't needed past here
	const uint64_t unionSize = unionCodes.size();
	std::vector<uint64_t>().swap(unionCodes);
	std::vector<uint16_t>().swap(unionMasks);

	watch.startNewLap("writing");
	std::vector<std::vector<uint64_t>> finalCodes(sets.size());
	std::vector<std::vector<uint64_t>> finalCore(sets.size());
	std::vector<std::vector<std::vector<uint64_t>>> finalSubsets(sets.size());
	for (uint32_t setIdx = 0; setIdx < sets.size(); ++setIdx) {
		finalSubsets[setIdx].resize(sets[setIdx].subsets.size());
	}
	for (const auto & candEnum : iter::enumerate(candidates)) {
		const auto & candidate = candEnum.element;
		auto & kSet = sets[candidate.setIdx];
		switch (verdicts[candEnum.index]) {
			case 0:
				break;
			case 1 + static_cast<uint8_t>(KmerEditType::substitution):
				++kSet.removedSubstitution;
				continue;
			case 1 + static_cast<uint8_t>(KmerEditType::readDeletion):
				++kSet.removedReadDeletion;
				continue;
			default:
				++kSet.removedReadInsertion;
				continue;
		}
		++kSet.final;
		finalCodes[candidate.setIdx].emplace_back(candidate.code);
		if (candidate.core) {
			++kSet.finalCore;
			finalCore[candidate.setIdx].emplace_back(candidate.code);
		}
		for (uint32_t subsetIdx = 0; subsetIdx < kSet.subsets.size(); ++subsetIdx) {
			if (candidate.subsetBits & (1U << subsetIdx)) {
				++kSet.finalInSubset[subsetIdx];
				finalSubsets[candidate.setIdx][subsetIdx].emplace_back(candidate.code);
			}
		}
	}

	Json::Value manifest;
	manifest["kmerLength"] = klen;
	manifest["canonical"] = true;
	manifest["encoding"] = "TwoBitKmerEncoder: A=0, C=1, G=2, T=3, first base in the highest bits, canonical = min(code, revComp(code))";
	manifest["sampleEvery"] = njh::json::toJson(sampleEvery);
	manifest["sampling"] = "kept if TwoBitKmerEncoder::mix(canonical code) % sampleEvery == 0 (murmur3 fmix64)";
	manifest["editFilter"] = !noEditFilter;
	manifest["backgroundSets"] = njh::json::toJson(backgroundSets);
	manifest["unionKmers"] = njh::json::toJson(unionSize);
	auto & inputs = manifest["inputs"];
	inputs = Json::arrayValue;
	for (const auto & row : rows) {
		Json::Value input;
		input["set"] = row.set;
		input["role"] = SetRowRole::content == row.role ? "content" : (SetRowRole::core == row.role ? "core" : "subset");
		input["name"] = row.name;
		input["kmers"] = bfs::absolute(row.kmers).string();
		input["distinctKmers"] = njh::json::toJson(row.header.count);
		const bfs::path infoFnp(row.kmers.string() + ".json");
		if (bfs::exists(infoFnp)) {
			input["info"] = njh::json::parseFile(infoFnp.string());
		}
		inputs.append(input);
	}

	const auto dout = setUp.pars_.directoryName_;
	auto & outputs = manifest["sets"];
	outputs = Json::arrayValue;
	OutputStream statsOut(njh::files::make_path(dout, "stats.tsv"));
	statsOut << "set\tbackground\tcontentKmers\tuniqueKmers\tuniqueCoreKmers\tsampled\tremovedSubstitution"
			"\tremovedReadDeletion\tremovedReadInsertion\tfinal\tfinalCore" << "\n";
	OutputStream subsetOut(njh::files::make_path(dout, "subsetStats.tsv"));
	subsetOut << "set\tsubset\tuniqueKmers\tfinal" << "\n";
	for (uint32_t setIdx = 0; setIdx < sets.size(); ++setIdx) {
		const auto & kSet = sets[setIdx];
		statsOut << kSet.name
				<< "\t" << njh::boolToStr(kSet.background)
				<< "\t" << kSet.contentKmers
				<< "\t" << kSet.unique
				<< "\t" << (kSet.background || 0 == kSet.coreRows ? std::string("NA") : estd::to_string(kSet.uniqueCore))
				<< "\t" << kSet.sampled
				<< "\t" << kSet.removedSubstitution
				<< "\t" << kSet.removedReadDeletion
				<< "\t" << kSet.removedReadInsertion
				<< "\t" << kSet.final
				<< "\t" << (kSet.background || 0 == kSet.coreRows ? std::string("NA") : estd::to_string(kSet.finalCore))
				<< "\n";
		for (uint32_t subsetIdx = 0; subsetIdx < kSet.subsets.size(); ++subsetIdx) {
			subsetOut << kSet.name << "\t" << kSet.subsets[subsetIdx] << "\t" << kSet.uniqueInSubset[subsetIdx]
					<< "\t" << kSet.finalInSubset[subsetIdx] << "\n";
		}
		if (kSet.background) {
			continue;
		}
		Json::Value setInfo;
		setInfo["set"] = kSet.name;
		setInfo["kmers"] = kSet.name + ".kmers";
		setInfo["count"] = njh::json::toJson(kSet.final);
		SortedKmerFile::write(njh::files::make_path(dout, kSet.name + ".kmers"), klen, SortedKmerFile::canonicalFlag,
				finalCodes[setIdx], true);
		if (kSet.coreRows > 0) {
			setInfo["core"] = kSet.name + "_core.kmers";
			setInfo["coreCount"] = njh::json::toJson(kSet.finalCore);
			SortedKmerFile::write(njh::files::make_path(dout, kSet.name + "_core.kmers"), klen,
					SortedKmerFile::canonicalFlag, finalCore[setIdx], true);
		}
		for (uint32_t subsetIdx = 0; subsetIdx < kSet.subsets.size(); ++subsetIdx) {
			const auto subsetFnp = kSet.name + "_" + kSet.subsets[subsetIdx] + ".kmers";
			setInfo["subsets"][kSet.subsets[subsetIdx]]["kmers"] = subsetFnp;
			setInfo["subsets"][kSet.subsets[subsetIdx]]["count"] = njh::json::toJson(kSet.finalInSubset[subsetIdx]);
			SortedKmerFile::write(njh::files::make_path(dout, subsetFnp), klen, SortedKmerFile::canonicalFlag,
					finalSubsets[setIdx][subsetIdx], true);
		}
		outputs.append(setInfo);
	}
	manifest["sharedBetweenSets"] = njh::json::toJson(sharedBetweenSets);

	if (!noTextTable) {
		const TwoBitKmerEncoder encoder(klen);
		OutputStream tableOut(njh::files::make_path(dout, "uniqueKmers.tsv.gz"));
		for (uint32_t setIdx = 0; setIdx < sets.size(); ++setIdx) {
			for (const auto code : finalCodes[setIdx]) {
				tableOut << sets[setIdx].name << "\t" << encoder.decode(code) << "\n";
				const auto rc = encoder.revComp(code);
				if (rc != code) {
					tableOut << sets[setIdx].name << "\t" << encoder.decode(rc) << "\n";
				}
			}
		}
		manifest["textTable"] = "uniqueKmers.tsv.gz";
	}
	OutputStream manifestOut(njh::files::make_path(dout, "manifest.json"));
	manifestOut << manifest << std::endl;
	if (setUp.pars_.verbose_) {
		watch.logLapTimes(std::cout, true, 6, true);
	}
	return 0;
}

}  // namespace njhseq
