/*
 * bamExp_BamAssignPairsBySpecies.cpp
 *
 *  Created on: Dec 3, 2026
 *      Author: nick
 */

// elucidator - A library for analyzing sequence data
// Copyright (C) 2012-2026 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
//
// This file is part of elucidator.
//
// elucidator is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// elucidator is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with elucidator.  If not, see <http://www.gnu.org/licenses/>.
//

#include "bamExp.hpp"
#include "elucidator/BamUtils.h"

namespace njhseq {

namespace {

/**@brief contig -> species from a two column table (contig, species), # lines skipped
 */
std::unordered_map<std::string, std::string> readContigLabels(const bfs::path & fnp) {
	std::unordered_map<std::string, std::string> ret;
	InputStream in(fnp);
	std::string line;
	while (njh::files::crossPlatGetline(in, line)) {
		if (line.empty() || '#' == line.front()) {
			continue;
		}
		auto toks = njh::tokenizeString(line, "\t");
		if (toks.size() < 2) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error " << "expected contig and species columns in " << fnp << ", found: " << line << "\n";
			throw std::runtime_error{ss.str()};
		}
		ret[toks[0]] = toks[1];
	}
	return ret;
}

}  // namespace

int bamExpRunner::BamAssignPairsBySpecies(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path contigLabelsFnp;
	int32_t minScoreMargin = 10;
	std::string ambiguousTo;
	bool writeDetails = false;
	OutOptions outOpts(bfs::path(""));
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Assign read pairs to species by species-level uniqueness: a pair's score for a species is its mates' best alignment scores (AS) on that species' contigs added together, and the pair goes to the top species when it beats every other species by --minScoreMargin. MAPQ is not used, so pairs from multicopy genes stay with their species. Needs every alignment of each read (bwa mem -a) with the records of a read name together (bwa's own output order, or samtools collate)";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --bam sample.bam --contigLabels contig_labels.tsv --out sample");
	setUp.setOption(contigLabelsFnp, "--contigLabels", "contig to species table, two tab separated columns (contig, species), every contig in the bam must be listed", true);
	setUp.setOption(minScoreMargin, "--minScoreMargin", "a pair is assigned when the top species' score beats every other species' by at least this much, otherwise it's ambiguous");
	setUp.setOption(ambiguousTo, "--ambiguousTo", "give ambiguous pairs to this species when it's one of the species tied at the top, or mostAbundant: give each tied set's pairs to its species with the most unique pairs in this bam (left ambiguous when none of them has any)");
	setUp.setOption(writeDetails, "--writeDetails", "write each pair's species scores to <out>_details.tsv.gz");
	setUp.processReadInNames({"--bam"}, true);
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	const auto bamFnp = setUp.pars_.ioOptions_.firstName_;
	BamReader bReader;
	bReader.Open(bamFnp.string());
	checkBamOpenThrow(bReader, bamFnp, __PRETTY_FUNCTION__);
	if (std::string::npos != bReader.GetHeaderText().find("SO:coordinate")) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << bamFnp << " is coordinate sorted, the records of a read name need to be together (bwa mem output, or samtools collate)" << "\n";
		throw std::runtime_error{ss.str()};
	}

	// species of each reference id
	const auto contigLabels = readContigLabels(contigLabelsFnp);
	const auto & refData = bReader.GetReferenceData();
	std::vector<std::string> speciesNames;
	std::unordered_map<std::string, uint32_t> speciesIndex;
	std::vector<uint32_t> refSpecies(refData.size());
	VecStr unlabeled;
	for (const auto & ref : iter::enumerate(refData)) {
		auto label = contigLabels.find(ref.element.RefName);
		if (contigLabels.end() == label) {
			unlabeled.emplace_back(ref.element.RefName);
			continue;
		}
		if (!njh::in(label->second, speciesIndex)) {
			speciesIndex[label->second] = speciesNames.size();
			speciesNames.emplace_back(label->second);
		}
		refSpecies[ref.index] = speciesIndex[label->second];
	}
	if (!unlabeled.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << unlabeled.size() << " bam contigs have no species in " << contigLabelsFnp
			 << ", e.g. " << njh::conToStr(VecStr(unlabeled.begin(), unlabeled.begin() + std::min<size_t>(5, unlabeled.size())), ",") << "\n";
		throw std::runtime_error{ss.str()};
	}
	const bool toMostAbundant = "mostAbundant" == ambiguousTo;
	if (!ambiguousTo.empty() && !toMostAbundant && !njh::in(ambiguousTo, speciesIndex)) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error " << "--ambiguousTo " << ambiguousTo << " isn't a species of the bam's contigs or mostAbundant, options: " << njh::conToStr(speciesNames, ",") << "\n";
		throw std::runtime_error{ss.str()};
	}
	const uint32_t nSpecies = speciesNames.size();
	const uint32_t ambiguousToIdx = ambiguousTo.empty() || toMostAbundant ? nSpecies : speciesIndex[ambiguousTo];

	// writers, opened now so every species gets its files even when it gets no pairs
	auto pairedWriter = [&outOpts](const std::string & name) {
		auto opts = SeqIOOptions::genPairedOutGz(outOpts.outFilename_.string() + "_" + name);
		opts.out_.transferOverwriteOpts(outOpts);
		auto writer = std::make_unique<SeqOutput>(opts);
		writer->openOut();
		return writer;
	};
	std::vector<std::unique_ptr<SeqOutput>> speciesWriters;
	for (const auto & sp : speciesNames) {
		speciesWriters.emplace_back(pairedWriter(sp));
	}
	auto ambiguousWriter = pairedWriter("ambiguous");
	auto unmappedWriter = pairedWriter("unmapped");

	std::unique_ptr<OutputStream> detailsOut;
	if (writeDetails) {
		OutOptions detailsOpts(bfs::path(outOpts.outFilename_.string() + "_details.tsv.gz"));
		detailsOpts.transferOverwriteOpts(outOpts);
		detailsOut = std::make_unique<OutputStream>(detailsOpts);
		(*detailsOut) << "name\tassignment\tcandidates";
		for (const auto & sp : speciesNames) {
			(*detailsOut) << "\t" << sp;
		}
		(*detailsOut) << "\n";
	}

	std::vector<uint64_t> uniquePairs(nSpecies, 0);
	std::vector<uint64_t> ambiguousGiven(nSpecies, 0);
	uint64_t ambiguousPairs = 0;
	uint64_t unmappedPairs = 0;
	uint64_t orphanReads = 0;
	std::map<std::string, uint64_t> ambiguousSets;
	std::map<std::string, std::string> ambiguousSetGivenTo;
	// mostAbundant: each tied set's pairs are held in a temporary file until the unique counts are known
	std::map<std::string, std::unique_ptr<SeqOutput>> heldSetWriters;
	std::map<std::string, std::vector<uint32_t>> heldSetSpecies;

	// one read name's records
	std::vector<BamAlignment> group;
	std::vector<int32_t> best1(nSpecies);
	std::vector<int32_t> best2(nSpecies);
	std::vector<int32_t> scores(nSpecies);
	const int32_t noScore = std::numeric_limits<int32_t>::min();

	auto processGroup = [&]() {
		const BamAlignment * primary1 = nullptr;
		const BamAlignment * primary2 = nullptr;
		std::fill(best1.begin(), best1.end(), noScore);
		std::fill(best2.begin(), best2.end(), noScore);
		for (const auto & aln : group) {
			const bool first = !aln.IsPaired() || aln.IsFirstMate();
			if (aln.IsPrimaryAlignment()) {
				(first ? primary1 : primary2) = &aln;
			}
			if (!aln.IsMapped()) {
				continue;
			}
			int32_t as = 0;
			if (!aln.GetTag("AS", as)) {
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error " << "alignment of " << aln.Name << " has no AS tag" << "\n";
				throw std::runtime_error{ss.str()};
			}
			auto & best = first ? best1 : best2;
			best[refSpecies[aln.RefID]] = std::max(best[refSpecies[aln.RefID]], as);
		}
		if (nullptr == primary1 || nullptr == primary2) {
			orphanReads += (nullptr != primary1) + (nullptr != primary2);
			return;
		}
		int32_t top = noScore;
		bool anyAligned = false;
		for (uint32_t sp = 0; sp < nSpecies; ++sp) {
			if (noScore == best1[sp] && noScore == best2[sp]) {
				scores[sp] = noScore;
				continue;
			}
			anyAligned = true;
			scores[sp] = std::max(best1[sp], 0) + std::max(best2[sp], 0);
			top = std::max(top, scores[sp]);
		}
		const PairedRead pair(bamAlnToSeqInfo(*primary1), bamAlnToSeqInfo(*primary2), false);
		std::string assignment;
		VecStr candidates;
		if (!anyAligned) {
			++unmappedPairs;
			unmappedWriter->openWrite(pair);
			assignment = "unmapped";
		} else {
			uint32_t topSpecies = nSpecies;
			std::vector<uint32_t> candidateIdxs;
			for (uint32_t sp = 0; sp < nSpecies; ++sp) {
				if (noScore != scores[sp] && (scores[sp] == top || top - scores[sp] < minScoreMargin)) {
					candidates.emplace_back(speciesNames[sp]);
					candidateIdxs.emplace_back(sp);
					topSpecies = sp;
				}
			}
			if (1 == candidates.size()) {
				++uniquePairs[topSpecies];
				speciesWriters[topSpecies]->openWrite(pair);
				assignment = speciesNames[topSpecies];
			} else {
				const auto candidatesStr = njh::conToStr(candidates, ",");
				++ambiguousSets[candidatesStr];
				const bool give = nSpecies != ambiguousToIdx && njh::in(ambiguousTo, candidates);
				ambiguousSetGivenTo[candidatesStr] = give ? ambiguousTo : std::string(".");
				if (toMostAbundant) {
					auto held = heldSetWriters.find(candidatesStr);
					if (heldSetWriters.end() == held) {
						held = heldSetWriters.emplace(candidatesStr, pairedWriter("ambiguousHeld" + std::to_string(heldSetWriters.size()))).first;
						heldSetSpecies[candidatesStr] = candidateIdxs;
					}
					held->second->openWrite(pair);
					assignment = "ambiguous:mostAbundant";
				} else if (give) {
					++ambiguousGiven[ambiguousToIdx];
					speciesWriters[ambiguousToIdx]->openWrite(pair);
					assignment = "ambiguous:" + ambiguousTo;
				} else {
					++ambiguousPairs;
					ambiguousWriter->openWrite(pair);
					assignment = "ambiguous";
				}
			}
		}
		if (writeDetails) {
			(*detailsOut) << primary1->Name << "\t" << assignment << "\t" << (candidates.empty() ? std::string(".") : njh::conToStr(candidates, ","));
			for (uint32_t sp = 0; sp < nSpecies; ++sp) {
				(*detailsOut) << "\t";
				if (noScore == scores[sp] || !anyAligned) {
					(*detailsOut) << "NA";
				} else {
					(*detailsOut) << scores[sp];
				}
			}
			(*detailsOut) << "\n";
		}
	};

	BamAlignment bAln;
	while (bReader.GetNextAlignment(bAln)) {
		if (!group.empty() && group.front().Name != bAln.Name) {
			processGroup();
			group.clear();
		}
		group.emplace_back(bAln);
	}
	if (!group.empty()) {
		processGroup();
	}

	// mostAbundant: each held set goes to its species with the most unique pairs, ties to the first in bam order
	for (auto & held : heldSetWriters) {
		const auto r1Fnp = held.second->getPrimaryOutFnp();
		const auto r2Fnp = held.second->getSecondaryOutFnp();
		held.second->closeOut();
		uint32_t winner = nSpecies;
		for (const auto sp : heldSetSpecies[held.first]) {
			if (uniquePairs[sp] > 0 && (nSpecies == winner || uniquePairs[sp] > uniquePairs[winner])) {
				winner = sp;
			}
		}
		const uint64_t nPairs = ambiguousSets[held.first];
		auto & dest = nSpecies == winner ? ambiguousWriter : speciesWriters[winner];
		if (nSpecies == winner) {
			ambiguousPairs += nPairs;
		} else {
			ambiguousGiven[winner] += nPairs;
			ambiguousSetGivenTo[held.first] = speciesNames[winner];
		}
		SeqInput reader(SeqIOOptions::genPairedInGz(r1Fnp, r2Fnp));
		reader.openIn();
		PairedRead pair;
		while (reader.readNextRead(pair)) {
			dest->openWrite(pair);
		}
		reader.closeIn();
		bfs::remove(r1Fnp);
		bfs::remove(r2Fnp);
	}

	uint64_t totalPairs = unmappedPairs + ambiguousPairs;
	for (uint32_t sp = 0; sp < nSpecies; ++sp) {
		totalPairs += uniquePairs[sp] + ambiguousGiven[sp];
	}
	auto frac = [&totalPairs](uint64_t n) {
		return 0 == totalPairs ? 0.0 : static_cast<double>(n) / static_cast<double>(totalPairs);
	};
	{
		OutOptions countsOpts(bfs::path(outOpts.outFilename_.string() + "_speciesAssignment.tsv"));
		countsOpts.transferOverwriteOpts(outOpts);
		OutputStream countsOut(countsOpts);
		countsOut << "class\tuniquePairs\tambiguousAdded\tpairsWritten\tfracOfPairs" << "\n";
		for (uint32_t sp = 0; sp < nSpecies; ++sp) {
			countsOut << speciesNames[sp] << "\t" << uniquePairs[sp] << "\t" << ambiguousGiven[sp] << "\t" << uniquePairs[sp] + ambiguousGiven[sp]
								<< "\t" << frac(uniquePairs[sp] + ambiguousGiven[sp]) << "\n";
		}
		countsOut << "ambiguous" << "\t" << 0 << "\t" << ambiguousPairs << "\t" << ambiguousPairs << "\t" << frac(ambiguousPairs) << "\n";
		countsOut << "unmapped" << "\t" << 0 << "\t" << 0 << "\t" << unmappedPairs << "\t" << frac(unmappedPairs) << "\n";
		countsOut << "orphanReads" << "\t" << 0 << "\t" << 0 << "\t" << orphanReads << "\t" << "NA" << "\n";
	}
	{
		OutOptions setsOpts(bfs::path(outOpts.outFilename_.string() + "_ambiguousSets.tsv"));
		setsOpts.transferOverwriteOpts(outOpts);
		OutputStream setsOut(setsOpts);
		setsOut << "candidates\tpairs\tgivenTo" << "\n";
		for (const auto & set : ambiguousSets) {
			setsOut << set.first << "\t" << set.second << "\t" << ambiguousSetGivenTo[set.first] << "\n";
		}
	}
	if (setUp.pars_.verbose_) {
		std::cout << "pairs: " << totalPairs << ", ambiguous: " << ambiguousPairs << ", unmapped: " << unmappedPairs << ", orphan reads: " << orphanReads << std::endl;
	}
	return 0;
}

}  // namespace njhseq
