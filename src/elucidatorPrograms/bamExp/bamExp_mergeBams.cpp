/*
 * bamExp_mergeBams.cpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  Merge coordinate-sorted BAMs with njhseq's htslib merge; replaces "bamtools merge" (plus
 *  "samtools index")
 */
//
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

#include <njhseq/HtsUtils.h>

namespace njhseq {

int bamExpRunner::mergeBams(const njh::progutils::CmdArgs & inputCommands) {
	std::string bams;
	bfs::path outFnp;
	BamMergePars pars;
	bool noIndex = false;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.description_ = "Merge coordinate-sorted BAM files into one coordinate-sorted, indexed BAM (replaces bamtools merge). "
			"Records are ordered by reference, then position, then by the order of --bams; unmapped records with no reference go last. "
			"The header is the first BAM's plus any read group (@RG) from the others it doesn't have. All BAMs must have the same references in the same order.";
	setUp.setOption(bams, "--bams", "BAMs to merge, comma separated or a file with one per line, in order", true, "Input");
	setUp.setOption(outFnp, "--out", "Output BAM", true, "Output");
	setUp.setOption(noIndex, "--noIndex", "Don't write a .bai index for the output", false, "Output");
	setUp.setOption(pars.overWrite, "--overWrite", "Replace the output if it exists", false, "Output");
	setUp.setOption(pars.numThreads, "--numThreads", "Threads for reading and writing", false, "Running");
	setUp.finishSetUp(std::cout);

	std::vector<std::string> bamFnps;
	if (bfs::exists(bams) && bfs::is_regular_file(bams) && !njh::endsWith(bams, ".bam")) {
		for (const auto & line : njh::files::getAllLines(bams)) {
			const auto trimmed = trimEndWhiteSpaceReturn(line);
			if (!trimmed.empty()) {
				bamFnps.emplace_back(trimmed);
			}
		}
	} else {
		for (const auto & tok : njh::tokenizeString(bams, ",")) {
			if (!tok.empty()) {
				bamFnps.emplace_back(tok);
			}
		}
	}
	if (bamFnps.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, no BAMs given in --bams " << bams << "\n";
		throw std::runtime_error { ss.str() };
	}
	for (const auto & bamFnp : bamFnps) {
		njh::files::checkExistenceThrow(bfs::path(bamFnp), __PRETTY_FUNCTION__);
	}
	pars.buildIndex = !noIndex;
	if (setUp.pars_.verbose_) {
		std::cout << "merging " << bamFnps.size() << " BAMs into " << outFnp << std::endl;
	}
	mergeSortedBams(bamFnps, outFnp.string(), pars);
	return 0;
}

}  // namespace njhseq
