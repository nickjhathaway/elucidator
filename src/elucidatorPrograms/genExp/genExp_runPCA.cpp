/*
 * genExp_runPCA.cpp
 *
 *  Created on: Nov 28, 2026
 *      Author: nick
 */

// elucidator - A library for analyzing sequence data
// Copyright (C) 2012-2018 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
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

#include "genExp.hpp"

#include "elucidator/objects/MathObjects/PCA.hpp"

#include <njhseq/objects/dataContainers/BasicPointMatrix.hpp>


namespace njhseq {


int genExpRunner::runPCA(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path fnp = "";
	bool firstColRowNames = false;
	bool colNames = false;
	bool noMeanCenter = false;
	bool scaleToUnitVariance = false;
	uint32_t numRetained = std::numeric_limits<uint32_t>::max();
	OutOptions outOpts(bfs::path("out.tab.txt"));
	bfs::path loadingsFnp = "";
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(fnp, "--fnp", "Name of the input matrix, rows of values", true);
	setUp.setOption(firstColRowNames, "--firstColRowNames",
			"The first column of each row holds a row name, otherwise guessed from the width of the first two lines");
	setUp.setOption(colNames, "--colNames",
			"The first line holds column names, otherwise guessed from the width of the first two lines");
	setUp.setOption(noMeanCenter, "--noMeanCenter",
			"Don't subtract each column's mean, which PCA is otherwise defined on");
	setUp.setOption(scaleToUnitVariance, "--scaleToUnitVariance",
			"Also divide each column by its standard deviation, giving a correlation rather than covariance PCA");
	setUp.setOption(numRetained, "--numRetained", "Number of components to write out");
	setUp.setOption(loadingsFnp, "--loadingsOut",
			"Also write the per column loadings to this file");
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	njh::stopWatch watch;
	watch.setLapName("Reading in");
	//reusing the matrix reader that dbscan takes, so the two eat the same format. PCA makes no
	//use of the dbscan parameters, but they are constructed with values rather than left default
	//because the struct's eps_ carries no initializer of its own
	njhUndirWeightedGraph<double,
			std::shared_ptr<BasicPointMatrix<double>::BasicPoint>>::dbscanPars unusedPars(0, 0);
	auto mat = BasicPointMatrix<double>::readInBasicMatrix(fnp, unusedPars,
			firstColRowNames, colNames);
	if (mat.points_.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, no points read from " << fnp << "\n";
		throw std::runtime_error { ss.str() };
	}
	std::vector<std::vector<double>> data;
	data.reserve(mat.points_.size());
	for (const auto & point : mat.points_) {
		data.emplace_back(point->vals_);
	}
	if (setUp.pars_.verbose_) {
		std::cout << "Read " << data.size() << " rows of " << data.front().size()
				<< " values" << std::endl;
	}

	watch.startNewLap("PCA");
	PCA::Pars pars;
	pars.meanCenter_ = !noMeanCenter;
	pars.scaleToUnitVariance_ = scaleToUnitVariance;
	pars.numRetained_ = numRetained;
	auto res = PCA::run(data, pars);
	if (!res.converged_) {
		std::cerr << __PRETTY_FUNCTION__
				<< ", warning, the eigen solve hit its sweep limit before converging, "
						"the components below may be off" << std::endl;
	}
	if (setUp.pars_.verbose_) {
		std::cout << "Decomposed the "
				<< (res.usedGramMatrix_ ? "rows by rows gram" : "columns by columns covariance")
				<< " matrix" << std::endl;
		std::cout << "Kept " << res.numComponents() << " components" << std::endl;
	}

	watch.startNewLap("output");
	{
		OutputStream out(outOpts);
		out << "name";
		for (const auto comp : iter::range(res.numComponents())) {
			out << "\tPC" << comp + 1;
		}
		out << std::endl;
		//the variance each component carries, so a scree plot needs no second file
		out << "eigenvalue";
		for (const auto comp : iter::range(res.numComponents())) {
			out << "\t" << res.eigenvalues_[comp];
		}
		out << std::endl;
		out << "varianceExplained";
		for (const auto comp : iter::range(res.numComponents())) {
			out << "\t" << res.varianceExplained_[comp];
		}
		out << std::endl;
		for (const auto rowPos : iter::range(res.scores_.size())) {
			out
					<< (mat.rowNames_.empty() ?
							estd::to_string(rowPos) : mat.rowNames_[rowPos]);
			for (const auto comp : iter::range(res.numComponents())) {
				out << "\t" << res.scores_[rowPos][comp];
			}
			out << std::endl;
		}
	}
	if (!loadingsFnp.empty()) {
		OutOptions loadingsOpts(loadingsFnp);
		loadingsOpts.transferOverwriteOpts(outOpts);
		OutputStream out(loadingsOpts);
		out << "name";
		for (const auto comp : iter::range(res.numComponents())) {
			out << "\tPC" << comp + 1;
		}
		out << std::endl;
		//a header line holds one name per value column, so it only lines up with the
		//loadings when the counts match, otherwise the column index stands in
		const bool haveColNames = (mat.colNames_.size() == res.loadings_.size());
		for (const auto colPos : iter::range(res.loadings_.size())) {
			out << (haveColNames ? mat.colNames_[colPos] : estd::to_string(colPos));
			for (const auto comp : iter::range(res.numComponents())) {
				out << "\t" << res.loadings_[colPos][comp];
			}
			out << std::endl;
		}
	}

	if (setUp.pars_.verbose_) {
		watch.logLapTimes(std::cout, true, 6, true);
	}
	return 0;
}


}  // namespace njhseq
