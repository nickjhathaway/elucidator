/*
 * genExp_runDbscan.cpp
 *
 *  Created on: Nov 28, 2026
 *      Author: nicholashathaway
 */


#include "genExp.hpp"
#include <njhseq/objects/dataContainers/BasicPointMatrix.hpp>

namespace njhseq {


int genExpRunner::runDbscan(const njh::progutils::CmdArgs & inputCommands) {
	using DbscanGraph = njhUndirWeightedGraph<double,
			std::shared_ptr<BasicPointMatrix<double>::BasicPoint>>;

	bfs::path fnp = "";
	bool inputIsDistance = false;
	bool firstColRowNames = false;
	bool colNames = false;
	uint32_t pairBatchSize = 100000;
	OutOptions outOpts(bfs::path("out.tab.txt"));
	//the defaults go through the constructor because the struct's eps_ carries no initializer of its own
	DbscanGraph::dbscanPars dbscanPars(1, 5);
	uint32_t numThreads = 1;
	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(fnp, "--fnp", "Name of the input matrix", true);
	setUp.setOption(inputIsDistance, "--inputIsDistance",
			"Input is already a square distance matrix rather than a matrix of points");
	setUp.setOption(firstColRowNames, "--firstColRowNames",
			"The first column of each row holds a row name, otherwise guessed from the width of the first two lines");
	setUp.setOption(colNames, "--colNames",
			"The first line holds column names, otherwise guessed from the width of the first two lines");
	setUp.processWritingOptions(outOpts);
	setUp.setOption(dbscanPars.eps_, "--eps", "Epsilon (distance sensitivity of algorithm)");
	setUp.setOption(dbscanPars.minEpNeighbors_, "--minpts", "The minimum number of epsilon neighbors");
	setUp.setOption(numThreads, "--numThreads", "Number of threads");
	setUp.setOption(pairBatchSize, "--pairBatchSize",
			"Number of pairs each thread takes at a time when building edges");
	setUp.finishSetUp(std::cout);

	if (0 == numThreads) {
		numThreads = 1;
	}
	if (0 == pairBatchSize) {
		pairBatchSize = 1;
	}

	njh::stopWatch watch;
	watch.setLapName("Reading in");
	auto mat = BasicPointMatrix<double>::readInBasicMatrix(fnp, dbscanPars,
			firstColRowNames, colNames);
	if (mat.points_.empty()) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, no points read from " << fnp << "\n";
		throw std::runtime_error { ss.str() };
	}
	if (setUp.pars_.verbose_) {
		std::cout << "Read " << mat.points_.size() << " rows of "
				<< mat.points_.front()->vals_.size() << " values" << std::endl;
	}

	watch.startNewLap("Adding nodes");

	if (inputIsDistance) {
		if (mat.points_.front()->vals_.size() != mat.points_.size()) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__
					<< ", error, if inputting a distance matrix, needs to be a square matrix"
					<< "\n";
			ss << "found to have " << mat.points_.front()->vals_.size()
					<< " columns and " << mat.points_.size() << " rows" << "\n";
			throw std::runtime_error { ss.str() };
		}

		mat.graph_ = std::make_unique<DbscanGraph>();

		for (const auto pos : iter::range(mat.points_.size())) {
			mat.graph_->addNode(estd::to_string(pos), mat.points_[pos]);
		}

		uint32_t belowEp = 0;
		PairwisePairFactory pairFactory(mat.points_.size());
		std::mutex graphMut;

		struct PairDist {
			PairDist(const PairwisePairFactory::PairwisePair & pair, double dist) :
					pair_(pair), dist_(dist) {
			}
			PairwisePairFactory::PairwisePair pair_;
			double dist_;
		};

		std::function<void()> addToGraph =
				[&graphMut,&pairFactory,&pairBatchSize,&belowEp,&mat,&dbscanPars]() {
					PairwisePairFactory::PairwisePairVec pairs;
					std::vector<PairDist> belowEps;
					while(pairFactory.setNextPairs(pairs, pairBatchSize)) {
						for(const auto & pair : pairs.pairs_) {
							auto dist = mat.points_[pair.row_]->vals_[pair.col_];
							if (dist < dbscanPars.eps_) {
								belowEps.emplace_back(PairDist{pair, dist});
							}
						}
					}
					if(!belowEps.empty()) {
						std::lock_guard<std::mutex> lock(graphMut);
						belowEp += belowEps.size();
						for(const auto & bEps : belowEps) {
							mat.graph_->addEdge(estd::to_string(bEps.pair_.row_),
									estd::to_string(bEps.pair_.col_), bEps.dist_);
						}
					}
				};
		njh::concurrent::runVoidFunctionThreaded(addToGraph, numThreads);

		if (setUp.pars_.verbose_) {
			std::cout << "Edges below epsilon: " << belowEp << "/"
					<< PairwisePairFactory::getTotalPairwiseComps(mat.points_.size())
					<< std::endl;
		}
	} else {
		mat.setGraph(numThreads, setUp.pars_.verbose_);
	}

	watch.startNewLap("dbscan");
	mat.graph_->dbscan(dbscanPars);

	watch.startNewLap("output");
	mat.writeGraph(outOpts);

	if (setUp.pars_.verbose_) {
		watch.logLapTimes(std::cout, true, 6, true);
	}
	return 0;
}


}  // namespace njhseq
