/*
 * PCA.cpp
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

#include "PCA.hpp"

#include <algorithm>
#include <cmath>


namespace njhseq {


uint32_t PCA::Result::numComponents() const {
	return static_cast<uint32_t>(eigenvalues_.size());
}

PCA::Result PCA::run(const std::vector<std::vector<double>> & data) {
	return run(data, Pars { });
}

PCA::Result PCA::run(const std::vector<std::vector<double>> & data,
		const Pars & pars) {
	if (data.size() < 2) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__
				<< ", error, need at least 2 rows to have a variance, got " << data.size()
				<< "\n";
		throw std::runtime_error { ss.str() };
	}
	const auto nRows = data.size();
	const auto nCols = data.front().size();
	if (0 == nCols) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, input rows hold no values" << "\n";
		throw std::runtime_error { ss.str() };
	}
	for (const auto rowPos : iter::range(nRows)) {
		if (data[rowPos].size() != nCols) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, row " << rowPos << " holds "
					<< data[rowPos].size() << " values, expected " << nCols << "\n";
			throw std::runtime_error { ss.str() };
		}
	}

	Result ret;
	ret.columnMeans_ = std::vector<double>(nCols, 0);
	ret.columnScales_ = std::vector<double>(nCols, 1);

	if (pars.meanCenter_) {
		for (const auto colPos : iter::range(nCols)) {
			double sum = 0;
			for (const auto rowPos : iter::range(nRows)) {
				sum += data[rowPos][colPos];
			}
			ret.columnMeans_[colPos] = sum / nRows;
		}
	}
	//work on a prepared copy so the caller's data is left alone
	std::vector<std::vector<double>> prepped(nRows, std::vector<double>(nCols, 0));
	for (const auto rowPos : iter::range(nRows)) {
		for (const auto colPos : iter::range(nCols)) {
			prepped[rowPos][colPos] = data[rowPos][colPos] - ret.columnMeans_[colPos];
		}
	}
	if (pars.scaleToUnitVariance_) {
		for (const auto colPos : iter::range(nCols)) {
			double sumSq = 0;
			for (const auto rowPos : iter::range(nRows)) {
				sumSq += prepped[rowPos][colPos] * prepped[rowPos][colPos];
			}
			const double sd = std::sqrt(sumSq / (nRows - 1));
			//a column that never varies carries no information, leaving it at scale 1
			//keeps it at zero rather than turning rounding noise into a whole component
			if (sd > 0) {
				ret.columnScales_[colPos] = sd;
				for (const auto rowPos : iter::range(nRows)) {
					prepped[rowPos][colPos] /= sd;
				}
			}
		}
	}

	//at most this many components carry variance, the rest are rounding noise
	const auto maxComponents = std::min<uint64_t>(nRows - 1, nCols);
	const auto numComponents = static_cast<uint32_t>(std::min<uint64_t>(
			pars.numRetained_, maxComponents));

	ret.usedGramMatrix_ = (nRows <= nCols);
	const double degreesOfFreedom = static_cast<double>(nRows - 1);

	if (ret.usedGramMatrix_) {
		//gram matrix, rows by rows: its eigenvectors are the scores up to a scaling
		std::vector<std::vector<double>> gram(nRows, std::vector<double>(nRows, 0));
		for (const auto i : iter::range(nRows)) {
			for (const auto j : iter::range(i, nRows)) {
				double sum = 0;
				for (const auto colPos : iter::range(nCols)) {
					sum += prepped[i][colPos] * prepped[j][colPos];
				}
				gram[i][j] = sum;
				gram[j][i] = sum;
			}
		}
		auto eig = SymmetricEigen::decompose(gram, pars.eigenPars_);
		ret.converged_ = eig.converged_;

		ret.eigenvalues_.reserve(numComponents);
		for (const auto comp : iter::range(numComponents)) {
			ret.eigenvalues_.emplace_back(eig.values_[comp] / degreesOfFreedom);
		}
		//scores are the eigenvectors scaled by the square root of their eigenvalue
		ret.scores_ = std::vector<std::vector<double>>(nRows,
				std::vector<double>(numComponents, 0));
		ret.loadings_ = std::vector<std::vector<double>>(nCols,
				std::vector<double>(numComponents, 0));
		for (const auto comp : iter::range(numComponents)) {
			const double singular = std::sqrt(std::max<double>(eig.values_[comp], 0));
			for (const auto rowPos : iter::range(nRows)) {
				ret.scores_[rowPos][comp] = eig.vectors_[rowPos][comp] * singular;
			}
			//loadings come back out of the data, which needs the singular value
			//to be meaningfully above zero to divide by
			if (singular > 1e-9) {
				for (const auto colPos : iter::range(nCols)) {
					double sum = 0;
					for (const auto rowPos : iter::range(nRows)) {
						sum += prepped[rowPos][colPos] * eig.vectors_[rowPos][comp];
					}
					ret.loadings_[colPos][comp] = sum / singular;
				}
			}
		}
	} else {
		//covariance matrix, columns by columns: its eigenvectors are the loadings
		std::vector<std::vector<double>> cov(nCols, std::vector<double>(nCols, 0));
		for (const auto a : iter::range(nCols)) {
			for (const auto b : iter::range(a, nCols)) {
				double sum = 0;
				for (const auto rowPos : iter::range(nRows)) {
					sum += prepped[rowPos][a] * prepped[rowPos][b];
				}
				const double val = sum / degreesOfFreedom;
				cov[a][b] = val;
				cov[b][a] = val;
			}
		}
		auto eig = SymmetricEigen::decompose(cov, pars.eigenPars_);
		ret.converged_ = eig.converged_;

		ret.eigenvalues_.reserve(numComponents);
		for (const auto comp : iter::range(numComponents)) {
			ret.eigenvalues_.emplace_back(eig.values_[comp]);
		}
		ret.loadings_ = std::vector<std::vector<double>>(nCols,
				std::vector<double>(numComponents, 0));
		for (const auto colPos : iter::range(nCols)) {
			for (const auto comp : iter::range(numComponents)) {
				ret.loadings_[colPos][comp] = eig.vectors_[colPos][comp];
			}
		}
		ret.scores_ = std::vector<std::vector<double>>(nRows,
				std::vector<double>(numComponents, 0));
		for (const auto rowPos : iter::range(nRows)) {
			for (const auto comp : iter::range(numComponents)) {
				double sum = 0;
				for (const auto colPos : iter::range(nCols)) {
					sum += prepped[rowPos][colPos] * eig.vectors_[colPos][comp];
				}
				ret.scores_[rowPos][comp] = sum;
			}
		}
	}

	//the fractions are of all the variance there is, not just of the components kept
	double totalVariance = 0;
	for (const auto colPos : iter::range(nCols)) {
		double sumSq = 0;
		for (const auto rowPos : iter::range(nRows)) {
			sumSq += prepped[rowPos][colPos] * prepped[rowPos][colPos];
		}
		totalVariance += sumSq / degreesOfFreedom;
	}
	ret.varianceExplained_ = std::vector<double>(ret.eigenvalues_.size(), 0);
	if (totalVariance > 0) {
		for (const auto comp : iter::range(ret.eigenvalues_.size())) {
			ret.varianceExplained_[comp] = std::max<double>(ret.eigenvalues_[comp], 0)
					/ totalVariance;
		}
	}
	return ret;
}

}  // namespace njhseq
