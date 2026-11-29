/*
 * SymmetricEigen.cpp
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

#include "SymmetricEigen.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>


namespace njhseq {


std::vector<double> SymmetricEigen::Result::fractionOfTotal() const {
	std::vector<double> ret(values_.size(), 0);
	double total = 0;
	for (const auto val : values_) {
		total += std::max<double>(val, 0);
	}
	if (total <= 0) {
		return ret;
	}
	for (const auto pos : iter::range(values_.size())) {
		ret[pos] = std::max<double>(values_[pos], 0) / total;
	}
	return ret;
}

SymmetricEigen::Result SymmetricEigen::decompose(
		std::vector<std::vector<double>> matrix) {
	return decompose(std::move(matrix), Pars { });
}

SymmetricEigen::Result SymmetricEigen::decompose(
		std::vector<std::vector<double>> matrix, const Pars & pars) {
	const auto n = matrix.size();
	if (0 == n) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, input matrix is empty" << "\n";
		throw std::runtime_error { ss.str() };
	}
	for (const auto rowPos : iter::range(n)) {
		if (matrix[rowPos].size() != n) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, input matrix must be square" << "\n";
			ss << "row " << rowPos << " holds " << matrix[rowPos].size()
					<< " values, expected " << n << "\n";
			throw std::runtime_error { ss.str() };
		}
	}
	//the rotations assume symmetry, so a caller that passes something else would
	//silently get an answer for a matrix that was never supplied
	for (const auto rowPos : iter::range(n)) {
		for (const auto colPos : iter::range(rowPos + 1, n)) {
			const auto diff = std::abs(matrix[rowPos][colPos] - matrix[colPos][rowPos]);
			const auto scale = std::max<double>(1,
					std::max(std::abs(matrix[rowPos][colPos]),
							std::abs(matrix[colPos][rowPos])));
			if (diff > 1e-8 * scale) {
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error, input matrix must be symmetric" << "\n";
				ss << "element [" << rowPos << "][" << colPos << "] is "
						<< matrix[rowPos][colPos] << " but [" << colPos << "][" << rowPos
						<< "] is " << matrix[colPos][rowPos] << "\n";
				throw std::runtime_error { ss.str() };
			}
		}
	}

	//vectors starts as the identity and accumulates each rotation
	std::vector<std::vector<double>> vectors(n, std::vector<double>(n, 0));
	for (const auto pos : iter::range(n)) {
		vectors[pos][pos] = 1;
	}

	auto sumOffDiagonalSquared = [&matrix,&n]() {
		double ret = 0;
		for (const auto rowPos : iter::range(n)) {
			for (const auto colPos : iter::range(rowPos + 1, n)) {
				ret += matrix[rowPos][colPos] * matrix[rowPos][colPos];
			}
		}
		return ret;
	};

	uint32_t sweep = 0;
	bool converged = (sumOffDiagonalSquared() <= pars.tolerance_);
	for (; !converged && sweep < pars.maxSweeps_; ++sweep) {
		for (const auto p : iter::range(n)) {
			for (const auto q : iter::range(p + 1, n)) {
				const auto apq = matrix[p][q];
				if (0 == apq) {
					continue;
				}
				//the rotation that zeroes matrix[p][q], in the form that avoids
				//cancellation when the diagonal entries are close together
				const double theta = (matrix[q][q] - matrix[p][p]) / (2 * apq);
				const double t = (theta >= 0 ? 1.0 : -1.0)
						/ (std::abs(theta) + std::sqrt(theta * theta + 1.0));
				const double c = 1.0 / std::sqrt(t * t + 1.0);
				const double s = t * c;

				matrix[p][p] -= t * apq;
				matrix[q][q] += t * apq;
				matrix[p][q] = 0;
				matrix[q][p] = 0;
				for (const auto k : iter::range(n)) {
					if (k == p || k == q) {
						continue;
					}
					const auto akp = matrix[k][p];
					const auto akq = matrix[k][q];
					matrix[k][p] = c * akp - s * akq;
					matrix[p][k] = matrix[k][p];
					matrix[k][q] = s * akp + c * akq;
					matrix[q][k] = matrix[k][q];
				}
				for (const auto k : iter::range(n)) {
					const auto vkp = vectors[k][p];
					const auto vkq = vectors[k][q];
					vectors[k][p] = c * vkp - s * vkq;
					vectors[k][q] = s * vkp + c * vkq;
				}
			}
		}
		converged = (sumOffDiagonalSquared() <= pars.tolerance_);
	}

	Result ret;
	ret.sweeps_ = sweep;
	ret.converged_ = converged;
	std::vector<double> values(n, 0);
	for (const auto pos : iter::range(n)) {
		values[pos] = matrix[pos][pos];
	}

	//order the columns of vectors by their eigenvalue, largest first
	std::vector<uint32_t> order(n, 0);
	std::iota(order.begin(), order.end(), 0);
	std::sort(order.begin(), order.end(),
			[&values](uint32_t lhs, uint32_t rhs) {
				return values[lhs] > values[rhs];
			});
	ret.values_.reserve(n);
	for (const auto pos : order) {
		ret.values_.emplace_back(values[pos]);
	}
	ret.vectors_ = std::vector<std::vector<double>>(n, std::vector<double>(n, 0));
	for (const auto rowPos : iter::range(n)) {
		for (const auto colPos : iter::range(n)) {
			ret.vectors_[rowPos][colPos] = vectors[rowPos][order[colPos]];
		}
	}
	setSignConvention(ret);
	return ret;
}

void SymmetricEigen::setSignConvention(Result & res) {
	if (res.vectors_.empty()) {
		return;
	}
	const auto nRows = res.vectors_.size();
	const auto nCols = res.vectors_.front().size();
	for (const auto colPos : iter::range(nCols)) {
		uint32_t largestPos = 0;
		double largest = 0;
		for (const auto rowPos : iter::range(nRows)) {
			if (std::abs(res.vectors_[rowPos][colPos]) > largest) {
				largest = std::abs(res.vectors_[rowPos][colPos]);
				largestPos = rowPos;
			}
		}
		if (res.vectors_[largestPos][colPos] < 0) {
			for (const auto rowPos : iter::range(nRows)) {
				res.vectors_[rowPos][colPos] = -res.vectors_[rowPos][colPos];
			}
		}
	}
}

}  // namespace njhseq
