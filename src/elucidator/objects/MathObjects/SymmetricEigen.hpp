#pragma once

/*
 * SymmetricEigen.hpp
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

#include <njhseq/common.h>


namespace njhseq {

/**@brief The eigenvalues and eigenvectors of a real symmetric matrix, by cyclic Jacobi rotation
 *
 * Only real symmetric input is handled, which is what a covariance, correlation or gram matrix
 * always is. For that input the eigenvalues come out real and the eigenvectors orthogonal by
 * construction, so no pivoting or balancing is needed and there is no dependency on an external
 * linear algebra library
 *
 * The cost is on the order of n^3, comfortable into a few thousand rows. Past that a Lanczos or
 * randomized method would be wanted instead
 */
class SymmetricEigen {
public:

	struct Pars {
		uint32_t maxSweeps_ = 100; /**< give up after this many sweeps over the off diagonal */
		double tolerance_ = 1e-12; /**< stop once the sum of squared off diagonal entries is below this */
	};

	/**@brief the result of a decomposition, ordered from the largest eigenvalue to the smallest
	 *
	 */
	struct Result {
		std::vector<double> values_; /**< the eigenvalues, largest first */
		std::vector<std::vector<double>> vectors_; /**< vectors_[i][j] is element i of the eigenvector for values_[j] */
		uint32_t sweeps_ = 0; /**< how many sweeps were taken */
		bool converged_ = false; /**< whether the off diagonal reached the tolerance before maxSweeps_ */

		/**@brief the fraction of the total of the eigenvalues that each eigenvalue holds
		 *
		 * Negative eigenvalues, which for a matrix that should be positive semi-definite only
		 * show up as rounding noise, are floored at zero before the total is taken
		 *
		 * @return a fraction per eigenvalue, or zeros when the total is zero
		 */
		std::vector<double> fractionOfTotal() const;
	};

	/**@brief decompose a real symmetric matrix
	 *
	 * @param matrix a square symmetric matrix, taken by value since it is worked on in place
	 * @param pars when to stop
	 * @return the eigenvalues and eigenvectors, largest eigenvalue first
	 * @throws std::runtime_error if the input isn't square, or isn't symmetric to within a tolerance
	 */
	static Result decompose(std::vector<std::vector<double>> matrix, const Pars & pars);

	/**@brief decompose a real symmetric matrix, stopping on the default terms
	 *
	 * @param matrix a square symmetric matrix, taken by value since it is worked on in place
	 * @return the eigenvalues and eigenvectors, largest eigenvalue first
	 */
	static Result decompose(std::vector<std::vector<double>> matrix);

	/**@brief flip the sign of each eigenvector so that its largest magnitude element is positive
	 *
	 * An eigenvector is only defined up to its sign, so without a convention the same input can
	 * come back mirrored from one run to the next and anything plotted from it flips with it
	 *
	 * @param res the result to fix in place
	 */
	static void setSignConvention(Result & res);

};

}  // namespace njhseq
