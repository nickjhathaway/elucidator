#pragma once

/*
 * PCA.hpp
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

#include "elucidator/objects/MathObjects/SymmetricEigen.hpp"


namespace njhseq {

/**@brief Principal component analysis of a matrix of rows of values, on one symmetric eigen solve
 *
 * Whichever of the two square matrices that share the eigenvalues is smaller gets decomposed: the
 * rows by rows gram matrix when there are fewer rows than columns, which is the usual shape when
 * rows are samples and columns are sites, and the columns by columns covariance matrix otherwise.
 * So a few hundred samples typed at many thousands of sites costs a few hundred squared, and the
 * larger matrix is never built
 */
class PCA {
public:

	struct Pars {
		bool meanCenter_ = true; /**< subtract each column's mean, which PCA is defined on */
		bool scaleToUnitVariance_ = false; /**< also divide by each column's standard deviation, giving a correlation rather than covariance PCA */
		uint32_t numRetained_ = std::numeric_limits<uint32_t>::max(); /**< how many components to keep */
		SymmetricEigen::Pars eigenPars_; /**< when the eigen solve stops */
	};

	struct Result {
		std::vector<double> eigenvalues_; /**< the variance along each component, largest first */
		std::vector<double> varianceExplained_; /**< the fraction of the total variance each component holds */
		std::vector<std::vector<double>> scores_; /**< scores_[i][j] is row i's coordinate on component j */
		std::vector<std::vector<double>> loadings_; /**< loadings_[a][j] is column a's weight on component j */
		std::vector<double> columnMeans_; /**< the mean subtracted from each input column */
		std::vector<double> columnScales_; /**< the value each input column was divided by, 1 when not scaling */
		bool converged_ = false; /**< whether the eigen solve reached its tolerance */
		bool usedGramMatrix_ = false; /**< whether the rows by rows matrix was the one decomposed */

		/**@brief how many components were kept
		 *
		 * @return the number of components
		 */
		uint32_t numComponents() const;
	};

	/**@brief run PCA over rows of values
	 *
	 * @param data rows of equal length, each row a point and each column a variable
	 * @param pars how to prepare the data and how many components to keep
	 * @return the components, the scores to plot and the loadings
	 * @throws std::runtime_error if there are fewer than two rows, no columns, or ragged rows
	 */
	static Result run(const std::vector<std::vector<double>> & data, const Pars & pars);

	/**@brief run PCA over rows of values, mean centering and keeping every component
	 *
	 * @param data rows of equal length, each row a point and each column a variable
	 * @return the components, the scores to plot and the loadings
	 */
	static Result run(const std::vector<std::vector<double>> & data);

};

}  // namespace njhseq
