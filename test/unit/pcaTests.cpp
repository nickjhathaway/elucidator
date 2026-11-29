#include <catch_amalgamated.hpp>
#include "elucidator/objects/MathObjects/PCA.hpp"

#include <cmath>

using namespace njhseq;

namespace {
double columnVariance(const std::vector<std::vector<double>> & mat, uint32_t colPos) {
	const auto n = mat.size();
	double sum = 0;
	for (const auto rowPos : iter::range(n)) {
		sum += mat[rowPos][colPos];
	}
	const double mean = sum / n;
	double sumSq = 0;
	for (const auto rowPos : iter::range(n)) {
		const double diff = mat[rowPos][colPos] - mean;
		sumSq += diff * diff;
	}
	return sumSq / (n - 1);
}
}  // namespace

TEST_CASE("PCA on two uncorrelated columns recovers their variances", "[PCA]") {
	//columns are centered and orthogonal to each other, so the components are the
	//columns themselves: variances 14/4 = 3.5 and 10/4 = 2.5
	std::vector<std::vector<double>> data { { -2, 2 }, { -1, -1 }, { 0, -2 },
			{ 1, -1 }, { 2, 2 } };
	auto res = PCA::run(data);
	REQUIRE(res.converged_);
	REQUIRE_FALSE(res.usedGramMatrix_);  //5 rows, 2 columns, so the covariance matrix
	REQUIRE(2 == res.numComponents());
	REQUIRE(res.eigenvalues_[0] == Catch::Approx(3.5).margin(1e-9));
	REQUIRE(res.eigenvalues_[1] == Catch::Approx(2.5).margin(1e-9));
	REQUIRE(res.varianceExplained_[0] == Catch::Approx(3.5 / 6.0).margin(1e-9));
	REQUIRE(res.varianceExplained_[1] == Catch::Approx(2.5 / 6.0).margin(1e-9));
}

TEST_CASE("PCA puts all the variance on one component when the columns are collinear",
		"[PCA]") {
	std::vector<std::vector<double>> data { { 1, 2 }, { 2, 4 }, { 3, 6 }, { 4, 8 } };
	auto res = PCA::run(data);
	REQUIRE(res.converged_);
	REQUIRE(res.varianceExplained_[0] == Catch::Approx(1.0).margin(1e-9));
	REQUIRE(res.eigenvalues_[1] == Catch::Approx(0.0).margin(1e-9));
}

TEST_CASE("PCA uses the gram matrix when there are fewer rows than columns", "[PCA]") {
	//three unit vectors in five dimensions: the centered gram matrix has
	//eigenvalues 1, 1, 0, so two components of variance 0.5 each
	std::vector<std::vector<double>> data { { 1, 0, 0, 0, 0 }, { 0, 1, 0, 0, 0 },
			{ 0, 0, 1, 0, 0 } };
	auto res = PCA::run(data);
	REQUIRE(res.converged_);
	REQUIRE(res.usedGramMatrix_);
	//capped at rows - 1, past which there is no variance left to describe
	REQUIRE(2 == res.numComponents());
	REQUIRE(res.eigenvalues_[0] == Catch::Approx(0.5).margin(1e-9));
	REQUIRE(res.eigenvalues_[1] == Catch::Approx(0.5).margin(1e-9));
	REQUIRE(res.varianceExplained_[0] == Catch::Approx(0.5).margin(1e-9));
	REQUIRE(res.varianceExplained_[1] == Catch::Approx(0.5).margin(1e-9));
	REQUIRE(3 == res.scores_.size());
	REQUIRE(5 == res.loadings_.size());
}

TEST_CASE("PCA scores have the variance of their component and are uncorrelated", "[PCA]") {
	std::vector<std::vector<double>> data { { 2.5, 1.0, -3.0 }, { 0.5, 2.0, 1.0 }, {
			-1.5, 0.5, 2.0 }, { 3.0, -2.0, 0.5 }, { -2.0, 1.5, -1.0 }, { 1.0, -0.5,
			2.5 } };
	auto res = PCA::run(data);
	REQUIRE(res.converged_);
	REQUIRE(3 == res.numComponents());
	for (const auto comp : iter::range(res.numComponents())) {
		REQUIRE(columnVariance(res.scores_, comp)
				== Catch::Approx(res.eigenvalues_[comp]).margin(1e-8));
	}
	//different components describe different directions, so their scores don't covary
	for (const auto a : iter::range(res.numComponents())) {
		for (const auto b : iter::range(a + 1, res.numComponents())) {
			double dot = 0;
			for (const auto rowPos : iter::range(res.scores_.size())) {
				dot += res.scores_[rowPos][a] * res.scores_[rowPos][b];
			}
			REQUIRE(dot == Catch::Approx(0.0).margin(1e-8));
		}
	}
}

TEST_CASE("PCA eigenvalues account for all the variance when every component is kept",
		"[PCA]") {
	std::vector<std::vector<double>> data { { 2.5, 1.0, -3.0 }, { 0.5, 2.0, 1.0 }, {
			-1.5, 0.5, 2.0 }, { 3.0, -2.0, 0.5 }, { -2.0, 1.5, -1.0 }, { 1.0, -0.5,
			2.5 } };
	auto res = PCA::run(data);
	double totalInput = 0;
	for (const auto colPos : iter::range<uint32_t>(0, 3)) {
		totalInput += columnVariance(data, colPos);
	}
	double totalComponents = 0;
	for (const auto val : res.eigenvalues_) {
		totalComponents += val;
	}
	REQUIRE(totalComponents == Catch::Approx(totalInput).margin(1e-8));
	double totalFraction = 0;
	for (const auto frac : res.varianceExplained_) {
		totalFraction += frac;
	}
	REQUIRE(totalFraction == Catch::Approx(1.0).margin(1e-8));
}

TEST_CASE("PCA records the means it subtracted", "[PCA]") {
	std::vector<std::vector<double>> data { { 10, 100 }, { 20, 300 }, { 30, 200 } };
	auto res = PCA::run(data);
	REQUIRE(res.columnMeans_[0] == Catch::Approx(20.0).margin(1e-9));
	REQUIRE(res.columnMeans_[1] == Catch::Approx(200.0).margin(1e-9));
	REQUIRE(res.columnScales_[0] == Catch::Approx(1.0).margin(1e-9));
}

TEST_CASE("PCA numRetained keeps only the leading components", "[PCA]") {
	std::vector<std::vector<double>> data { { 2.5, 1.0, -3.0 }, { 0.5, 2.0, 1.0 }, {
			-1.5, 0.5, 2.0 }, { 3.0, -2.0, 0.5 }, { -2.0, 1.5, -1.0 }, { 1.0, -0.5,
			2.5 } };
	PCA::Pars pars;
	pars.numRetained_ = 2;
	auto res = PCA::run(data, pars);
	REQUIRE(2 == res.numComponents());
	REQUIRE(2 == res.scores_.front().size());
	REQUIRE(2 == res.loadings_.front().size());
	//the fractions are still of all the variance, so two of three won't reach one
	double totalFraction = 0;
	for (const auto frac : res.varianceExplained_) {
		totalFraction += frac;
	}
	REQUIRE(totalFraction < 1.0);
}

TEST_CASE("PCA scaling to unit variance equalises columns of very different spread",
		"[PCA]") {
	//the second column swamps the first unless it is scaled
	std::vector<std::vector<double>> data { { -2, -2000 }, { -1, 1000 }, { 0, 2000 },
			{ 1, -1000 }, { 2, 0 } };
	PCA::Pars pars;
	pars.scaleToUnitVariance_ = true;
	auto res = PCA::run(data, pars);
	REQUIRE(res.converged_);
	//each scaled column carries a variance of one, so two columns total two
	double totalComponents = 0;
	for (const auto val : res.eigenvalues_) {
		totalComponents += val;
	}
	REQUIRE(totalComponents == Catch::Approx(2.0).margin(1e-8));
	REQUIRE(res.columnScales_[1] > res.columnScales_[0]);
}

TEST_CASE("PCA leaves a column that never varies at a scale of one", "[PCA]") {
	std::vector<std::vector<double>> data { { 1, 5 }, { 2, 5 }, { 3, 5 } };
	PCA::Pars pars;
	pars.scaleToUnitVariance_ = true;
	auto res = PCA::run(data, pars);
	REQUIRE(res.columnScales_[1] == Catch::Approx(1.0).margin(1e-9));
	for (const auto val : res.eigenvalues_) {
		REQUIRE_FALSE(std::isnan(val));
	}
	REQUIRE(res.varianceExplained_[0] == Catch::Approx(1.0).margin(1e-9));
}

TEST_CASE("PCA rejects input it cannot describe", "[PCA]") {
	SECTION("fewer than two rows") {
		REQUIRE_THROWS_AS(PCA::run( { { 1, 2 } }), std::runtime_error);
	}
	SECTION("no columns") {
		REQUIRE_THROWS_AS(PCA::run( { { }, { } }), std::runtime_error);
	}
	SECTION("ragged rows") {
		REQUIRE_THROWS_AS(PCA::run( { { 1, 2 }, { 1, 2, 3 } }), std::runtime_error);
	}
}
