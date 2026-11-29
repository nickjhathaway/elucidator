#include <catch_amalgamated.hpp>
#include "elucidator/objects/MathObjects/SymmetricEigen.hpp"

#include <cmath>

using namespace njhseq;

namespace {
//V * diag(values) * V^T, which has to come back as the matrix that was decomposed
std::vector<std::vector<double>> reconstruct(const SymmetricEigen::Result & res) {
	const auto n = res.vectors_.size();
	std::vector<std::vector<double>> ret(n, std::vector<double>(n, 0));
	for (const auto i : iter::range(n)) {
		for (const auto j : iter::range(n)) {
			double sum = 0;
			for (const auto k : iter::range(n)) {
				sum += res.vectors_[i][k] * res.values_[k] * res.vectors_[j][k];
			}
			ret[i][j] = sum;
		}
	}
	return ret;
}

//a fixed symmetric matrix with no particular structure to it
std::vector<std::vector<double>> aSymmetricMatrix() {
	return std::vector<std::vector<double>> {
		{  4.0,  1.5, -2.0,  0.5,  3.0 },
		{  1.5, -1.0,  0.25, 2.0, -0.5 },
		{ -2.0,  0.25, 6.0, -1.5,  1.0 },
		{  0.5,  2.0, -1.5,  0.0,  2.5 },
		{  3.0, -0.5,  1.0,  2.5, -3.0 } };
}
}  // namespace

TEST_CASE("SymmetricEigen on a diagonal matrix returns the diagonal, largest first",
		"[SymmetricEigen]") {
	auto res = SymmetricEigen::decompose( { { 3, 0, 0 }, { 0, 1, 0 }, { 0, 0, 2 } });
	REQUIRE(res.converged_);
	REQUIRE(3 == res.values_.size());
	REQUIRE(res.values_[0] == Catch::Approx(3.0).margin(1e-9));
	REQUIRE(res.values_[1] == Catch::Approx(2.0).margin(1e-9));
	REQUIRE(res.values_[2] == Catch::Approx(1.0).margin(1e-9));
}

TEST_CASE("SymmetricEigen on [[2,1],[1,2]] gives 3 and 1 with the expected vectors",
		"[SymmetricEigen]") {
	auto res = SymmetricEigen::decompose( { { 2, 1 }, { 1, 2 } });
	REQUIRE(res.converged_);
	REQUIRE(res.values_[0] == Catch::Approx(3.0).margin(1e-9));
	REQUIRE(res.values_[1] == Catch::Approx(1.0).margin(1e-9));
	const double invSqrt2 = 1.0 / std::sqrt(2.0);
	//the sign convention puts the largest magnitude element of each vector positive
	REQUIRE(res.vectors_[0][0] == Catch::Approx(invSqrt2).margin(1e-9));
	REQUIRE(res.vectors_[1][0] == Catch::Approx(invSqrt2).margin(1e-9));
	REQUIRE(std::abs(res.vectors_[0][1]) == Catch::Approx(invSqrt2).margin(1e-9));
	REQUIRE(std::abs(res.vectors_[1][1]) == Catch::Approx(invSqrt2).margin(1e-9));
}

TEST_CASE("SymmetricEigen handles a repeated eigenvalue", "[SymmetricEigen]") {
	//3I + J, so one eigenvalue of 6 and a repeated one of 3
	auto res = SymmetricEigen::decompose( { { 4, 1, 1 }, { 1, 4, 1 }, { 1, 1, 4 } });
	REQUIRE(res.converged_);
	REQUIRE(res.values_[0] == Catch::Approx(6.0).margin(1e-9));
	REQUIRE(res.values_[1] == Catch::Approx(3.0).margin(1e-9));
	REQUIRE(res.values_[2] == Catch::Approx(3.0).margin(1e-9));
	//the vector for the distinct eigenvalue is the all ones direction
	const double invSqrt3 = 1.0 / std::sqrt(3.0);
	for (const auto rowPos : iter::range<uint32_t>(0, 3)) {
		REQUIRE(res.vectors_[rowPos][0] == Catch::Approx(invSqrt3).margin(1e-9));
	}
}

TEST_CASE("SymmetricEigen eigenvalues sum to the trace", "[SymmetricEigen]") {
	auto mat = aSymmetricMatrix();
	double trace = 0;
	for (const auto pos : iter::range(mat.size())) {
		trace += mat[pos][pos];
	}
	auto res = SymmetricEigen::decompose(mat);
	REQUIRE(res.converged_);
	double sum = 0;
	for (const auto val : res.values_) {
		sum += val;
	}
	REQUIRE(sum == Catch::Approx(trace).margin(1e-9));
}

TEST_CASE("SymmetricEigen eigenvectors are orthonormal", "[SymmetricEigen]") {
	auto res = SymmetricEigen::decompose(aSymmetricMatrix());
	REQUIRE(res.converged_);
	const auto n = res.vectors_.size();
	for (const auto a : iter::range(n)) {
		for (const auto b : iter::range(n)) {
			double dot = 0;
			for (const auto rowPos : iter::range(n)) {
				dot += res.vectors_[rowPos][a] * res.vectors_[rowPos][b];
			}
			REQUIRE(dot == Catch::Approx(a == b ? 1.0 : 0.0).margin(1e-9));
		}
	}
}

TEST_CASE("SymmetricEigen reconstructs the matrix it decomposed", "[SymmetricEigen]") {
	auto mat = aSymmetricMatrix();
	auto res = SymmetricEigen::decompose(mat);
	REQUIRE(res.converged_);
	auto rebuilt = reconstruct(res);
	for (const auto i : iter::range(mat.size())) {
		for (const auto j : iter::range(mat.size())) {
			REQUIRE(rebuilt[i][j] == Catch::Approx(mat[i][j]).margin(1e-8));
		}
	}
}

TEST_CASE("SymmetricEigen puts the largest magnitude element of each vector positive",
		"[SymmetricEigen]") {
	auto res = SymmetricEigen::decompose(aSymmetricMatrix());
	const auto n = res.vectors_.size();
	for (const auto colPos : iter::range(n)) {
		double largest = 0;
		double signedLargest = 0;
		for (const auto rowPos : iter::range(n)) {
			if (std::abs(res.vectors_[rowPos][colPos]) > largest) {
				largest = std::abs(res.vectors_[rowPos][colPos]);
				signedLargest = res.vectors_[rowPos][colPos];
			}
		}
		REQUIRE(signedLargest > 0);
	}
}

TEST_CASE("SymmetricEigen rejects input it cannot decompose", "[SymmetricEigen]") {
	SECTION("empty") {
		REQUIRE_THROWS_AS(SymmetricEigen::decompose( { }), std::runtime_error);
	}
	SECTION("not square") {
		REQUIRE_THROWS_AS(SymmetricEigen::decompose( { { 1, 2, 3 }, { 2, 1, 3 } }),
				std::runtime_error);
	}
	SECTION("not symmetric") {
		REQUIRE_THROWS_AS(SymmetricEigen::decompose( { { 1, 2 }, { 3, 1 } }),
				std::runtime_error);
	}
}

TEST_CASE("SymmetricEigen fractionOfTotal sums to one and floors negatives",
		"[SymmetricEigen]") {
	SymmetricEigen::Result res;
	res.values_ = { 3.0, 1.0, -1e-15 };
	auto fracs = res.fractionOfTotal();
	REQUIRE(3 == fracs.size());
	REQUIRE(fracs[0] == Catch::Approx(0.75).margin(1e-9));
	REQUIRE(fracs[1] == Catch::Approx(0.25).margin(1e-9));
	REQUIRE(fracs[2] == Catch::Approx(0.0).margin(1e-9));
}
