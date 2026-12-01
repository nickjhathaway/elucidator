#include <catch_amalgamated.hpp>
#include <random>

#include "elucidator/objects/SortedKmers/SortedKmers.hpp"
#include <njhseq/helpers/seqUtil.hpp>

using namespace njhseq;

namespace {

std::string randomSeq(std::mt19937_64 & gen, size_t len, const std::string & alphabet = "ACGT") {
	std::uniform_int_distribution<size_t> pick(0, alphabet.size() - 1);
	std::string ret(len, 'A');
	for (auto & base : ret) {
		base = alphabet[pick(gen)];
	}
	return ret;
}

//the one-edit sources of a k-mer, built on strings
std::set<std::pair<std::string, KmerEditType>> oneEditSourcesByString(const std::string & kmer) {
	std::set<std::pair<std::string, KmerEditType>> ret;
	const std::string bases = "ACGT";
	const auto klen = kmer.size();
	for (size_t pos = 0; pos < klen; ++pos) {
		for (const char base : bases) {
			if (base != kmer[pos]) {
				auto changed = kmer;
				changed[pos] = base;
				ret.emplace(changed, KmerEditType::substitution);
			}
		}
	}
	for (size_t pos = 0; pos <= klen; ++pos) {
		for (const char base : bases) {
			const auto longer = kmer.substr(0, pos) + base + kmer.substr(pos);
			ret.emplace(longer.substr(0, klen), KmerEditType::readDeletion);
			ret.emplace(longer.substr(1), KmerEditType::readDeletion);
		}
	}
	for (size_t pos = 0; pos < klen; ++pos) {
		const auto shorter = kmer.substr(0, pos) + kmer.substr(pos + 1);
		for (const char base : bases) {
			ret.emplace(shorter + base, KmerEditType::readInsertion);
			ret.emplace(base + shorter, KmerEditType::readInsertion);
		}
	}
	return ret;
}

std::string writeFasta(const bfs::path & fnp, const std::vector<std::string> & seqs) {
	std::ofstream out(fnp.string());
	for (const auto & seq : iter::enumerate(seqs)) {
		out << ">seq" << seq.index << "\n" << seq.element << "\n";
	}
	return fnp.string();
}

}  // namespace

TEST_CASE("forEachOneEditSource matches the string definition", "[SortedKmers]") {
	std::mt19937_64 gen(3);
	for (const uint32_t klen : {1U, 2U, 5U, 17U, 30U, 31U}) {
		const TwoBitKmerEncoder encoder(klen);
		for (uint32_t rep = 0; rep < 50; ++rep) {
			const auto kmer = randomSeq(gen, klen);
			const auto expected = oneEditSourcesByString(kmer);
			std::set<std::pair<std::string, KmerEditType>> found;
			uint64_t calls = 0;
			const bool finished = forEachOneEditSource(encoder.encode(kmer), klen, [&](uint64_t code, KmerEditType type) {
				REQUIRE(code <= encoder.mask());
				found.emplace(encoder.decode(code), type);
				++calls;
				return true;
			});
			CHECK(finished);
			REQUIRE(found == expected);
			CHECK(calls == 3 * klen + 8 * (klen + 1) + 8 * klen);
		}
	}
	//stopping early
	const TwoBitKmerEncoder encoder(31);
	uint64_t calls = 0;
	CHECK_FALSE(forEachOneEditSource(encoder.encode(std::string(31, 'A')), 31, [&calls](uint64_t, KmerEditType) {
		return ++calls < 5;
	}));
	CHECK(calls == 5);
}

TEST_CASE("SortedKmerFile round trip and buffered reading", "[SortedKmers]") {
	const auto dir = bfs::temp_directory_path() / bfs::unique_path("sortedKmersTest-%%%%-%%%%");
	bfs::create_directories(dir);
	std::vector<uint64_t> codes;
	for (uint64_t code = 0; code < 10007; ++code) {
		codes.emplace_back(code * 3 + 1);
	}
	const auto fnp = dir / "test.kmers";
	SortedKmerFile::write(fnp, 17, SortedKmerFile::canonicalFlag, codes, false);
	CHECK_THROWS(SortedKmerFile::write(fnp, 17, SortedKmerFile::canonicalFlag, codes, false));
	const auto header = SortedKmerFile::readHeader(fnp);
	CHECK(header.klen == 17);
	CHECK(header.canonical());
	CHECK(header.count == codes.size());
	SortedKmerFile::Header readHeader;
	CHECK(SortedKmerFile::read(fnp, readHeader) == codes);
	SortedKmerFile::Reader reader(fnp, 100);
	std::vector<uint64_t> streamed;
	uint64_t code = 0;
	while (reader.next(code)) {
		streamed.emplace_back(code);
	}
	CHECK(streamed == codes);

	const auto empty = dir / "empty.kmers";
	SortedKmerFile::write(empty, 31, SortedKmerFile::canonicalFlag, std::vector<uint64_t>{}, false);
	SortedKmerFile::Reader emptyReader(empty);
	CHECK_FALSE(emptyReader.next(code));

	{
		std::ofstream bad((dir / "bad.kmers").string());
		bad << "not a k-mer file";
	}
	CHECK_THROWS(SortedKmerFile::readHeader(dir / "bad.kmers"));
	bfs::remove_all(dir);
}

TEST_CASE("sortedCanonicalKmersFromFasta and SortedKmerLookup", "[SortedKmers]") {
	const auto dir = bfs::temp_directory_path() / bfs::unique_path("sortedKmersTest-%%%%-%%%%");
	bfs::create_directories(dir);
	std::mt19937_64 gen(5);
	std::vector<std::string> seqs;
	for (uint32_t rep = 0; rep < 20; ++rep) {
		seqs.emplace_back(randomSeq(gen, 2000, "ACGTACGTACGTACGTacgtN"));
	}
	//a repeat and its reverse complement, so dedup is exercised
	seqs.emplace_back(seqs.front().substr(100, 500));
	seqs.emplace_back(seqUtil::reverseComplement(seqs.front().substr(100, 500), "DNA"));
	const auto fasta = writeFasta(dir / "test.fasta", seqs);
	for (const uint32_t klen : {5U, 21U, 31U}) {
		const TwoBitKmerEncoder encoder(klen);
		std::set<uint64_t> expected;
		uint64_t expectedPositions = 0;
		for (const auto & seq : seqs) {
			for (const auto code : encoder.canonicalKmers(seq)) {
				expected.emplace(code);
				++expectedPositions;
			}
		}
		for (const uint32_t numThreads : {1U, 4U}) {
			uint64_t positions = 0;
			const auto codes = sortedCanonicalKmersFromFasta(fasta, klen, numThreads, positions);
			CHECK(positions == expectedPositions);
			REQUIRE(codes == std::vector<uint64_t>(expected.begin(), expected.end()));
		}
		const std::vector<uint64_t> codes(expected.begin(), expected.end());
		for (const uint32_t indexBits : {4U, 26U}) {
			const SortedKmerLookup lookup(codes, klen, indexBits);
			for (const auto & codeEnum : iter::enumerate(codes)) {
				REQUIRE(lookup.find(codeEnum.element) == codeEnum.index);
			}
			for (uint32_t rep = 0; rep < 2000; ++rep) {
				const auto code = encoder.encode(randomSeq(gen, klen));
				CHECK((SortedKmerLookup::npos != lookup.find(code)) == njh::in(code, expected));
			}
		}
	}
	bfs::remove_all(dir);
}
