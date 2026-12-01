/*
 * SortedKmers.cpp
 *
 *  Created on: Dec 1, 2026
 *      Author: nick
 */

#include "SortedKmers.hpp"

#include <njhseq/IO/SeqIO/SeqInput.hpp>
#include <njhcpp/concurrency.h>

namespace njhseq {

namespace {

[[noreturn]] void throwFileError(const std::string & func, const bfs::path & fnp, const std::string & what) {
	std::stringstream ss;
	ss << func << ", error, " << fnp << ": " << what << "\n";
	throw std::runtime_error{ss.str()};
}

}  // namespace

void SortedKmerFile::write(const bfs::path & fnp, const Header & header, const uint64_t * codes, bool overWrite) {
	if (bfs::exists(fnp) && !overWrite) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "already exists, use overWrite");
	}
	std::ofstream out(fnp.string(), std::ios::binary | std::ios::trunc);
	if (!out) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "can't open for writing");
	}
	out.write(magic.data(), magic.size());
	out.write(reinterpret_cast<const char *>(&header.klen), sizeof(header.klen));
	out.write(reinterpret_cast<const char *>(&header.flags), sizeof(header.flags));
	out.write(reinterpret_cast<const char *>(&header.count), sizeof(header.count));
	//write in chunks, a single write of many GB isn't portable
	const uint64_t chunk = 1ULL << 24U;
	for (uint64_t start = 0; start < header.count; start += chunk) {
		const uint64_t n = std::min(chunk, header.count - start);
		out.write(reinterpret_cast<const char *>(codes + start), static_cast<std::streamsize>(n * sizeof(uint64_t)));
	}
	if (!out) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "failed writing");
	}
}

void SortedKmerFile::write(const bfs::path & fnp, uint32_t klen, uint32_t flags, const std::vector<uint64_t> & codes,
		bool overWrite) {
	Header header;
	header.klen = klen;
	header.flags = flags;
	header.count = codes.size();
	write(fnp, header, codes.data(), overWrite);
}

namespace {

SortedKmerFile::Header readHeaderFrom(std::istream & in, const bfs::path & fnp) {
	std::array<char, 8> fileMagic{};
	in.read(fileMagic.data(), fileMagic.size());
	if (!in || fileMagic != SortedKmerFile::magic) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "isn't a sorted k-mer file (bad magic)");
	}
	SortedKmerFile::Header header;
	in.read(reinterpret_cast<char *>(&header.klen), sizeof(header.klen));
	in.read(reinterpret_cast<char *>(&header.flags), sizeof(header.flags));
	in.read(reinterpret_cast<char *>(&header.count), sizeof(header.count));
	if (!in) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "truncated header");
	}
	return header;
}

}  // namespace

SortedKmerFile::Header SortedKmerFile::readHeader(const bfs::path & fnp) {
	std::ifstream in(fnp.string(), std::ios::binary);
	if (!in) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "can't open");
	}
	return readHeaderFrom(in, fnp);
}

std::vector<uint64_t> SortedKmerFile::read(const bfs::path & fnp, Header & header) {
	std::ifstream in(fnp.string(), std::ios::binary);
	if (!in) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "can't open");
	}
	header = readHeaderFrom(in, fnp);
	std::vector<uint64_t> codes(header.count);
	const uint64_t chunk = 1ULL << 24U;
	for (uint64_t start = 0; start < header.count; start += chunk) {
		const uint64_t n = std::min(chunk, header.count - start);
		in.read(reinterpret_cast<char *>(codes.data() + start), static_cast<std::streamsize>(n * sizeof(uint64_t)));
	}
	if (!in) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "truncated, header says " + estd::to_string(header.count) + " codes");
	}
	return codes;
}

SortedKmerFile::Reader::Reader(const bfs::path & fnp, size_t bufferCodes) :
		fnp_(fnp), in_(fnp.string(), std::ios::binary), buffer_(std::max<size_t>(1, bufferCodes)) {
	if (!in_) {
		throwFileError(__PRETTY_FUNCTION__, fnp, "can't open");
	}
	header_ = readHeaderFrom(in_, fnp);
	remaining_ = header_.count;
}

bool SortedKmerFile::Reader::fill() {
	if (0 == remaining_) {
		return false;
	}
	const size_t n = static_cast<size_t>(std::min<uint64_t>(remaining_, buffer_.size()));
	in_.read(reinterpret_cast<char *>(buffer_.data()), static_cast<std::streamsize>(n * sizeof(uint64_t)));
	if (!in_) {
		throwFileError(__PRETTY_FUNCTION__, fnp_, "truncated, header says " + estd::to_string(header_.count) + " codes");
	}
	remaining_ -= n;
	filled_ = n;
	pos_ = 0;
	return true;
}

bool SortedKmerFile::Reader::next(uint64_t & code) {
	if (pos_ == filled_ && !fill()) {
		return false;
	}
	code = buffer_[pos_++];
	return true;
}

std::vector<uint64_t> sortedCanonicalKmersFromFasta(const bfs::path & fasta, uint32_t klen, uint32_t numThreads,
		uint64_t & kmerPositions) {
	const TwoBitKmerEncoder encoder(klen);
	const uint32_t bucketBits = std::min<uint32_t>(12, 2 * klen);
	const uint32_t shift = 2 * klen - bucketBits;
	const size_t nBuckets = size_t{1} << bucketBits;

	auto forEachCanonical = [&](const auto & func) {
		SeqInput reader(njh::endsWith(fasta.string(), ".gz") ? SeqIOOptions::genFastaInGz(fasta) : SeqIOOptions::genFastaIn(fasta));
		reader.openIn();
		seqInfo seq;
		while (reader.readNextRead(seq)) {
			encoder.forEachKmer(seq.seq_, [&func](size_t, uint64_t fwd, uint64_t rev) {
				func(std::min(fwd, rev));
			});
		}
	};

	std::vector<uint64_t> starts(nBuckets + 1, 0);
	forEachCanonical([&starts, shift](uint64_t code) {
		++starts[(code >> shift) + 1];
	});
	for (size_t bucket = 0; bucket < nBuckets; ++bucket) {
		starts[bucket + 1] += starts[bucket];
	}
	kmerPositions = starts[nBuckets];

	std::vector<uint64_t> codes(kmerPositions);
	{
		std::vector<uint64_t> cursor(starts.begin(), starts.end() - 1);
		uint64_t placed = 0;
		forEachCanonical([&](uint64_t code) {
			auto & at = cursor[code >> shift];
			//guards against the fasta changing between the two passes
			if (at < codes.size()) {
				codes[at] = code;
			}
			++at;
			++placed;
		});
		if (placed != kmerPositions) {
			throwFileError(__PRETTY_FUNCTION__, fasta, "changed between reads, k-mer count went from " +
					estd::to_string(kmerPositions) + " to " + estd::to_string(placed));
		}
	}

	//sort and dedupe each bucket in place, remembering where each bucket's unique codes end
	std::vector<uint64_t> uniqueEnds(nBuckets, 0);
	std::atomic<size_t> nextBucket{0};
	std::function<void()> sortBuckets = [&]() {
		for (size_t bucket = nextBucket++; bucket < nBuckets; bucket = nextBucket++) {
			const auto begin = codes.begin() + static_cast<std::ptrdiff_t>(starts[bucket]);
			const auto end = codes.begin() + static_cast<std::ptrdiff_t>(starts[bucket + 1]);
			std::sort(begin, end);
			uniqueEnds[bucket] = static_cast<uint64_t>(std::unique(begin, end) - codes.begin());
		}
	};
	njh::concurrent::runVoidFunctionThreaded(sortBuckets, std::max<uint32_t>(1, numThreads));

	uint64_t out = 0;
	for (size_t bucket = 0; bucket < nBuckets; ++bucket) {
		const auto begin = codes.begin() + static_cast<std::ptrdiff_t>(starts[bucket]);
		const auto end = codes.begin() + static_cast<std::ptrdiff_t>(uniqueEnds[bucket]);
		out = static_cast<uint64_t>(std::move(begin, end, codes.begin() + static_cast<std::ptrdiff_t>(out)) - codes.begin());
	}
	codes.resize(out);
	return codes;
}

SortedKmerLookup::SortedKmerLookup(const std::vector<uint64_t> & codes, uint32_t klen, uint32_t indexBits) :
		codes_(codes) {
	const uint32_t bits = std::min(indexBits, 2 * klen);
	shift_ = 2 * klen - bits;
	const size_t nBuckets = size_t{1} << bits;
	starts_.assign(nBuckets + 1, 0);
	for (const auto code : codes_) {
		++starts_[(code >> shift_) + 1];
	}
	for (size_t bucket = 0; bucket < nBuckets; ++bucket) {
		starts_[bucket + 1] += starts_[bucket];
	}
}

}  // namespace njhseq
