#pragma once

/*
 * SortedKmers.hpp
 *
 *  Created on: Dec 1, 2026
 *      Author: nick
 */

#include <njhseq/common.h>
#include <njhseq/objects/kmer/TwoBitKmerEncoder.hpp>

namespace njhseq {

/**
 * @brief A binary file of sorted, unique TwoBitKmerEncoder codes
 *
 * Layout (native byte order): 8-byte magic "NJHSKMR1", uint32 klen, uint32 flags, uint64 count, then count uint64 codes
 * in ascending order with no duplicates.
 */
class SortedKmerFile {
public:
	static constexpr std::array<char, 8> magic{'N', 'J', 'H', 'S', 'K', 'M', 'R', '1'};
	static constexpr uint32_t canonicalFlag = 1; /**< codes are canonical (the smaller of a k-mer and its reverse complement) */

	struct Header {
		uint32_t klen{0};
		uint32_t flags{0};
		uint64_t count{0};

		[[nodiscard]] bool canonical() const {
			return flags & canonicalFlag;
		}
	};

	static void write(const bfs::path & fnp, const Header & header, const uint64_t * codes, bool overWrite);

	static void write(const bfs::path & fnp, uint32_t klen, uint32_t flags, const std::vector<uint64_t> & codes, bool overWrite);

	[[nodiscard]] static Header readHeader(const bfs::path & fnp);

	[[nodiscard]] static std::vector<uint64_t> read(const bfs::path & fnp, Header & header);

	/**@brief reads the codes of a file in order, through a buffer */
	class Reader {
	public:
		explicit Reader(const bfs::path & fnp, size_t bufferCodes = 1U << 20U);

		[[nodiscard]] const Header & header() const {
			return header_;
		}

		/**@return false once every code has been read */
		bool next(uint64_t & code);

	private:
		bfs::path fnp_;
		std::ifstream in_;
		Header header_;
		std::vector<uint64_t> buffer_;
		size_t pos_{0};
		size_t filled_{0};
		uint64_t remaining_{0};

		bool fill();
	};
};

/**
 * @brief the sorted, unique canonical codes of every k-mer in a fasta
 *
 * Reads the fasta twice: once to count codes per bucket (their top bits), once to place them, then sorts the buckets
 * over numThreads. Peak memory is 8 bytes per k-mer position.
 * @param kmerPositions set to the number of encodable k-mer positions in the fasta
 */
[[nodiscard]] std::vector<uint64_t> sortedCanonicalKmersFromFasta(const bfs::path & fasta, uint32_t klen,
		uint32_t numThreads, uint64_t & kmerPositions);

/**
 * @brief finds codes in a sorted, unique code vector through an index on their top bits
 *
 * Keeps a reference to codes, which must outlive it and not change.
 */
class SortedKmerLookup {
public:
	static constexpr size_t npos = std::numeric_limits<size_t>::max();

	/**
	 * @param indexBits the number of top bits indexed (capped at 2 * klen), the index takes 8 * 2^indexBits bytes
	 */
	SortedKmerLookup(const std::vector<uint64_t> & codes, uint32_t klen, uint32_t indexBits = 26);

	/**@return the position of code in codes, or npos */
	[[nodiscard]] size_t find(uint64_t code) const {
		const uint64_t bucket = code >> shift_;
		const auto begin = codes_.begin() + static_cast<std::ptrdiff_t>(starts_[bucket]);
		const auto end = codes_.begin() + static_cast<std::ptrdiff_t>(starts_[bucket + 1]);
		const auto it = std::lower_bound(begin, end, code);
		if (it != end && *it == code) {
			return static_cast<size_t>(it - codes_.begin());
		}
		return npos;
	}

private:
	const std::vector<uint64_t> & codes_;
	uint32_t shift_;
	std::vector<uint64_t> starts_;
};

/**@brief how a read k-mer differs from the genome k-mer it may have come from */
enum class KmerEditType : uint8_t {
	substitution, /**< one base differs */
	readDeletion, /**< the read lacks one genome base */
	readInsertion /**< the read has one base the genome lacks */
};

/**
 * @brief call func(genomeCode, type) for every genome k-mer that a read k-mer could have come from with one edit
 *
 * Substitution: the 3k codes with one base changed. Read deletion: the genome has the (k+1)-mer with one base inserted,
 * so its first and last k bases are given. Read insertion: the genome has the (k-1)-mer with one base removed, so it
 * and one base on either side are given. A genome k-mer can be given more than once, and can equal code. Codes are
 * forward (not canonical).
 * @param klen 1 to 31, the (k+1)-mer of a read deletion must fit in 64 bits
 * @param func called as bool func(uint64_t genomeCode, KmerEditType type), return false to stop
 * @return false if func stopped it
 */
template<typename FUNC>
bool forEachOneEditSource(uint64_t code, uint32_t klen, FUNC && func) {
	const uint64_t kMask = (1ULL << (2 * klen)) - 1;
	for (uint32_t pos = 0; pos < klen; ++pos) {
		const uint32_t shift = 2 * (klen - 1 - pos);
		for (uint64_t change = 1; change < 4; ++change) {
			if (!func(code ^ (change << shift), KmerEditType::substitution)) {
				return false;
			}
		}
	}
	//insert a base before position pos (pos == klen appends), giving a (k+1)-mer
	for (uint32_t pos = 0; pos <= klen; ++pos) {
		const uint32_t lowBits = 2 * (klen - pos);
		//pos 0 has no high part, and shifting it by 2k + 2 = 64 bits would be undefined at k=31
		const uint64_t highPart = 0 == pos ? 0 : (code >> lowBits) << (lowBits + 2);
		const uint64_t low = code & ((1ULL << lowBits) - 1);
		for (uint64_t base = 0; base < 4; ++base) {
			const uint64_t longer = highPart | (base << lowBits) | low;
			if (!func(longer >> 2, KmerEditType::readDeletion) || !func(longer & kMask, KmerEditType::readDeletion)) {
				return false;
			}
		}
	}
	//remove the base at position pos, giving a (k-1)-mer, then add a base at either end
	for (uint32_t pos = 0; pos < klen; ++pos) {
		const uint32_t lowBits = 2 * (klen - 1 - pos);
		const uint64_t high = code >> (lowBits + 2);
		const uint64_t low = code & ((1ULL << lowBits) - 1);
		const uint64_t shorter = (high << lowBits) | low;
		for (uint64_t base = 0; base < 4; ++base) {
			if (!func(((shorter << 2) | base) & kMask, KmerEditType::readInsertion) ||
					!func((base << (2 * (klen - 1))) | shorter, KmerEditType::readInsertion)) {
				return false;
			}
		}
	}
	return true;
}

}  // namespace njhseq
