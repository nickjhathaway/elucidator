/*
 * kmerSetExp_bamSpeciesScreen.cpp
 *
 *  Created on: Dec 4, 2026
 *      Author: nick
 *
 *  Pulling the reads a species screen needs out of a BAM already mapped to one species' genome (e.g. Pf3D7).
 */

#include "kmerSetExp.hpp"

#include <regex>

#include <htslib/sam.h>
#include <htslib/khash.h>

#include <njhseq/IO/OutputStream.hpp>
#include <njhseq/programUtils/seqSetUp.hpp>

namespace njhseq {

namespace {

/**@brief primary records in the BAM's index (idxstats' total), or 0 without an index */
uint64_t indexedRecords(const bfs::path & bamFnp) {
	samFile * fp = sam_open(bamFnp.c_str(), "r");
	if (nullptr == fp) {
		return 0;
	}
	sam_hdr_t * hdr = sam_hdr_read(fp);
	hts_idx_t * idx = nullptr == hdr ? nullptr : sam_index_load(fp, bamFnp.c_str());
	uint64_t total = 0;
	if (nullptr != idx) {
		for (int32_t tid = 0; tid < sam_hdr_nref(hdr); ++tid) {
			uint64_t mapped = 0;
			uint64_t unmapped = 0;
			if (0 == hts_idx_get_stat(idx, tid, &mapped, &unmapped)) {
				total += mapped + unmapped;
			}
		}
		total += hts_idx_get_n_no_coor(idx);
		hts_idx_destroy(idx);
	}
	if (nullptr != hdr) {
		sam_hdr_destroy(hdr);
	}
	sam_close(fp);
	return total;
}

/**@brief the seed samtools view hashes with for --subsample-seed seed: it scrambles a nonzero seed with srand/rand, so a
 * subsample matches samtools' only on the same C library */
uint32_t samtoolsSubsampleSeed(uint32_t seed) {
	if (0 == seed) {
		return 0;
	}
	std::srand(seed);
	return static_cast<uint32_t>(std::rand());
}

/**@brief kept by samtools view --subsample frac (a hash of the read name, so mates go together); hashSeed from
 * samtoolsSubsampleSeed */
bool keptBySubsample(const char * name, double frac, uint32_t hashSeed) {
	const khint_t k = __ac_Wang_hash(__ac_X31_hash_string(name) ^ hashSeed);
	return static_cast<double>(k & 0xffffff) / 0x1000000 < frac;
}

char complementBase(char base) {
	switch (base) {
		case 'A': return 'T';
		case 'C': return 'G';
		case 'G': return 'C';
		case 'T': return 'A';
		case 'R': return 'Y';
		case 'Y': return 'R';
		case 'K': return 'M';
		case 'M': return 'K';
		case 'B': return 'V';
		case 'V': return 'B';
		case 'D': return 'H';
		case 'H': return 'D';
		default: return base; // N, S, W, =
	}
}

/**@brief a mate as sequenced: reverse strand records are stored reverse complemented */
struct MateRead {
	std::string seq;
	std::string qual;
};

MateRead asSequenced(const bam1_t * b) {
	const auto len = b->core.l_qseq;
	MateRead ret;
	ret.seq.resize(len);
	ret.qual.resize(len);
	const uint8_t * seq = bam_get_seq(b);
	const uint8_t * qual = bam_get_qual(b);
	for (int32_t i = 0; i < len; ++i) {
		ret.seq[i] = seq_nt16_str[bam_seqi(seq, i)];
		// 0xff: no qualities stored
		ret.qual[i] = 0xff == qual[0] ? 'I' : static_cast<char>(qual[i] + 33);
	}
	if (b->core.flag & BAM_FREVERSE) {
		std::reverse(ret.seq.begin(), ret.seq.end());
		std::transform(ret.seq.begin(), ret.seq.end(), ret.seq.begin(), complementBase);
		std::reverse(ret.qual.begin(), ret.qual.end());
	}
	return ret;
}

/**@brief an htslib reader that throws on a damaged file rather than stopping early */
class HtsBamIn {
public:
	HtsBamIn(const bfs::path & fnp, uint32_t numThreads) : fnp_(fnp) {
		fp_ = sam_open(fnp.c_str(), "r");
		if (nullptr == fp_ || nullptr == (hdr_ = sam_hdr_read(fp_))) {
			throw std::runtime_error{std::string(__PRETTY_FUNCTION__) + ", error, couldn't open " + fnp.string() + "\n"};
		}
		if (numThreads > 1) {
			hts_set_threads(fp_, static_cast<int>(numThreads));
		}
		b_ = bam_init1();
	}
	~HtsBamIn() {
		bam_destroy1(b_);
		if (nullptr != hdr_) {
			sam_hdr_destroy(hdr_);
		}
		if (nullptr != fp_) {
			sam_close(fp_);
		}
	}
	HtsBamIn(const HtsBamIn &) = delete;
	HtsBamIn & operator=(const HtsBamIn &) = delete;

	/**@brief false at the end of the file */
	bool next() {
		const int ret = sam_read1(fp_, hdr_, b_);
		if (ret < -1) {
			throw std::runtime_error{std::string(__PRETTY_FUNCTION__) + ", error reading " + fnp_.string() +
					" (htslib returned " + std::to_string(ret) + "), the file may be truncated or corrupt\n"};
		}
		return ret >= 0;
	}
	[[nodiscard]] const bam1_t * rec() const {
		return b_;
	}
	[[nodiscard]] VecStr refNames() const {
		VecStr ret;
		for (int32_t tid = 0; tid < sam_hdr_nref(hdr_); ++tid) {
			ret.emplace_back(sam_hdr_tid2name(hdr_, tid));
		}
		return ret;
	}

private:
	bfs::path fnp_;
	samFile * fp_{nullptr};
	sam_hdr_t * hdr_{nullptr};
	bam1_t * b_{nullptr};
};

}  // namespace

int kmerSetExpRunner::bamSpeciesScreenExtract(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path bamFnp;
	std::string sample;
	double maxDivergence = 0.05;
	uint64_t maxPairs = 2000000;
	uint32_t seed = 11;
	uint32_t numThreads = 1;
	std::string organelleContigs = "_(MIT|API)_|M76611|API_IRAB";
	bfs::path outPrefix;
	bool overWrite = false;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Split the read pairs of a BAM mapped to one species' genome (e.g. Pf3D7) into pairs like that "
			"species (counted only) and the rest (written as fastq for countingUniqKmersFromSetsBestSet). A mate is like the "
			"reference when it is aligned and (NM + soft/hard clipped bases) / read length <= --maxDivergence; a pair is when "
			"both mates are. Pairs with a mate on an --organelleContigs contig are only counted: the screen has no organelle "
			"k-mers and their copy number would inflate the reference species. Only primary records are read; unpaired reads "
			"and mates without their partner are counted, not written. Writes <prefix>_screen_R1.fastq.gz, "
			"<prefix>_screen_R2.fastq.gz and <prefix>.bam_screen_stats.tsv (speciesScreenCall --bamScreenStats)";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --bam s1.sorted.bam --sample s1 --outPrefix s1 --numThreads 4");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(bamFnp, "--bam", "Input BAM (indexed, to pick the subsample fraction)", true);
	setUp.setOption(sample, "--sample", "Sample name, defaults to the BAM's name minus .sorted.bam/.bam");
	setUp.setOption(maxDivergence, "--maxDivergence", "Largest (NM + clipped bases) / read length of a mate like the reference");
	setUp.setOption(maxPairs, "--maxPairs", "Subsample the BAM to about this many pairs, picking read names as samtools view --subsample does (same picks with the same C library); 0 reads all");
	setUp.setOption(seed, "--seed", "Subsample seed (samtools view --subsample-seed)");
	setUp.setOption(numThreads, "--numThreads", "BAM decompression threads");
	setUp.setOption(organelleContigs, "--organelleContigs", "Regex (ECMAScript) matching organelle contig names, empty for none");
	setUp.setOption(outPrefix, "--outPrefix", "Output prefix, defaults to the sample name");
	setUp.setOption(overWrite, "--overWrite", "Overwrite existing outputs");
	setUp.finishSetUp(std::cout);

	if (sample.empty()) {
		sample = std::regex_replace(bamFnp.filename().string(), std::regex{R"((\.sorted)?\.bam$)"}, "");
	}
	if (outPrefix.empty()) {
		outPrefix = sample;
	}

	// idxstats counts records, so secondary records make this an overestimate; only used to pick the fraction
	double frac = 1;
	if (maxPairs > 0) {
		const uint64_t estPairs = indexedRecords(bamFnp) / 2;
		if (0 == estPairs) {
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, no index records for " << bamFnp << ", index it or use --maxPairs 0" << "\n";
			throw std::runtime_error{ss.str()};
		}
		if (estPairs > maxPairs) {
			// 6 decimals, as the fraction was given to samtools view in the first (shell) version
			frac = roundDecPlaces(static_cast<double>(maxPairs) / static_cast<double>(estPairs), 6);
		}
	}
	const uint32_t hashSeed = samtoolsSubsampleSeed(seed);

	HtsBamIn bamIn(bamFnp, numThreads);
	std::vector<bool> isOrganelle;
	{
		const std::regex organellePat{organelleContigs};
		for (const auto & refName : bamIn.refNames()) {
			isOrganelle.emplace_back(!organelleContigs.empty() && std::regex_search(refName, organellePat));
		}
	}

	auto fastqOpts = [&](const std::string & mate) {
		OutOptions ret(bfs::path(outPrefix.string() + "_screen_" + mate + ".fastq.gz"));
		ret.overWriteFile_ = overWrite;
		ret.gzCompressionLevel_ = 1;
		return ret;
	};
	OutputStream r1Out(fastqOpts("R1"));
	OutputStream r2Out(fastqOpts("R2"));
	OutOptions statsOpts(bfs::path(outPrefix.string() + ".bam_screen_stats.tsv"));
	statsOpts.overWriteFile_ = overWrite;
	OutputStream statsOut(statsOpts);

	enum class MateClass { unmapped, refLike, divergent, organelle };
	auto classify = [&](const bam1_t * b) {
		const auto & core = b->core;
		if (core.flag & BAM_FUNMAP) {
			return MateClass::unmapped;
		}
		if (core.tid >= 0 && static_cast<size_t>(core.tid) < isOrganelle.size() && isOrganelle[core.tid]) {
			return MateClass::organelle;
		}
		const uint8_t * nmTag = bam_aux_get(b, "NM");
		const int64_t nm = nullptr == nmTag ? 0 : bam_aux2i(nmTag);
		uint64_t clipped = 0;
		const uint32_t * cigar = bam_get_cigar(b);
		for (uint32_t i = 0; i < core.n_cigar; ++i) {
			const int op = bam_cigar_op(cigar[i]);
			if (BAM_CSOFT_CLIP == op || BAM_CHARD_CLIP == op) {
				clipped += bam_cigar_oplen(cigar[i]);
			}
		}
		const auto len = core.l_qseq;
		return len > 0 && static_cast<double>(nm + clipped) / static_cast<double>(len) <= maxDivergence ?
				MateClass::refLike : MateClass::divergent;
	};

	struct HeldMate {
		MateClass cls;
		MateRead read;
	};
	std::unordered_map<std::string, HeldMate> held;
	uint64_t pairs = 0;
	uint64_t refLike = 0;
	uint64_t organellePairs = 0;
	uint64_t screened = 0;
	uint64_t bothUnmapped = 0;
	uint64_t oneUnmapped = 0;
	uint64_t divergent = 0;
	uint64_t singles = 0;
	uint64_t mates = 0;
	uint64_t bases = 0;

	auto writeMate = [&](OutputStream & out, const std::string & name, const MateRead & read) {
		out << '@' << name << '\n' << read.seq << "\n+\n" << read.qual << '\n';
	};

	while (bamIn.next()) {
		const bam1_t * b = bamIn.rec();
		const auto flag = b->core.flag;
		if (flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) {
			continue;
		}
		const char * name = bam_get_qname(b);
		if (frac < 1 && !keptBySubsample(name, frac, hashSeed)) {
			continue;
		}
		if (!(flag & BAM_FPAIRED)) {
			++singles;
			continue;
		}
		const auto cls = classify(b);
		bases += b->core.l_qseq;
		++mates;
		auto heldPos = held.find(name);
		if (held.end() == heldPos) {
			// the read is only needed if the pair could be screened
			held.emplace(name, HeldMate{cls, MateClass::organelle == cls ? MateRead{} : asSequenced(b)});
			continue;
		}
		++pairs;
		const auto & other = heldPos->second;
		if (MateClass::organelle == cls || MateClass::organelle == other.cls) {
			++organellePairs;
		} else if (MateClass::refLike == cls && MateClass::refLike == other.cls) {
			++refLike;
		} else {
			++screened;
			const bool thisFirst = flag & BAM_FREAD1;
			writeMate(thisFirst ? r1Out : r2Out, heldPos->first, asSequenced(b));
			writeMate(thisFirst ? r2Out : r1Out, heldPos->first, other.read);
			if (MateClass::unmapped == cls && MateClass::unmapped == other.cls) {
				++bothUnmapped;
			} else if (MateClass::unmapped == cls || MateClass::unmapped == other.cls) {
				++oneUnmapped;
			} else {
				++divergent;
			}
		}
		held.erase(heldPos);
	}
	const double meanLen = mates > 0 ? static_cast<double>(bases) / static_cast<double>(mates) : 0;
	statsOut << "sample\tbamPairs\tsubsampleFrac\trefLikePairs\torganellePairs\tscreenedPairs\tscreenedBothUnmapped"
			"\tscreenedOneUnmapped\tscreenedDivergent\tunpairedReads\torphanMates\tmeanReadLength\tmaxDivergence" << "\n";
	statsOut << sample
			<< "\t" << pairs
			<< "\t" << frac
			<< "\t" << refLike
			<< "\t" << organellePairs
			<< "\t" << screened
			<< "\t" << bothUnmapped
			<< "\t" << oneUnmapped
			<< "\t" << divergent
			<< "\t" << singles
			<< "\t" << held.size()
			<< "\t" << roundDecPlaces(meanLen, 1)
			<< "\t" << maxDivergence << "\n";
	return 0;
}

}  // namespace njhseq
