/*
 * kmerSetExp_speciesScreen.cpp
 *
 *  Created on: Dec 2, 2026
 *      Author: nick
 *
 *  Building and using a species k-mer screen database: keep regions from annotation, subset databases, the k-mer
 *  tables the screen reads, the species assignment matrix, and per-sample correction and calls.
 */

#include "kmerSetExp.hpp"

#include <regex>

#include <njhseq/objects/dataContainers/tables/TableReader.hpp>
#include <njhseq/objects/kmer/TwoBitKmerEncoder.hpp>
#include <njhseq/IO/OutputStream.hpp>
#include <njhseq/IO/SeqIO/SeqInput.hpp>
#include <njhseq/programUtils/seqSetUp.hpp>

#include "elucidator/objects/SortedKmers/SortedKmers.hpp"

namespace njhseq {

namespace {

[[noreturn]] void throwError(const std::string & funcName, const std::string & message) {
	std::stringstream ss;
	ss << funcName << ", error, " << message << "\n";
	throw std::runtime_error{ss.str()};
}

/**@brief decode GFF3 percent escapes (%2C etc.) */
std::string percentDecode(const std::string & str) {
	std::string ret;
	ret.reserve(str.size());
	for (size_t pos = 0; pos < str.size(); ++pos) {
		if ('%' == str[pos] && pos + 2 < str.size() && std::isxdigit(str[pos + 1]) && std::isxdigit(str[pos + 2])) {
			ret.push_back(static_cast<char>(std::stoi(str.substr(pos + 1, 2), nullptr, 16)));
			pos += 2;
		} else {
			ret.push_back(str[pos]);
		}
	}
	return ret;
}

std::unordered_map<std::string, std::string> gffAttributes(const std::string & col) {
	std::unordered_map<std::string, std::string> ret;
	for (const auto & kv : tokenizeString(col, ";")) {
		const auto eq = kv.find('=');
		if (std::string::npos != eq) {
			ret[kv.substr(0, eq)] = kv.substr(eq + 1);
		}
	}
	return ret;
}

/**@brief drop a trailing transcript/version suffix such as .1 */
std::string stripVersion(const std::string & id) {
	static const std::regex versionPat{R"(\.\d+$)"};
	return std::regex_replace(id, versionPat, "");
}

struct GffGene {
	std::string chrom;
	uint64_t start{0}; /**< 1-based, inclusive */
	uint64_t end{0};
	std::string description;
};

struct AssemblyGenes {
	std::unordered_map<std::string, GffGene> genes;
	std::vector<std::string> orthologOrder; /**< genes with polypeptide ortholog links, in file order */
	std::unordered_map<std::string, VecStr> orthologs;
};

/**@brief genes (gene, protein_coding_gene, pseudogene, ncRNA_gene) with their description plus the products of their
 * polypeptide lines, and each polypeptide's orthologous_to genes */
AssemblyGenes readGffGenes(const bfs::path & gff) {
	static const std::set<std::string> geneTypes{"gene", "protein_coding_gene", "pseudogene", "ncRNA_gene"};
	AssemblyGenes ret;
	std::ifstream in(gff.string());
	if (!in) {
		throwError(__PRETTY_FUNCTION__, "couldn't open " + gff.string());
	}
	std::string line;
	while (njh::files::crossPlatGetline(in, line)) {
		if (line.empty() || '#' == line.front()) {
			continue;
		}
		const auto cols = tokenizeString(line, "\t");
		if (cols.size() < 9) {
			continue;
		}
		const auto attrs = gffAttributes(cols[8]);
		if (njh::in(cols[2], geneTypes)) {
			const auto idPos = attrs.find("ID");
			const auto gid = attrs.end() == idPos ? std::string() : idPos->second.substr(0, idPos->second.find(':'));
			const auto descPos = attrs.find("description");
			ret.genes[gid] = GffGene{cols[0], njh::StrToNumConverter::stoToNum<uint64_t>(cols[3]),
					njh::StrToNumConverter::stoToNum<uint64_t>(cols[4]),
					attrs.end() == descPos ? std::string() : percentDecode(descPos->second)};
		} else if ("polypeptide" == cols[2] && njh::in(std::string("Derives_from"), attrs)) {
			const auto gid = stripVersion(attrs.at("Derives_from"));
			const auto prodPos = attrs.find("product");
			if (njh::in(gid, ret.genes)) {
				ret.genes[gid].description += " " + (attrs.end() == prodPos ? std::string() : percentDecode(prodPos->second));
			}
			if (!njh::in(gid, ret.orthologs)) {
				ret.orthologOrder.emplace_back(gid);
				ret.orthologs[gid] = VecStr{};
			}
			const auto orthPos = attrs.find("orthologous_to");
			if (attrs.end() != orthPos) {
				for (const auto & orth : tokenizeString(orthPos->second, ",")) {
					if (!orth.empty()) {
						ret.orthologs[gid].emplace_back(stripVersion(orth));
					}
				}
			}
		}
	}
	return ret;
}

std::vector<seqInfo> readFasta(const bfs::path & fasta) {
	auto opts = njh::endsWith(fasta.string(), ".gz") ? SeqIOOptions::genFastaInGz(fasta) : SeqIOOptions::genFastaIn(fasta);
	opts.includeWhiteSpaceInName_ = false;
	SeqInput reader(opts);
	return reader.readAllReads<seqInfo>();
}

/**@brief a species database's sets, from its manifest.json or, without one, its file names */
struct SpeciesDbSets {
	struct Set {
		std::string name;
		bfs::path kmers;
		bfs::path core; /**< empty if none */
		std::map<std::string, bfs::path> subsets;
	};
	std::vector<Set> sets;
	std::vector<bfs::path> allKmerFiles;
};

SpeciesDbSets readSpeciesDbSets(const bfs::path & db) {
	SpeciesDbSets ret;
	for (const auto & entry : bfs::directory_iterator(db)) {
		if (".kmers" == entry.path().extension().string()) {
			ret.allKmerFiles.emplace_back(entry.path());
		}
	}
	njh::sort(ret.allKmerFiles);
	const auto manifestFnp = njh::files::make_path(db, "manifest.json");
	if (bfs::exists(manifestFnp)) {
		const auto manifest = njh::json::parseFile(manifestFnp.string());
		for (const auto & set : manifest["sets"]) {
			SpeciesDbSets::Set dbSet;
			dbSet.name = set["set"].asString();
			dbSet.kmers = njh::files::make_path(db, set["kmers"].asString());
			if (set.isMember("core")) {
				dbSet.core = njh::files::make_path(db, set["core"].asString());
			}
			if (set.isMember("subsets")) {
				for (const auto & subsetName : set["subsets"].getMemberNames()) {
					dbSet.subsets[subsetName] = njh::files::make_path(db, set["subsets"][subsetName]["kmers"].asString());
				}
			}
			ret.sets.emplace_back(dbSet);
		}
		return ret;
	}
	//no manifest: a set is a file name without an underscore, <set>_core.kmers its core, <set>_<name>.kmers its subsets
	for (const auto & fnp : ret.allKmerFiles) {
		const auto name = fnp.stem().string();
		if (std::string::npos == name.find('_')) {
			SpeciesDbSets::Set dbSet;
			dbSet.name = name;
			dbSet.kmers = fnp;
			for (const auto & other : ret.allKmerFiles) {
				const auto otherName = other.stem().string();
				if (njh::beginsWith(otherName, name + "_")) {
					const auto suffix = otherName.substr(name.size() + 1);
					if ("core" == suffix) {
						dbSet.core = other;
					} else {
						dbSet.subsets[suffix] = other;
					}
				}
			}
			ret.sets.emplace_back(dbSet);
		}
	}
	return ret;
}

/**@brief uniqueKmers.tsv.gz (set, k-mer; both orientations, for the screen's --kmerTable) and
 * breadthKmers_core.tsv.gz (set, k-mer; each set's core k-mers in one orientation, for --breadthKmerTable) */
void writeSpeciesTables(const SpeciesDbSets & dbSets, const bfs::path & dout, bool textTable, bool breadthTable,
		Json::Value & manifest) {
	if (textTable) {
		OutputStream tableOut(njh::files::make_path(dout, "uniqueKmers.tsv.gz"));
		for (const auto & set : dbSets.sets) {
			SortedKmerFile::Header header;
			const auto codes = SortedKmerFile::read(set.kmers, header);
			const TwoBitKmerEncoder encoder(header.klen);
			for (const auto code : codes) {
				tableOut << set.name << "\t" << encoder.decode(code) << "\n";
				const auto rc = encoder.revComp(code);
				if (rc != code) {
					tableOut << set.name << "\t" << encoder.decode(rc) << "\n";
				}
			}
		}
		manifest["textTable"] = "uniqueKmers.tsv.gz";
	}
	if (breadthTable) {
		OutputStream breadthOut(njh::files::make_path(dout, "breadthKmers_core.tsv.gz"));
		for (const auto & set : dbSets.sets) {
			if (set.core.empty()) {
				continue;
			}
			SortedKmerFile::Header header;
			const auto codes = SortedKmerFile::read(set.core, header);
			const TwoBitKmerEncoder encoder(header.klen);
			for (const auto code : codes) {
				breadthOut << set.name << "\t" << encoder.decode(code) << "\n";
			}
		}
		manifest["breadthTable"] = "breadthKmers_core.tsv.gz";
	}
}

/**
 * @brief non-negative least squares, min ||A x - b|| subject to x >= 0 (Lawson and Hanson)
 * @param A m rows of n columns
 */
std::vector<double> nnls(const std::vector<std::vector<double>> & A, const std::vector<double> & b) {
	const size_t m = A.size();
	const size_t n = m > 0 ? A.front().size() : 0;
	std::vector<double> x(n, 0);
	std::vector<bool> passive(n, false);
	auto gradient = [&]() {
		std::vector<double> resid(b);
		for (size_t row = 0; row < m; ++row) {
			for (size_t col = 0; col < n; ++col) {
				resid[row] -= A[row][col] * x[col];
			}
		}
		std::vector<double> w(n, 0);
		for (size_t col = 0; col < n; ++col) {
			for (size_t row = 0; row < m; ++row) {
				w[col] += A[row][col] * resid[row];
			}
		}
		return w;
	};
	//least squares on the passive columns by the normal equations, the other columns 0
	auto solvePassive = [&]() {
		std::vector<size_t> cols;
		for (size_t col = 0; col < n; ++col) {
			if (passive[col]) {
				cols.emplace_back(col);
			}
		}
		const size_t p = cols.size();
		std::vector<std::vector<double>> aug(p, std::vector<double>(p + 1, 0));
		for (size_t i = 0; i < p; ++i) {
			for (size_t j = 0; j < p; ++j) {
				for (size_t row = 0; row < m; ++row) {
					aug[i][j] += A[row][cols[i]] * A[row][cols[j]];
				}
			}
			for (size_t row = 0; row < m; ++row) {
				aug[i][p] += A[row][cols[i]] * b[row];
			}
		}
		for (size_t i = 0; i < p; ++i) {
			size_t pivot = i;
			for (size_t r = i + 1; r < p; ++r) {
				if (std::abs(aug[r][i]) > std::abs(aug[pivot][i])) {
					pivot = r;
				}
			}
			std::swap(aug[i], aug[pivot]);
			if (0 == aug[i][i]) {
				continue;
			}
			for (size_t r = 0; r < p; ++r) {
				if (r != i) {
					const double factor = aug[r][i] / aug[i][i];
					for (size_t c = i; c <= p; ++c) {
						aug[r][c] -= factor * aug[i][c];
					}
				}
			}
		}
		std::vector<double> z(n, 0);
		for (size_t i = 0; i < p; ++i) {
			z[cols[i]] = 0 == aug[i][i] ? 0 : aug[i][p] / aug[i][i];
		}
		return z;
	};
	double scale = 0;
	for (const auto & row : A) {
		for (const auto val : row) {
			scale = std::max(scale, std::abs(val));
		}
	}
	const double tol = 10 * std::numeric_limits<double>::epsilon() * scale * static_cast<double>(std::max(m, n)) *
			std::max(1.0, *std::max_element(b.begin(), b.end()));
	for (size_t iter = 0; iter < 3 * n + 10; ++iter) {
		const auto w = gradient();
		size_t best = n;
		for (size_t col = 0; col < n; ++col) {
			if (!passive[col] && w[col] > tol && (n == best || w[col] > w[best])) {
				best = col;
			}
		}
		if (n == best) {
			break;
		}
		passive[best] = true;
		auto z = solvePassive();
		while (true) {
			bool allPositive = true;
			double alpha = std::numeric_limits<double>::max();
			for (size_t col = 0; col < n; ++col) {
				if (passive[col] && z[col] <= 0) {
					allPositive = false;
					alpha = std::min(alpha, x[col] / (x[col] - z[col]));
				}
			}
			if (allPositive) {
				break;
			}
			for (size_t col = 0; col < n; ++col) {
				x[col] += alpha * (z[col] - x[col]);
				if (passive[col] && x[col] <= tol) {
					passive[col] = false;
					x[col] = 0;
				}
			}
			z = solvePassive();
		}
		x = z;
	}
	return x;
}

/**@brief a species assignment matrix: read length -> source species -> fraction of its pairs assigned to each set */
struct AssignmentMatrix {
	VecStr sets;
	std::map<uint32_t, std::unordered_map<std::string, std::vector<double>>> rates;

	[[nodiscard]] uint32_t nearestLength(double readLength) const {
		uint32_t best = rates.begin()->first;
		for (const auto & rate : rates) {
			if (std::abs(rate.first - readLength) < std::abs(best - readLength)) {
				best = rate.first;
			}
		}
		return best;
	}
};

AssignmentMatrix readAssignmentMatrix(const bfs::path & fnp) {
	AssignmentMatrix ret;
	TableReader reader(TableIOOpts::genTabFileIn(fnp, true));
	reader.header_.checkForColumnsThrow(VecStr{"len", "source", "pairs"}, __PRETTY_FUNCTION__);
	for (const auto & col : reader.header_.columnNames_) {
		if ("len" != col && "source" != col && "pairs" != col && "unassigned" != col) {
			ret.sets.emplace_back(col);
		}
	}
	VecStr row;
	while (reader.getNextRow(row)) {
		std::vector<double> rates;
		for (const auto & set : ret.sets) {
			rates.emplace_back(njh::StrToNumConverter::stoToNum<double>(row[reader.header_.getColPos(set)]));
		}
		ret.rates[njh::StrToNumConverter::stoToNum<uint32_t>(row[reader.header_.getColPos("len")])][row[reader.header_.getColPos("source")]] = rates;
	}
	if (ret.rates.empty()) {
		throwError(__PRETTY_FUNCTION__, "no rows in " + fnp.string());
	}
	return ret;
}

/**@brief one countingUniqKmersFromSetsBestSet output */
struct ScreenTab {
	std::string sample;
	uint64_t totalPairs{0};
	struct SetRow {
		uint64_t reads{0};
		bool hasBreadth{false};
		std::string breadthKmers{"NA"};
		std::string breadthHits{"NA"};
		std::string breadthDistinct{"NA"};
		std::string breadthExpected{"NA"};
		double breadth{std::numeric_limits<double>::quiet_NaN()};
	};
	std::unordered_map<std::string, SetRow> sets;
};

/**@brief the samples in a countingUniqKmersFromSetsBestSet output, or several concatenated under one header, in file order */
std::vector<ScreenTab> readScreenTabs(const bfs::path & fnp) {
	std::vector<ScreenTab> ret;
	std::unordered_map<std::string, size_t> sampleIdx;
	TableReader reader(TableIOOpts::genTabFileIn(fnp, true));
	reader.header_.checkForColumnsThrow(VecStr{"sample", "totalInputReads", "set", "reads"}, __PRETTY_FUNCTION__);
	const bool breadth = reader.header_.containsColumn("breadth");
	VecStr row;
	while (reader.getNextRow(row)) {
		const auto & sample = row[reader.header_.getColPos("sample")];
		if (!njh::in(sample, sampleIdx)) {
			sampleIdx[sample] = ret.size();
			ret.emplace_back();
			ret.back().sample = sample;
		}
		auto & tab = ret[sampleIdx[sample]];
		tab.totalPairs = njh::StrToNumConverter::stoToNum<uint64_t>(row[reader.header_.getColPos("totalInputReads")]);
		ScreenTab::SetRow setRow;
		setRow.reads = njh::StrToNumConverter::stoToNum<uint64_t>(row[reader.header_.getColPos("reads")]);
		if (breadth) {
			setRow.breadthKmers = row[reader.header_.getColPos("breadthKmers")];
			setRow.breadthHits = row[reader.header_.getColPos("breadthHits")];
			setRow.breadthDistinct = row[reader.header_.getColPos("breadthDistinct")];
			setRow.breadthExpected = row[reader.header_.getColPos("breadthExpected")];
			const auto & val = row[reader.header_.getColPos("breadth")];
			setRow.hasBreadth = "NA" != val;
			if (setRow.hasBreadth) {
				setRow.breadth = njh::StrToNumConverter::stoToNum<double>(val);
			}
		}
		tab.sets[row[reader.header_.getColPos("set")]] = setRow;
	}
	return ret;
}

ScreenTab readScreenTab(const bfs::path & fnp) {
	const auto tabs = readScreenTabs(fnp);
	if (1 != tabs.size()) {
		throwError(__PRETTY_FUNCTION__, fnp.string() + " should hold one sample, not " + estd::to_string(tabs.size()));
	}
	return tabs.front();
}

}  // namespace

int kmerSetExpRunner::speciesKeepRegions(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path assembliesFnp;
	uint64_t pad = 1000;
	uint32_t minLength = 31;
	std::string placedPattern = R"(^[A-Za-z0-9]+_(0[1-9]|1[0-4])(_v[0-9]+)?$)";
	std::string familyPattern = R"(PIR protein|\bvir\b|Vir protein|Cir/Yir/Bir|STP1|PfEMP1|erythrocyte membrane protein 1|\brifin|\bstevor|Pfmc-2TM|SURFIN|SICAvar|\bKIR\b|fam-l|fam-m|tryptophan-rich|PHIST)";
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Regions of each assembly to take species k-mers from: its placed chromosomes, minus "
			"multigene-family genes (padded) and minus each chromosome end up to its first non-family gene. A gene is in a "
			"family if its description or polypeptide product matches --familyPattern, or if one of its polypeptides is "
			"orthologous_to a family gene of any listed assembly. Writes <assembly>_keep.regions (chrom:start-end, 1-based), "
			"<species>_keep.fasta (all of a species' kept regions, for writeSortedKmers) and keepStats.tsv";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --assemblies assemblies.tsv --dout placed");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(assembliesFnp, "--assemblies", "Table with header, columns: species, assembly, gff, fasta", true);
	setUp.setOption(pad, "--pad", "Bases masked on either side of a family gene");
	setUp.setOption(minLength, "--minLength", "Smallest kept region written");
	setUp.setOption(placedPattern, "--placedPattern", "Regex for placed chromosome names");
	setUp.setOption(familyPattern, "--familyPattern", "Regex (case-insensitive) for multigene-family descriptions/products");
	setUp.processDirectoryOutputName(true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	struct AssemblyRow {
		std::string species;
		std::string assembly;
		bfs::path gff;
		bfs::path fasta;
	};
	std::vector<AssemblyRow> assemblies;
	{
		TableReader reader(TableIOOpts::genTabFileIn(assembliesFnp, true));
		reader.header_.checkForColumnsThrow(VecStr{"species", "assembly", "gff", "fasta"}, __PRETTY_FUNCTION__);
		VecStr row;
		while (reader.getNextRow(row)) {
			assemblies.emplace_back(AssemblyRow{row[reader.header_.getColPos("species")],
					row[reader.header_.getColPos("assembly")], row[reader.header_.getColPos("gff")],
					row[reader.header_.getColPos("fasta")]});
		}
	}
	const std::regex placedPat{placedPattern};
	const std::regex familyPat{familyPattern, std::regex::ECMAScript | std::regex::icase};

	std::vector<AssemblyGenes> genes;
	std::unordered_set<std::string> familyIds;
	for (const auto & asmRow : assemblies) {
		genes.emplace_back(readGffGenes(asmRow.gff));
		for (const auto & gene : genes.back().genes) {
			if (std::regex_search(gene.second.description, familyPat)) {
				familyIds.emplace(gene.first);
			}
		}
	}
	//label unannotated genes through ortholog links to family genes
	for (const auto & asmGenes : genes) {
		for (const auto & gid : asmGenes.orthologOrder) {
			for (const auto & orth : asmGenes.orthologs.at(gid)) {
				if (njh::in(orth, familyIds)) {
					familyIds.emplace(gid);
					break;
				}
			}
		}
	}

	const auto & dout = setUp.pars_.directoryName_;
	OutputStream statsOut(njh::files::make_path(dout, "keepStats.tsv"));
	statsOut << "species\tassembly\tgenomeBp\tplacedBp\tfamilyGenes\tendsMaskedBp\tkeptBp\tkeptFracOfPlaced" << "\n";
	std::map<std::string, std::unique_ptr<OutputStream>> speciesFastas;
	for (const auto & asmEnum : iter::enumerate(assemblies)) {
		const auto & asmRow = asmEnum.element;
		const auto & asmGenes = genes[asmEnum.index];
		const auto seqs = readFasta(asmRow.fasta);
		std::map<std::string, const seqInfo *> placed;
		uint64_t genomeBp = 0;
		for (const auto & seq : seqs) {
			genomeBp += seq.seq_.size();
			if (std::regex_match(seq.name_, placedPat)) {
				placed[seq.name_] = &seq;
			}
		}
		struct GeneSpan {
			uint64_t start;
			uint64_t end;
			bool family;
			bool operator<(const GeneSpan & other) const {
				return std::tie(start, end, family) < std::tie(other.start, other.end, other.family);
			}
		};
		std::unordered_map<std::string, std::vector<GeneSpan>> byChrom;
		for (const auto & gene : asmGenes.genes) {
			if (njh::in(gene.second.chrom, placed)) {
				byChrom[gene.second.chrom].emplace_back(GeneSpan{gene.second.start, gene.second.end, njh::in(gene.first, familyIds)});
			}
		}
		if (!njh::in(asmRow.species, speciesFastas)) {
			speciesFastas[asmRow.species] = std::make_unique<OutputStream>(
					njh::files::make_path(dout, asmRow.species + "_keep.fasta"));
		}
		auto & fastaOut = *speciesFastas[asmRow.species];
		OutputStream regionsOut(njh::files::make_path(dout, asmRow.assembly + "_keep.regions"));
		uint64_t placedBp = 0;
		uint64_t familyGenes = 0;
		uint64_t endsMasked = 0;
		uint64_t keptBp = 0;
		for (const auto & chrom : placed) {
			const uint64_t len = chrom.second->seq_.size();
			placedBp += len;
			auto & spans = byChrom[chrom.first];
			std::sort(spans.begin(), spans.end());
			//0-based half-open masks: the ends up to the first and after the last non-family gene, and padded family genes
			std::vector<std::pair<uint64_t, uint64_t>> masks;
			uint64_t left = len;
			uint64_t right = len;
			bool sawNonFamily = false;
			for (const auto & span : spans) {
				if (!span.family) {
					if (!sawNonFamily) {
						left = span.start - 1;
						sawNonFamily = true;
					}
					right = span.end;
				}
			}
			masks.emplace_back(0, left);
			masks.emplace_back(right, len);
			endsMasked += left + (len - right);
			for (const auto & span : spans) {
				if (span.family) {
					++familyGenes;
					masks.emplace_back(span.start - 1 > pad ? span.start - 1 - pad : 0, std::min(len, span.end + pad));
				}
			}
			std::sort(masks.begin(), masks.end());
			std::vector<std::pair<uint64_t, uint64_t>> merged;
			for (const auto & mask : masks) {
				if (!merged.empty() && mask.first <= merged.back().second) {
					merged.back().second = std::max(merged.back().second, mask.second);
				} else {
					merged.emplace_back(mask);
				}
			}
			uint64_t pos = 0;
			auto keep = [&](uint64_t start, uint64_t end) {
				keptBp += end - start;
				if (end - start >= minLength) {
					const auto region = chrom.first + ":" + estd::to_string(start + 1) + "-" + estd::to_string(end);
					regionsOut << region << "\n";
					fastaOut << ">" << region << "\n" << chrom.second->seq_.substr(start, end - start) << "\n";
				}
			};
			for (const auto & mask : merged) {
				if (mask.first > pos) {
					keep(pos, mask.first);
				}
				pos = std::max(pos, mask.second);
			}
			if (pos < len) {
				keep(pos, len);
			}
		}
		statsOut << asmRow.species
				<< "\t" << asmRow.assembly
				<< "\t" << genomeBp
				<< "\t" << placedBp
				<< "\t" << familyGenes
				<< "\t" << endsMasked
				<< "\t" << keptBp
				<< "\t" << (placedBp > 0 ? keptBp / static_cast<double>(placedBp) : 0) << "\n";
	}
	return 0;
}

int kmerSetExpRunner::subsetSpeciesKmerDb(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path db;
	bfs::path subsetDir;
	std::string suffix = "_keep";
	bool noTextTable = false;
	bool noBreadthTable = false;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Restrict a species k-mer database (buildSpeciesKmerDb) to k-mers from chosen sequence: each set "
			"with a <subsetDir>/<set><suffix>.kmers file (writeSortedKmers) has its k-mers and core k-mers intersected with "
			"it; every other file is copied. Writes the new .kmers files, uniqueKmers.tsv.gz and breadthKmers_core.tsv.gz "
			"(see writeSpeciesKmerTables), stats.tsv and manifest.json";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --db db_v2_s10 --subsetDir placed --suffix _keep --dout db_v4_placed");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(db, "--db", "Species k-mer database directory", true);
	setUp.setOption(subsetDir, "--subsetDir", "Directory of <set><suffix>.kmers files", true);
	setUp.setOption(suffix, "--suffix", "Suffix of the subset k-mer files");
	setUp.setOption(noTextTable, "--noTextTable", "Don't write uniqueKmers.tsv.gz");
	setUp.setOption(noBreadthTable, "--noBreadthTable", "Don't write breadthKmers_core.tsv.gz");
	setUp.processDirectoryOutputName(true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	const auto & dout = setUp.pars_.directoryName_;
	const auto dbSets = readSpeciesDbSets(db);
	std::unordered_map<std::string, bfs::path> toIntersect;
	for (const auto & set : dbSets.sets) {
		const auto subsetFnp = njh::files::make_path(subsetDir, set.name + suffix + ".kmers");
		if (bfs::exists(subsetFnp)) {
			toIntersect[set.kmers.filename().string()] = subsetFnp;
			if (!set.core.empty()) {
				toIntersect[set.core.filename().string()] = subsetFnp;
			}
		}
	}
	OutputStream statsOut(njh::files::make_path(dout, "stats.tsv"));
	statsOut << "set\tsource\tsubset\tkept\tkeptFrac" << "\n";
	uint32_t klen = 0;
	for (const auto & fnp : dbSets.allKmerFiles) {
		const auto name = fnp.stem().string();
		const auto outFnp = njh::files::make_path(dout, fnp.filename());
		SortedKmerFile::Header header;
		const auto codes = SortedKmerFile::read(fnp, header);
		klen = header.klen;
		const auto subsetPos = toIntersect.find(fnp.filename().string());
		if (toIntersect.end() == subsetPos) {
			bfs::copy_file(fnp, outFnp, bfs::copy_options::overwrite_existing);
			statsOut << name << "\t" << codes.size() << "\tNA\t" << codes.size() << "\tcopied" << "\n";
			continue;
		}
		SortedKmerFile::Header subsetHeader;
		const auto subset = SortedKmerFile::read(subsetPos->second, subsetHeader);
		if (subsetHeader.klen != header.klen || subsetHeader.canonical() != header.canonical()) {
			throwError(__PRETTY_FUNCTION__, subsetPos->second.string() + " doesn't match the k-mer length or encoding of " + fnp.string());
		}
		std::vector<uint64_t> kept;
		std::set_intersection(codes.begin(), codes.end(), subset.begin(), subset.end(), std::back_inserter(kept));
		SortedKmerFile::write(outFnp, header.klen, header.flags, kept, true);
		statsOut << name << "\t" << codes.size() << "\t" << subset.size() << "\t" << kept.size() << "\t"
				<< (codes.empty() ? 0 : kept.size() / static_cast<double>(codes.size())) << "\n";
	}
	SpeciesDbSets outSets;
	Json::Value manifest;
	manifest["kmerLength"] = klen;
	manifest["canonical"] = true;
	manifest["derivedFrom"] = bfs::absolute(db).string();
	manifest["subsetDir"] = bfs::absolute(subsetDir).string();
	manifest["subsetSuffix"] = suffix;
	auto & setsJson = manifest["sets"];
	setsJson = Json::arrayValue;
	for (const auto & set : dbSets.sets) {
		SpeciesDbSets::Set outSet;
		outSet.name = set.name;
		outSet.kmers = njh::files::make_path(dout, set.kmers.filename());
		Json::Value setInfo;
		setInfo["set"] = set.name;
		setInfo["kmers"] = set.kmers.filename().string();
		setInfo["count"] = njh::json::toJson(SortedKmerFile::readHeader(outSet.kmers).count);
		setInfo["subsetApplied"] = njh::in(set.kmers.filename().string(), toIntersect);
		if (!set.core.empty()) {
			outSet.core = njh::files::make_path(dout, set.core.filename());
			setInfo["core"] = set.core.filename().string();
			setInfo["coreCount"] = njh::json::toJson(SortedKmerFile::readHeader(outSet.core).count);
		}
		for (const auto & subset : set.subsets) {
			outSet.subsets[subset.first] = njh::files::make_path(dout, subset.second.filename());
			setInfo["subsets"][subset.first]["kmers"] = subset.second.filename().string();
			setInfo["subsets"][subset.first]["count"] = njh::json::toJson(
					SortedKmerFile::readHeader(outSet.subsets[subset.first]).count);
		}
		outSets.sets.emplace_back(outSet);
		setsJson.append(setInfo);
	}
	writeSpeciesTables(outSets, dout, !noTextTable, !noBreadthTable, manifest);
	OutputStream manifestOut(njh::files::make_path(dout, "manifest.json"));
	manifestOut << manifest << std::endl;
	return 0;
}

int kmerSetExpRunner::writeSpeciesKmerTables(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path db;
	bool noTextTable = false;
	bool noBreadthTable = false;
	bool overWrite = false;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Write a species k-mer database's tables for countingUniqKmersFromSetsBestSet into the database "
			"directory: uniqueKmers.tsv.gz (set, k-mer, both orientations; --kmerTable) and breadthKmers_core.tsv.gz (set, "
			"k-mer, each set's core k-mers in one orientation; --breadthKmerTable)";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --db db_v4_placed --noTextTable --overWrite");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(db, "--db", "Species k-mer database directory", true);
	setUp.setOption(noTextTable, "--noTextTable", "Don't write uniqueKmers.tsv.gz");
	setUp.setOption(noBreadthTable, "--noBreadthTable", "Don't write breadthKmers_core.tsv.gz");
	setUp.setOption(overWrite, "--overWrite", "Overwrite existing tables");
	setUp.finishSetUp(std::cout);

	for (const auto & table : {std::make_pair(!noTextTable, "uniqueKmers.tsv.gz"), std::make_pair(!noBreadthTable, "breadthKmers_core.tsv.gz")}) {
		if (table.first && !overWrite && bfs::exists(njh::files::make_path(db, table.second))) {
			throwError(__PRETTY_FUNCTION__, njh::files::make_path(db, table.second).string() + " already exists, use --overWrite");
		}
	}
	Json::Value tables;
	writeSpeciesTables(readSpeciesDbSets(db), db, !noTextTable, !noBreadthTable, tables);
	const auto manifestFnp = njh::files::make_path(db, "manifest.json");
	if (bfs::exists(manifestFnp)) {
		auto manifest = njh::json::parseFile(manifestFnp.string());
		for (const auto & key : tables.getMemberNames()) {
			manifest[key] = tables[key];
		}
		OutOptions manifestOpts(manifestFnp);
		manifestOpts.overWriteFile_ = true;
		OutputStream manifestOut(manifestOpts);
		manifestOut << manifest << std::endl;
	}
	return 0;
}

int kmerSetExpRunner::speciesAssignmentMatrix(const njh::progutils::CmdArgs & inputCommands) {
	std::string screens;
	std::string species = "pf,pv,pm,poc,pow,pk";
	OutOptions outOpts(bfs::path(""), ".tsv");
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Build the species assignment matrix from screens of simulated reads: for each read length and "
			"source species, the fraction of its pairs countingUniqKmersFromSetsBestSet assigned to each set. Each screen "
			"directory holds <source>.tab.txt for every species";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --screens 100=sim/100,150=sim/150,250=sim/250 --out matrix.tsv");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(screens, "--screens", "Comma separated <read length>=<screen directory>", true);
	setUp.setOption(species, "--species", "Comma separated species, the sources and the matrix columns");
	setUp.processWritingOptions(outOpts);
	setUp.finishSetUp(std::cout);

	const auto speciesList = tokenizeString(species, ",");
	OutputStream out(outOpts);
	out << "len\tsource\tpairs\t" << njh::conToStr(speciesList, "\t") << "\tunassigned" << "\n";
	for (const auto & screen : tokenizeString(screens, ",")) {
		const auto eq = screen.find('=');
		if (std::string::npos == eq) {
			throwError(__PRETTY_FUNCTION__, "--screens entries are <read length>=<directory>, not " + screen);
		}
		const auto len = screen.substr(0, eq);
		const bfs::path dir = screen.substr(eq + 1);
		for (const auto & source : speciesList) {
			const auto tab = readScreenTab(njh::files::make_path(dir, source + ".tab.txt"));
			out << len << "\t" << source << "\t" << tab.totalPairs;
			double assigned = 0;
			for (const auto & set : speciesList) {
				const auto setPos = tab.sets.find(set);
				const double rate = tab.sets.end() == setPos || 0 == tab.totalPairs ? 0 : setPos->second.reads / static_cast<double>(tab.totalPairs);
				assigned += rate;
				out << "\t" << rate;
			}
			out << "\t" << 1 - assigned << "\n";
		}
	}
	return 0;
}

int kmerSetExpRunner::speciesScreenCall(const njh::progutils::CmdArgs & inputCommands) {
	std::string tabs;
	bfs::path matrixFnp;
	bfs::path genomeSizesFnp;
	double readLength = 150;
	bfs::path readLengthsFnp;
	std::string species = "pf,pv,pm,poc,pow,pk";
	uint64_t minReads = 20;
	double minBreadth = 0.6;
	double minFrac = 0.005;
	uint64_t confidentReads = 100;
	bfs::path outPrefix;
	bool overWrite = false;
	seqSetUp setUp(inputCommands);
	setUp.description_ = "Correct species screen counts (countingUniqKmersFromSetsBestSet with --breadthKmerTable) for "
			"each species' assignment rate and call minor species. Corrected pairs n solve counts = M^T n, n >= 0 (NNLS), "
			"with M the assignment matrix at the nearest read length; genome copies = n / genome size. "
			"genomeWideFrac = dnaFrac x min(1, breadth). The primary species has the largest dnaFrac; every other species is "
			"absent (reads < --minReads), present (genomeWideFrac >= --minFrac; flags piled when breadth < --minBreadth, "
			"low_reads when reads < --confidentReads), localized (breadth < --minBreadth) or trace. Writes "
			"<prefix>_species.tsv (per sample and species) and <prefix>_calls.tsv (per sample)";
	setUp.examples_.emplace_back("MASTERPROGRAM SUBPROGRAM --tabs s1.tab.txt,s2.tab.txt --matrix db/matrix.tsv "
			"--genomeSizes db/genomeSizes.tsv --readLength 150 --outPrefix species_screen");
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(tabs, "--tabs", "Comma separated countingUniqKmersFromSetsBestSet outputs (one or more samples each, e.g. several concatenated under one header)", true);
	setUp.setOption(matrixFnp, "--matrix", "Species assignment matrix (speciesAssignmentMatrix)", true);
	setUp.setOption(genomeSizesFnp, "--genomeSizes", "Table with header, columns: species, size (nuclear bp); adds genome copies");
	setUp.setOption(readLength, "--readLength", "Read length of every sample, picks the matrix");
	setUp.setOption(readLengthsFnp, "--readLengths", "Table with header, columns: sample, readLength; overrides --readLength");
	setUp.setOption(species, "--species", "Comma separated species");
	setUp.setOption(minReads, "--minReads", "Fewer reads than this is absent");
	setUp.setOption(minBreadth, "--minBreadth", "Below this breadth reads are piled on a few loci");
	setUp.setOption(minFrac, "--minFrac", "Smallest genome-wide DNA share called present");
	setUp.setOption(confidentReads, "--confidentReads", "Present with fewer reads than this is flagged low_reads");
	setUp.setOption(outPrefix, "--outPrefix", "Output prefix", true);
	setUp.setOption(overWrite, "--overWrite", "Overwrite existing outputs");
	setUp.finishSetUp(std::cout);

	const auto speciesList = tokenizeString(species, ",");
	const auto matrix = readAssignmentMatrix(matrixFnp);
	std::vector<double> sizes;
	if (!genomeSizesFnp.empty()) {
		std::unordered_map<std::string, double> sizeBySpecies;
		TableReader reader(TableIOOpts::genTabFileIn(genomeSizesFnp, true));
		reader.header_.checkForColumnsThrow(VecStr{"species", "size"}, __PRETTY_FUNCTION__);
		VecStr row;
		while (reader.getNextRow(row)) {
			sizeBySpecies[row[reader.header_.getColPos("species")]] = njh::StrToNumConverter::stoToNum<double>(row[reader.header_.getColPos("size")]);
		}
		for (const auto & sp : speciesList) {
			if (!njh::in(sp, sizeBySpecies)) {
				throwError(__PRETTY_FUNCTION__, "no genome size for " + sp + " in " + genomeSizesFnp.string());
			}
			sizes.emplace_back(sizeBySpecies[sp]);
		}
	}
	std::unordered_map<std::string, double> readLengths;
	if (!readLengthsFnp.empty()) {
		TableReader reader(TableIOOpts::genTabFileIn(readLengthsFnp, true));
		reader.header_.checkForColumnsThrow(VecStr{"sample", "readLength"}, __PRETTY_FUNCTION__);
		VecStr row;
		while (reader.getNextRow(row)) {
			readLengths[row[reader.header_.getColPos("sample")]] = njh::StrToNumConverter::stoToNum<double>(row[reader.header_.getColPos("readLength")]);
		}
	}
	//matrix rows for these species, as M[source][set]
	auto matrixFor = [&](uint32_t len) {
		std::vector<std::vector<double>> M;
		for (const auto & source : speciesList) {
			const auto & rates = matrix.rates.at(len);
			if (!njh::in(source, rates)) {
				throwError(__PRETTY_FUNCTION__, "no matrix row for " + source + " at read length " + estd::to_string(len));
			}
			std::vector<double> row;
			for (const auto & set : speciesList) {
				const auto col = std::find(matrix.sets.begin(), matrix.sets.end(), set);
				if (matrix.sets.end() == col) {
					throwError(__PRETTY_FUNCTION__, "no matrix column for " + set);
				}
				row.emplace_back(rates.at(source)[col - matrix.sets.begin()]);
			}
			M.emplace_back(row);
		}
		return M;
	};

	OutOptions speciesOpts(bfs::path(outPrefix.string() + "_species.tsv"));
	speciesOpts.overWriteFile_ = overWrite;
	OutputStream speciesOut(speciesOpts);
	OutOptions callsOpts(bfs::path(outPrefix.string() + "_calls.tsv"));
	callsOpts.overWriteFile_ = overWrite;
	OutputStream callsOut(callsOpts);
	speciesOut << "sample\ttotalPairs\treadLength\tmatrixLength\tspecies\treads\trawFrac\tdnaFrac\tcopiesFrac"
			"\tbreadthKmers\tbreadthHits\tbreadthDistinct\tbreadthExpected\tbreadth\tgenomeWideFrac\tprimary\tstatus\tflags" << "\n";
	callsOut << "sample\ttotalPairs\tplasmodiumPairs\tplasmodiumFracOfTotal\tprimary\tprimaryDnaFrac\tcoinfected"
			"\tpresent\tlocalized\ttrace" << "\n";
	std::vector<ScreenTab> allTabs;
	for (const auto & tabFnp : tokenizeString(tabs, ",")) {
		for (auto & tab : readScreenTabs(tabFnp)) {
			allTabs.emplace_back(std::move(tab));
		}
	}
	for (const auto & tab : allTabs) {
		const double sampleLength = njh::in(tab.sample, readLengths) ? readLengths[tab.sample] : readLength;
		const auto len = matrix.nearestLength(sampleLength);
		std::vector<double> counts;
		uint64_t plasmodiumPairs = 0;
		for (const auto & sp : speciesList) {
			const auto setPos = tab.sets.find(sp);
			const uint64_t reads = tab.sets.end() == setPos ? 0 : setPos->second.reads;
			counts.emplace_back(static_cast<double>(reads));
			plasmodiumPairs += reads;
		}
		//counts = M^T n
		const auto M = matrixFor(len);
		std::vector<std::vector<double>> Mt(speciesList.size(), std::vector<double>(speciesList.size(), 0));
		for (size_t source = 0; source < speciesList.size(); ++source) {
			for (size_t set = 0; set < speciesList.size(); ++set) {
				Mt[set][source] = M[source][set];
			}
		}
		const auto corrected = plasmodiumPairs > 0 ? nnls(Mt, counts) : std::vector<double>(speciesList.size(), 0);
		std::vector<double> copies(speciesList.size(), 0);
		for (size_t idx = 0; idx < speciesList.size() && !sizes.empty(); ++idx) {
			copies[idx] = corrected[idx] / sizes[idx];
		}
		const auto frac = [](const std::vector<double> & vals, size_t idx) {
			const double total = std::accumulate(vals.begin(), vals.end(), 0.0);
			return total > 0 ? vals[idx] / total : 0;
		};
		size_t primary = 0;
		for (size_t idx = 1; idx < speciesList.size(); ++idx) {
			if (frac(corrected, idx) > frac(corrected, primary)) {
				primary = idx;
			}
		}
		VecStr present;
		VecStr localized;
		VecStr trace;
		for (const auto & spEnum : iter::enumerate(speciesList)) {
			const auto idx = spEnum.index;
			const auto setPos = tab.sets.find(spEnum.element);
			const ScreenTab::SetRow setRow = tab.sets.end() == setPos ? ScreenTab::SetRow{} : setPos->second;
			const double dnaFrac = frac(corrected, idx);
			const double breadth = setRow.hasBreadth ? setRow.breadth : 0;
			const double genomeWideFrac = dnaFrac * std::min(1.0, breadth);
			std::string status = "primary";
			VecStr flags;
			if (idx != primary || 0 == plasmodiumPairs) {
				if (setRow.reads < minReads) {
					status = "absent";
				} else if (genomeWideFrac < minFrac) {
					status = breadth < minBreadth ? "localized" : "trace";
				} else {
					status = "present";
					if (breadth < minBreadth) {
						flags.emplace_back("piled");
					}
					if (setRow.reads < confidentReads) {
						flags.emplace_back("low_reads");
					}
				}
			}
			const auto label = spEnum.element + ":" + estd::to_string(roundDecPlaces(dnaFrac, 5)) +
					(flags.empty() ? std::string() : ":" + njh::conToStr(flags, "+"));
			if ("present" == status) {
				present.emplace_back(label);
			} else if ("localized" == status) {
				localized.emplace_back(label);
			} else if ("trace" == status) {
				trace.emplace_back(label);
			}
			speciesOut << tab.sample
					<< "\t" << tab.totalPairs
					<< "\t" << sampleLength
					<< "\t" << len
					<< "\t" << spEnum.element
					<< "\t" << setRow.reads
					<< "\t" << frac(counts, idx)
					<< "\t" << dnaFrac
					<< "\t" << (sizes.empty() ? std::string("NA") : estd::to_string(frac(copies, idx)))
					<< "\t" << setRow.breadthKmers
					<< "\t" << setRow.breadthHits
					<< "\t" << setRow.breadthDistinct
					<< "\t" << setRow.breadthExpected
					<< "\t" << (setRow.hasBreadth ? estd::to_string(setRow.breadth) : std::string("NA"))
					<< "\t" << genomeWideFrac
					<< "\t" << speciesList[primary]
					<< "\t" << status
					<< "\t" << (flags.empty() ? std::string(".") : njh::conToStr(flags, ",")) << "\n";
		}
		auto listOrDot = [](const VecStr & vals) {
			return vals.empty() ? std::string(".") : njh::conToStr(vals, ",");
		};
		callsOut << tab.sample
				<< "\t" << tab.totalPairs
				<< "\t" << plasmodiumPairs
				<< "\t" << (tab.totalPairs > 0 ? plasmodiumPairs / static_cast<double>(tab.totalPairs) : 0)
				<< "\t" << (plasmodiumPairs > 0 ? speciesList[primary] : std::string("none"))
				<< "\t" << (plasmodiumPairs > 0 ? frac(corrected, primary) : 0)
				<< "\t" << njh::boolToStr(!present.empty())
				<< "\t" << listOrDot(present)
				<< "\t" << listOrDot(localized)
				<< "\t" << listOrDot(trace) << "\n";
	}
	return 0;
}

}  // namespace njhseq
