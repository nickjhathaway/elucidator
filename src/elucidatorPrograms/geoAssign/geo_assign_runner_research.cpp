//
// Created by Nicholas Hathaway on 12/11/25.
//
// The methods-development half of geo-assign: checking a reference rather than using one.
// These are in C++ with the rest so that none of the work has to leave the tree, not
// because the pipeline runs them.
//

#include "geo_assign_runner.hpp"

#include <njhseq/GeoAssign.h>
#include <njhseq/IO/OutputStream.hpp>

#include <iomanip>

namespace njhseq {

using namespace geoassign;
using namespace geoassigncli;

namespace {

OutOptions geoOut(const seqSetUp & setUp, const std::string & name) {
	OutOptions opts{njh::files::make_path(setUp.pars_.directoryName_, name)};
	opts.overWriteFile_ = true;
	return opts;
}

/**@brief The reference, its per-sample labels at one level, and that level's geography
 *
 * Every one of these commands needs the same four things, and getting the order of the
 * loads wrong is how a level silently becomes "country".
 */
struct LoadedRef {
	AlleleTable ref;
	std::unordered_map<std::string, std::string> countryOfSample;
	std::unordered_map<std::string, int32_t> yearByName;
	std::unordered_map<std::string, std::unordered_map<std::string, std::string>> geo;
	std::vector<std::string> countryOrder;
	std::vector<std::string> levelsInTable;
	std::string kind;
};

LoadedRef loadRef(const bfs::path & refFnp, const bfs::path & sampleMetaFnp,
                  const bfs::path & geoMetaFnp) {
	LoadedRef out;
	SampleMeta fileMeta;
	out.ref = loadAlleleTableOrPmo(refFnp.string(), &out.kind, &fileMeta);
	auto meta = resolveSampleMeta(sampleMetaFnp, fileMeta, out.ref.sampleName, "--ref",
	                              out.kind, std::cout);
	out.countryOfSample = std::move(meta.country);
	out.yearByName = std::move(meta.year);
	out.geo = readGeoMeta(geoMetaFnp.string(), out.levelsInTable, &out.countryOrder);
	return out;
}

/**@brief Per reference sample, its collection year or INT32_MIN
 */
std::vector<int32_t> yearsOf(const AlleleTable & ref,
                             const std::unordered_map<std::string, int32_t> & yearByName) {
	std::vector<int32_t> out(ref.nSamples(), std::numeric_limits<int32_t>::min());
	for (const auto pos : iter::range(ref.nSamples())) {
		auto search = yearByName.find(ref.sampleName[pos]);
		if (search != yearByName.end()) {
			out[pos] = search->second;
		}
	}
	return out;
}

/**@brief The populations at one level with at least minSamplesPerPop reference samples
 */
std::vector<std::string> candidatePops(const std::vector<std::string> & labelOf,
                                       uint32_t minSamplesPerPop,
                                       std::map<std::string, uint32_t> & countsOut) {
	for (const auto & label : labelOf) {
		if (!label.empty()) {
			++countsOut[label];
		}
	}
	std::vector<std::string> candidates;
	for (const auto & pop : countsOut) {
		if (pop.second >= minSamplesPerPop) {
			candidates.emplace_back(pop.first);
		}
	}
	return candidates;
}

[[noreturn]] void refuse(const std::string & what) {
	std::stringstream ss;
	ss << __PRETTY_FUNCTION__ << " " << __FILE__ << " " << __LINE__ << ", error " << what << "\n";
	throw std::runtime_error{ss.str()};
}

}  // namespace

int GeoAssignRunner::geoAssignRefFreqs(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path refFnp;
	bfs::path geoMetaFnp;
	bfs::path sampleMetaFnp;
	std::string level = "country";
	uint32_t minSamplesPerPop = 10;
	FreqPars freq;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(refFnp, "--ref", "Reference PMO or flat allele table", true);
	setUp.setOption(geoMetaFnp, "--geoMeta", "Country-to-level table", true);
	setSampleMetaOption(setUp, sampleMetaFnp, false);
	setUp.setOption(level, "--level", "Geographic level to build frequencies at");
	setUp.setOption(minSamplesPerPop, "--minSamplesPerPop",
	                "Drop a population with fewer reference samples than this");
	setUp.setOption(freq.kappa, "--kappa", "Dirichlet concentration of the frequency prior");
	std::string priorStr = priorName(freq.prior);
	setUp.setOption(priorStr, "--prior", "spatial, global or flat");
	freq.prior = priorFromName(priorStr);
	setUp.setOption(freq.rhoKm, "--rhoKm", "Length scale in km of the spatial prior");
	setUp.processDirectoryOutputName("geoAssignRefFreqs_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	auto loaded = loadRef(refFnp, sampleMetaFnp, geoMetaFnp);
	const auto centroids = CentroidLookup::builtin();
	const auto labelOf = labelRefSamples(loaded.ref, loaded.countryOfSample, loaded.geo, level);
	std::map<std::string, uint32_t> perPop;
	const auto candidates = candidatePops(labelOf, minSamplesPerPop, perPop);
	if (candidates.size() < 2) {
		refuse("fewer than two populations at or above --minSamplesPerPop");
	}
	const auto counts = countsFor(loaded.ref, labelOf, candidates, level);
	const auto levelCoords = levelCentroids(loaded.countryOrder, loaded.geo, centroids, level);
	const auto model = estimateFreqs(counts, levelCoords, freq);

	std::cout << "reference " << loaded.kind << ", " << loaded.ref.nSamples() << " samples, "
			<< loaded.ref.nLoci() << " loci" << std::endl;
	std::cout << level << ": " << candidates.size() << " of " << perPop.size()
			<< " populations at or above " << minSamplesPerPop << ", " << model.nLoci() << " loci"
			<< std::endl;

	{
		OutputStream out{geoOut(setUp, "freqs.tsv")};
		out << "level\tpopulation\ttarget_name\tallele\tfreq\tlog_freq\ttyped" << std::endl;
		out << std::setprecision(17);
		for (const auto locus : iter::range(model.nLoci())) {
			for (const auto pop : iter::range(model.nPops())) {
				for (const auto allele : iter::range(model.alleleSeq[locus].size())) {
					const auto cell = pop * model.alleleSeq[locus].size() + allele;
					out << model.level << "\t" << model.popName[pop] << "\t"
							<< model.targetName[locus] << "\t" << model.alleleSeq[locus][allele]
							<< "\t" << model.freq[locus][cell] << "\t" << model.logFreq[locus][cell]
							<< "\t" << (model.typed[locus][pop] ? 1 : 0) << std::endl;
				}
			}
		}
	}
	{
		OutputStream out{geoOut(setUp, "population_counts.tsv")};
		out << "level\tpopulation\tn_samples\tused_as_candidate" << std::endl;
		for (const auto & pop : perPop) {
			out << level << "\t" << pop.first << "\t" << pop.second << "\t"
					<< (njh::in(pop.first, candidates) ? "true" : "false") << std::endl;
		}
	}
	return 0;
}

int GeoAssignRunner::geoAssignCrossValidate(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path refFnp;
	bfs::path geoMetaFnp;
	bfs::path sampleMetaFnp;
	std::string levels = "country";
	std::string clusterCol;
	bool yearBins = false;
	bool binTruthAsBinned = false;
	CvPars pars;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(refFnp, "--ref", "Reference PMO or flat allele table", true);
	setUp.setOption(geoMetaFnp, "--geoMeta", "Country-to-level table", true);
	setSampleMetaOption(setUp, sampleMetaFnp, false);
	setUp.setOption(levels, "--levels", "Comma-separated levels to cross-validate at");
	setUp.setOption(pars.nBoot, "--nBoot", "Number of folds");
	setUp.setOption(pars.propTest, "--propTest", "Fraction of samples held out per fold");
	setUp.setOption(pars.seed, "--seed", "Seed for the splitter");
	setUp.setOption(pars.nJobs, "--nJobs", "Folds to run at once");
	setUp.setOption(clusterCol, "--clusterCol",
	                "Column of --sampleMeta to keep whole across a split, e.g. a site or a study. "
	                "Random splits put near-duplicate infections on both sides and overstate "
	                "recall by around ten points, so set this whenever the column exists");
	setUp.setOption(yearBins, "--yearBins", "Cut reference populations by place and year");
	setUp.setOption(binTruthAsBinned, "--binTruthAsBinned",
	                "Score a binned prediction against the binned truth instead of rolling both up "
	                "to the plain unit; harder, and a different question");
	setUp.setOption(pars.assign.minSamplesPerPop, "--minSamplesPerPop",
	                "Drop a population with fewer reference samples than this");
	setUp.processDirectoryOutputName("geoAssignCrossValidate_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	auto loaded = loadRef(refFnp, sampleMetaFnp, geoMetaFnp);
	pars.assign.levels = tokenizeString(levels, ",");
	pars.assign.yearBins = yearBins;
	pars.binTruth = binTruthAsBinned ? BinTruth::asBinned : BinTruth::rollUpToParent;
	if (yearBins) {
		pars.yearOfSample = yearsOf(loaded.ref, loaded.yearByName);
	}

	// the cluster map doubles as the stratification key; with none the splitter stratifies
	// on the truth itself, which is what makes a random split optimistic
	std::unordered_map<std::string, std::string> clusterOfSample;
	if (!clusterCol.empty()) {
		// the only option here that reads a column of its own: a PMO's specimen_info is walked
		// for country and year and nothing else, so there is no PMO fallback to offer
		if (sampleMetaFnp.empty()) {
			refuse("--clusterCol names a column of --sampleMeta, so --sampleMeta has to be given; "
			       "a reference PMO supplies country and collection_year but no other column");
		}
		table meta(sampleMetaFnp, "\t", true);
		meta.checkForColumnsThrow(VecStr{"library_sample_name", clusterCol}, __PRETTY_FUNCTION__);
		const auto namePos = meta.getColPos("library_sample_name");
		const auto clusterPos = meta.getColPos(clusterCol);
		for (const auto & row : meta) {
			if (!row[namePos].empty()) {
				clusterOfSample[row[namePos]] = row[clusterPos];
			}
		}
		std::cout << "grouping splits by " << clusterCol << ": "
				<< std::set<std::string>(njh::getVecOfMapValues(clusterOfSample).begin(),
				                         njh::getVecOfMapValues(clusterOfSample).end()).size()
				<< " distinct values" << std::endl;
	}

	const auto centroids = CentroidLookup::builtin();
	const auto res = crossValidate(loaded.ref, loaded.countryOfSample, loaded.geo,
	                               loaded.countryOrder, centroids, clusterOfSample, pars);

	for (const auto & warning : res.warnings) {
		std::cout << "note: " << warning << std::endl;
	}
	std::cout << res.foldsRun << " folds run, " << res.foldsSkipped << " skipped" << std::endl;
	for (const auto & lvl : res.perLevel) {
		std::cout << lvl.level << ": accuracy " << lvl.meanAccuracy << " +/- " << lvl.sdAccuracy
				<< ", balanced " << lvl.meanBalancedAccuracy << ", MCC " << lvl.meanMcc
				<< ", groups " << lvl.meanNGroups << std::endl;
	}

	{
		OutputStream out{geoOut(setUp, "per_level.tsv")};
		out << "level\tn_boot\tmean_accuracy\tsd_accuracy\tmean_balanced_accuracy\t"
				"sd_balanced_accuracy\tmean_mcc\tsd_mcc\tmean_n_zero_recall\tmean_n_groups\t"
				"mean_n_test" << std::endl;
		out << std::setprecision(17);
		for (const auto & lvl : res.perLevel) {
			out << lvl.level << "\t" << lvl.nBoot << "\t" << lvl.meanAccuracy << "\t"
					<< lvl.sdAccuracy << "\t" << lvl.meanBalancedAccuracy << "\t"
					<< lvl.sdBalancedAccuracy << "\t" << lvl.meanMcc << "\t" << lvl.sdMcc << "\t"
					<< lvl.meanNZeroRecall << "\t" << lvl.meanNGroups << "\t" << lvl.meanNTest
					<< std::endl;
		}
	}
	{
		OutputStream out{geoOut(setUp, "per_group.tsv")};
		out << "level\tgroup\tn_boot\tmean_recall\tsd_recall\tmean_precision\tmean_f1\t"
				"mean_specificity\tmean_npv\tmean_n_test\tmean_true_available\ttotal_n_samples"
				<< std::endl;
		out << std::setprecision(17);
		for (const auto & grp : res.perGroup) {
			out << grp.level << "\t" << grp.group << "\t" << grp.nBoot << "\t" << grp.meanRecall
					<< "\t" << grp.sdRecall << "\t" << grp.meanPrecision << "\t" << grp.meanF1
					<< "\t" << grp.meanSpecificity << "\t" << grp.meanNpv << "\t" << grp.meanNTest
					<< "\t" << grp.meanTrueAvail << "\t" << grp.totalNSamples << std::endl;
		}
	}
	{
		OutputStream out{geoOut(setUp, "misassignment.tsv")};
		out << "level\ttrue_group\tassigned_to\trank\tn_misassigned\tfrac_of_true_group"
				<< std::endl;
		out << std::setprecision(17);
		for (const auto & row : res.mis) {
			out << row.level << "\t" << row.trueGroup << "\t" << row.assignedTo << "\t" << row.rank
					<< "\t" << row.nMisassigned << "\t" << row.fracOfTrueGroup << std::endl;
		}
	}
	return 0;
}

int GeoAssignRunner::geoAssignPlanYearBins(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path refFnp;
	bfs::path sampleMetaFnp;
	std::string level = "country";
	YearBinPars pars;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(refFnp, "--ref", "Reference PMO or flat allele table", true);
	setSampleMetaOption(setUp, sampleMetaFnp, false);
	setUp.setOption(level, "--level", "Level whose units are cut into year bins");
	setUp.setOption(pars.alpha, "--alpha",
	                "Multiplier on a unit's own separation from its nearest neighbour, which sets "
	                "how far apart two years must be to stay separate bins");
	setUp.setOption(pars.minD, "--minD", "Floor on that threshold");
	setUp.setOption(pars.fixedD, "--fixedD",
	                "Use this threshold everywhere instead of measuring each unit's separation");
	setUp.setOption(pars.minBinN, "--minBinN", "Smallest bin to keep as its own population");
	std::string sepModeStr = sepModeName(pars.sepMode);
	setUp.setOption(sepModeStr, "--separationMode", "year_matched or all_years");
	pars.sepMode = sepModeFromName(sepModeStr);
	std::string linkageStr = linkageName(pars.linkage);
	setUp.setOption(linkageStr, "--linkage", "complete or single");
	pars.linkage = linkageFromName(linkageStr);
	std::string mergeTestStr = mergeTestName(pars.mergeTest);
	setUp.setOption(mergeTestStr, "--mergeTest",
	                "threshold, or permutation to test each merge against a null drawn from the "
	                "pair itself. Jost's D is biased upward at small n and the bias depends on the "
	                "population's own diversity, so no fixed threshold is right across that range");
	pars.mergeTest = mergeTestFromName(mergeTestStr);
	setUp.setOption(pars.nPerm, "--nPerm", "Permutations per merge, with --mergeTest permutation");
	setUp.setOption(pars.permAlpha, "--permAlpha", "Significance level for that test");
	setUp.setOption(pars.seed, "--seed", "Seed for the permutations");
	setUp.setOption(pars.nJobs, "--nJobs", "Units to plan at once");
	setUp.processDirectoryOutputName("geoAssignPlanYearBins_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	std::string kind;
	SampleMeta fileMeta;
	auto ref = loadAlleleTableOrPmo(refFnp.string(), &kind, &fileMeta);
	const auto meta = resolveSampleMeta(sampleMetaFnp, fileMeta, ref.sampleName, "--ref",
	                                    kind, std::cout);
	const auto & countryOfSample = meta.country;
	const auto & yearByName = meta.year;

	std::vector<std::string> unitOf(ref.nSamples());
	for (const auto pos : iter::range(ref.nSamples())) {
		auto search = countryOfSample.find(ref.sampleName[pos]);
		if (search != countryOfSample.end()) {
			unitOf[pos] = search->second;
		}
	}
	const auto yearOf = yearsOf(ref, yearByName);

	const auto plans = planYearBins(ref, unitOf, yearOf, pars);
	const auto summary = planSummary(plans);

	std::map<std::pair<std::string, int32_t>, uint32_t> perUnitYear;
	for (const auto pos : iter::range(ref.nSamples())) {
		if (!unitOf[pos].empty() && yearOf[pos] != std::numeric_limits<int32_t>::min()) {
			++perUnitYear[{unitOf[pos], yearOf[pos]}];
		}
	}
	const auto membership = binMembership(plans, level, perUnitYear);

	uint32_t nBins = 0;
	for (const auto & plan : plans) {
		nBins += plan.second.bins.size();
	}
	std::cout << "reference " << kind << ", " << ref.nSamples() << " samples" << std::endl;
	std::cout << plans.size() << " units, " << perUnitYear.size() << " unit-years -> " << nBins
			<< " bins" << std::endl;

	{
		OutputStream out{geoOut(setUp, "summary.tsv")};
		out << "unit\tn_years\tn_bins\tnearest_unit_d\tthreshold\tbins" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : summary) {
			out << row.unit << "\t" << row.nYears << "\t" << row.nBins << "\t" << row.nearestUnitD
					<< "\t" << row.threshold << "\t" << row.bins << std::endl;
		}
	}
	{
		OutputStream out{geoOut(setUp, "membership.tsv")};
		out << "level\tunit\tbin\tyear\tyears_in_bin\tn_samples\tnearest_unit_d\tthreshold"
				<< std::endl;
		out << std::setprecision(17);
		for (const auto & row : membership) {
			out << row.level << "\t" << row.unit << "\t" << row.bin << "\t" << row.year << "\t"
					<< row.yearsInBin << "\t" << row.nSamples << "\t" << row.nearestUnitD << "\t"
					<< row.threshold << std::endl;
		}
	}
	{
		OutputStream out{geoOut(setUp, "merges.tsv")};
		out << "unit\tstep\tbin_a\tbin_b\td" << std::endl;
		out << std::setprecision(17);
		for (const auto & plan : plans) {
			uint32_t step = 0;
			for (const auto & merge : plan.second.merges) {
				out << plan.first << "\t" << step++ << "\t" << std::get<0>(merge) << "\t"
						<< std::get<1>(merge) << "\t";
				if (std::isnan(std::get<2>(merge))) {
					out << "nan" << std::endl;
				} else {
					out << std::get<2>(merge) << std::endl;
				}
			}
		}
	}
	savePlans({{level, plans}}, geoOut(setUp, "plans.json"),
	          {{"level", level},
	           {"alpha", estd::to_string(pars.alpha)},
	           {"min_d", estd::to_string(pars.minD)},
	           {"min_bin_n", estd::to_string(pars.minBinN)},
	           {"separation_mode", sepModeName(pars.sepMode)},
	           {"linkage", linkageName(pars.linkage)},
	           {"merge_test", mergeTestName(pars.mergeTest)}});
	return 0;
}

int GeoAssignRunner::geoAssignRankLoci(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path refFnp;
	bfs::path geoMetaFnp;
	bfs::path sampleMetaFnp;
	bfs::path regionsBedFnp;
	std::string level = "country";
	std::string modeStr = "neighbour_topk";
	uint32_t kNeighbours = 5;
	uint32_t minSamplesPerPop = 10;
	int64_t padding = 0;
	uint32_t nSelect = 0;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(refFnp, "--ref", "Reference PMO or flat allele table", true);
	setUp.setOption(geoMetaFnp, "--geoMeta", "Country-to-level table", true);
	setSampleMetaOption(setUp, sampleMetaFnp, false);
	setUp.setOption(level, "--level", "Level whose populations a locus has to separate");
	setUp.setOption(modeStr, "--mode",
	                "How a locus's pairwise D values become one score: neighbour_topk averages over "
	                "each population's k nearest neighbours, mean over all pairs, min_pair takes "
	                "the worst pair");
	setUp.setOption(kNeighbours, "--kNeighbours", "k, with --mode neighbour_topk");
	setUp.setOption(minSamplesPerPop, "--minSamplesPerPop",
	                "Drop a population with fewer reference samples than this");
	setUp.setOption(regionsBedFnp, "--drugResistanceBed",
	                "BED of regions to flag overlaps with, instead of the P. falciparum "
	                "drug-resistance genes compiled in");
	setUp.setOption(padding, "--padding", "Bases to pad each region by before testing overlap");
	setUp.setOption(nSelect, "--nSelect", "Also write the top this many loci as a panel");
	setUp.processDirectoryOutputName("geoAssignRankLoci_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	auto loaded = loadRef(refFnp, sampleMetaFnp, geoMetaFnp);
	const auto centroids = CentroidLookup::builtin();
	const auto labelOf = labelRefSamples(loaded.ref, loaded.countryOfSample, loaded.geo, level);
	std::map<std::string, uint32_t> perPop;
	const auto candidates = candidatePops(labelOf, minSamplesPerPop, perPop);
	if (candidates.size() < 2) {
		refuse("fewer than two populations at or above --minSamplesPerPop");
	}
	const auto counts = countsFor(loaded.ref, labelOf, candidates, level);
	const auto coords = levelCentroids(loaded.countryOrder, loaded.geo, centroids, level);
	const auto ranked = rankLociByDifferentiation(counts, loaded.ref, labelOf,
	                                              rankModeFromName(modeStr), coords, kNeighbours);

	uint32_t unparsed = 0;
	const auto regions = regionsBedFnp.empty()
			                     ? builtinDrugResistanceRegions()
			                     : readRegionsBed(regionsBedFnp.string());
	const auto flags = flagDrugResistanceLoci(loaded.ref.locusName, regions, padding, &unparsed);
	uint32_t nResistance = 0;
	for (const auto & flag : flags) {
		nResistance += flag.isDrugResistance ? 1 : 0;
	}

	std::cout << "reference " << loaded.kind << ", " << loaded.ref.nSamples() << " samples, "
			<< loaded.ref.nLoci() << " loci; " << candidates.size() << " of " << perPop.size()
			<< " populations" << std::endl;
	if (unparsed > 0) {
		std::cout << "note: " << unparsed << " of " << flags.size()
				<< " target names do not encode chrom-start-end, so they cannot be checked against "
				<< "the regions" << std::endl;
	}
	std::cout << nResistance << " of " << flags.size() << " targets overlap a flagged region"
			<< std::endl;
	for (const auto pos : iter::range(std::min<size_t>(5, ranked.size()))) {
		std::cout << "  " << (pos + 1) << ". " << ranked[pos].targetName << "  "
				<< ranked[pos].score << std::endl;
	}

	{
		OutputStream out{geoOut(setUp, "ranked.tsv")};
		out << "rank\ttarget_name\tscore\tmode\tmean_within_pop_het\tn_alleles\tn_pops_typed\t"
				"n_samples_typed" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : ranked) {
			out << row.rank << "\t" << row.targetName << "\t" << row.score << "\t" << row.mode
					<< "\t" << row.meanWithinPopHet << "\t" << row.nAlleles << "\t"
					<< row.nPopsTyped << "\t" << row.nSamplesTyped << std::endl;
		}
	}
	{
		OutputStream out{geoOut(setUp, "region_overlap.tsv")};
		out << "target_name\tchrom\tstart\tend\tparsed\tis_drug_resistance\toverlapping_genes"
				<< std::endl;
		for (const auto & flag : flags) {
			out << flag.targetName << "\t" << flag.chrom << "\t" << flag.start << "\t" << flag.end
					<< "\t" << (flag.parsed ? "true" : "false") << "\t"
					<< (flag.isDrugResistance ? "true" : "false") << "\t" << flag.overlappingGenes
					<< std::endl;
		}
	}
	{
		OutputStream out{geoOut(setUp, "pairwise_d.tsv")};
		out << "target_name\tpopulation_a\tpopulation_b\tjost_d" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : jostDPerLocus(counts)) {
			out << row.targetName << "\t" << row.popA << "\t" << row.popB << "\t" << row.d
					<< std::endl;
		}
	}
	if (nSelect > 0) {
		OutputStream out{geoOut(setUp, "selected.tsv")};
		out << "target_name" << std::endl;
		for (const auto & name : selectLoci(ranked, nSelect)) {
			out << name << std::endl;
		}
	}
	return 0;
}

} //namespace njhseq
