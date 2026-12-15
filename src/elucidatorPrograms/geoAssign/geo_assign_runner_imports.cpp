//
// Created by Nicholas Hathaway on 12/11/25.
//
// Looking for infections that do not belong where they were collected.
//
// Two commands, and they answer different questions, so read this before choosing:
//
//   geoAssignImportScan      needs a background reference. Holds each sample out in turn
//                            and asks which population it looks like, including which
//                            FOREIGN population it is unusually close to.
//
//   geoAssignFlagOutliers    needs no reference at all. Asks only whether a sample fits
//                            its own population worse than its peers do, and can then
//                            optionally attribute a foreign country if a background is
//                            supplied after all.
//
// DO NOT use the flag as a cheap first pass before the scan. Measured on 561 Uganda
// infections against a 44-country reference, the two agree barely at all: Spearman
// between local fit and foreign margin is -0.23, the worst six by local fit hold three of
// the 39 that prefer a foreign population, and the known import IM-23-046-VYCQ ranks 92nd
// of 561 by local fit and 1st by foreign margin. A threshold tight enough to flag a
// handful throws the real import away. Uganda is diverse enough to absorb an import
// without that infection's own likelihood looking unusual.
//

#include "geo_assign_runner.hpp"

#include <njhseq/GeoAssign.h>
#include <njhseq/IO/OutputStream.hpp>

#include <iomanip>

namespace njhseq {

using namespace geoassign;
using namespace geoassigncli;

namespace {

OutOptions impOut(const seqSetUp & setUp, const std::string & name) {
	OutOptions opts{njh::files::make_path(setUp.pars_.directoryName_, name)};
	opts.overWriteFile_ = true;
	return opts;
}

void writeLocalFit(const seqSetUp & setUp, const std::vector<OutlierRow> & flags) {
	OutputStream out{impOut(setUp, "local_fit.tsv")};
	out << "library_sample_name\tlocal_z\tnovel_z\tloci_frac\tn_loci\tassumed_mean_loglik\t"
			"flagged\treason" << std::endl;
	out << std::setprecision(17);
	for (const auto & row : flags) {
		out << row.sampleName << "\t" << row.localZ << "\t" << row.novelZ << "\t" << row.lociFrac
				<< "\t" << row.nLoci << "\t" << row.assumedMeanLoglik << "\t"
				<< (row.flagged ? "true" : "false") << "\t" << row.reason << std::endl;
	}
}

void writeAttribution(const seqSetUp & setUp, const std::vector<AttributionRow> & rows) {
	OutputStream out{impOut(setUp, "attribution.tsv")};
	out << "library_sample_name\tlocal_z\tnovel_z\tflagged\treason\ttop_foreign\t"
			"foreign_margin\tforeign_posterior\tassumed_rank\tassumed_posterior\t"
			"prefers_foreign\tdonor_thinly_referenced\tdonor_ref_samples\test_lat\test_lon\t"
			"spread_km" << std::endl;
	out << std::setprecision(17);
	for (const auto & row : rows) {
		out << row.sampleName << "\t" << row.localZ << "\t" << row.novelZ << "\t"
				<< (row.flagged ? "true" : "false") << "\t" << row.reason << "\t" << row.topForeign
				<< "\t" << row.foreignMargin << "\t" << row.foreignPosterior << "\t"
				<< row.assumedRank << "\t" << row.assumedPosterior << "\t"
				<< (row.prefersForeign ? "true" : "false") << "\t"
				<< (row.donorThinlyReferenced ? "true" : "false") << "\t" << row.donorRefSamples
				<< "\t" << row.location.estLat << "\t" << row.location.estLon << "\t"
				<< row.location.spreadKm << std::endl;
	}
}

}  // namespace

int GeoAssignRunner::geoAssignImportScan(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path testFnp;
	bfs::path backgroundFnp;
	bfs::path geoMetaFnp;
	bfs::path sampleMetaFnp;
	std::string assumedCountry;
	std::string groupCol;
	double minLociFrac = 0.5;
	bool yearBins = false;
	ScanPars pars;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(testFnp, "--test",
	                "The dataset to scan: a PMO or a flat allele table", true);
	setUp.setOption(assumedCountry, "--assumedCountry",
	                "Where these infections were collected, i.e. where they are assumed to be from",
	                true);
	setUp.setOption(backgroundFnp, "--background",
	                "Reference of other populations, so a sample can be given a foreign call. "
	                "Without it only the local fit is computed and nothing is attributed", true);
	setSampleMetaOption(setUp, sampleMetaFnp, false);
	setUp.setOption(geoMetaFnp, "--geoMeta", "Country-to-level table", true);
	setUp.setOption(pars.level, "--level", "Level the background populations are built at");
	setUp.setOption(pars.nFolds, "--nFolds",
	                "Folds to hold the scanned dataset out in. A sample is never in its own peer "
	                "set, so its own alleles cannot vouch for it");
	setUp.setOption(pars.seed, "--seed", "Seed for the fold split");
	setUp.setOption(pars.assign.minSamplesPerPop, "--minSamplesPerPop",
	                "Drop a background population with fewer samples than this. Thinly-referenced "
	                "populations attract donor calls out of proportion to their size, so 60 is a "
	                "better floor than the default when donor identity matters");
	setUp.setOption(minLociFrac, "--minLociFrac",
	                "Drop a scanned sample typed at less than this share of the usable panel. The "
	                "robust z is dominated by near-empty samples without it");
	setUp.setOption(yearBins, "--yearBins", "Build the background by place and year");
	setUp.setOption(groupCol, "--groupCol",
	                "Column of --geoMeta to roll the per-population affinities up to, e.g. region. "
	                "Uses equal draws per group, because taking the maximum over a group's "
	                "populations favours whichever group holds the most");
	setUp.processDirectoryOutputName("geoAssignImportScan_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	pars.assign.yearBins = yearBins;

	std::string testKind;
	std::string bgKind;
	SampleMeta bgFileMeta;
	auto test = loadAlleleTableOrPmo(testFnp.string(), &testKind);
	auto background = loadAlleleTableOrPmo(backgroundFnp.string(), &bgKind, &bgFileMeta);

	// --assumedCountry is where the scanned samples are taken to be from, so it is the
	// background that has to come out labelled; the scanned set's own metadata is not read
	const auto bgMeta = resolveSampleMeta(sampleMetaFnp, bgFileMeta, background.sampleName,
	                                      "--background", bgKind, std::cout);
	const auto & backgroundCountry = bgMeta.country;
	const auto & backgroundYear = bgMeta.year;
	std::vector<std::string> levelsInTable;
	std::vector<std::string> countryOrder;
	const auto geo = readGeoMeta(geoMetaFnp.string(), levelsInTable, &countryOrder);
	const auto centroids = CentroidLookup::builtin();

	std::cout << "test       " << testKind << ", " << test.nSamples() << " samples, "
			<< test.nLoci() << " loci" << std::endl;
	std::cout << "background " << bgKind << ", " << background.nSamples() << " samples"
			<< std::endl;

	const auto res = scanDataset(test, assumedCountry, &background, backgroundCountry,
	                             backgroundYear, geo, countryOrder, centroids, pars);
	for (const auto & warning : res.warnings) {
		std::cout << "note: " << warning << std::endl;
	}
	if (res.nDroppedBackground > 0) {
		std::cout << "note: " << res.nDroppedBackground
				<< " background samples are also in the scanned set and were dropped from the "
				<< "background" << std::endl;
	}

	const auto coords = levelCentroids(countryOrder, geo, centroids, pars.level);
	const auto thin = smallDonorPopulations(backgroundCountry, pars.assign.minSamplesPerPop);
	uint32_t nForeign = 0;
	for (const auto & row : res.summary) {
		nForeign += row.looksImported ? 1 : 0;
	}
	std::cout << nForeign << " of " << res.summary.size()
			<< " samples prefer a foreign population" << std::endl;
	if (!thin.empty()) {
		std::cout << "note: " << thin.size()
				<< " population(s) named as a donor are thinly referenced; read the name as a "
				<< "hypothesis, not a result" << std::endl;
	}

	{
		OutputStream out{impOut(setUp, "scan_full.tsv")};
		out << "library_sample_name\tpopulation\trank\tloglik\tmean_loglik\tposterior\tn_loci\t"
				"novel_allele_frac" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : res.full) {
			out << row.sampleName << "\t" << row.population << "\t" << row.rank << "\t"
					<< row.loglik << "\t" << row.meanLoglik << "\t" << row.posterior << "\t"
					<< row.nLoci << "\t" << row.novelAlleleFrac << std::endl;
		}
	}
	{
		OutputStream out{impOut(setUp, "scan_summary.tsv")};
		out << "library_sample_name\ttop_call\ttop_posterior\ttop_loglik\tmean_loglik\tn_loci\t"
				"novel_allele_frac\tassumed_posterior\tassumed_loglik\tassumed_rank\t"
				"top_foreign\tforeign_posterior\tforeign_loglik\tforeign_margin\tlooks_imported"
				<< std::endl;
		out << std::setprecision(17);
		for (const auto & row : res.summary) {
			out << row.sampleName << "\t" << row.topCall << "\t" << row.topPosterior << "\t"
					<< row.topLoglik << "\t" << row.meanLoglik << "\t" << row.nLoci << "\t"
					<< row.novelAlleleFrac << "\t" << row.assumedPosterior << "\t"
					<< row.assumedLoglik << "\t" << row.assumedRank << "\t" << row.topForeign
					<< "\t" << row.foreignPosterior << "\t" << row.foreignLoglik << "\t"
					<< row.foreignMargin << "\t" << (row.looksImported ? "true" : "false")
					<< std::endl;
		}
	}

	OutlierPars outlierPars;
	outlierPars.minLociFrac = minLociFrac;
	std::vector<std::string> notes;
	const auto flags = flagOutliers(res.full, assumedCountry, outlierPars, &notes);
	for (const auto & note : notes) {
		std::cout << "note: " << note << std::endl;
	}
	writeLocalFit(setUp, flags);
	// every sample, not only the flagged ones: see the header
	writeAttribution(setUp, attributeOutliers(flags, res.summary, backgroundCountry,
	                                          IMP_SMALL_REF_N, true));

	const auto affinity = foreignAffinity(res.full, assumedCountry);
	{
		OutputStream out{impOut(setUp, "foreign_affinity.tsv")};
		out << "library_sample_name\tforeign_population\tloglik\tmargin\tz" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : affinity) {
			out << row.sampleName << "\t" << row.foreignPopulation << "\t" << row.loglik << "\t"
					<< row.margin << "\t" << row.z << std::endl;
		}
	}
	{
		OutputStream out{impOut(setUp, "top_affinity.tsv")};
		out << "library_sample_name\tforeign_population\tloglik\tmargin\tz" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : topAffinity(affinity)) {
			out << row.sampleName << "\t" << row.foreignPopulation << "\t" << row.loglik << "\t"
					<< row.margin << "\t" << row.z << std::endl;
		}
	}
	if (!groupCol.empty()) {
		std::map<std::string, std::string> groups;
		for (const auto & country : geo) {
			auto search = country.second.find(groupCol);
			if (search != country.second.end() && !search->second.empty()) {
				groups[country.first] = search->second;
			}
		}
		const auto byGroup = groupAffinity(affinity, groups);
		OutputStream out{impOut(setUp, "group_affinity.tsv")};
		out << "library_sample_name\tgroup\tz" << std::endl;
		out << std::setprecision(17);
		for (const auto & row : byGroup) {
			out << row.sampleName << "\t" << row.group << "\t" << row.z << std::endl;
		}
		OutputStream topOut{impOut(setUp, "top_group.tsv")};
		topOut << "library_sample_name\tgroup\tz" << std::endl;
		topOut << std::setprecision(17);
		for (const auto & row : topGroup(byGroup)) {
			topOut << row.sampleName << "\t" << row.group << "\t" << row.z << std::endl;
		}
	}
	return 0;
}

int GeoAssignRunner::geoAssignFlagOutliers(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path testFnp;
	bfs::path backgroundFnp;
	bfs::path geoMetaFnp;
	bfs::path sampleMetaFnp;
	std::string assumedCountry;
	OutlierPars outlierPars;
	ScanPars pars;
	bool attributeFlaggedOnly = false;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(testFnp, "--test", "The population to look within: a PMO or allele table",
	                true);
	setUp.setOption(assumedCountry, "--assumedCountry",
	                "Where these infections were collected", true);
	setUp.setOption(outlierPars.localZMax, "--localZMax",
	                "Flag a sample whose fit to its own population is this many robust z below "
	                "the dataset's own median. The scale is the dataset's spread, not an absolute "
	                "null, so it moves if a large share of the dataset is imported");
	setUp.setOption(outlierPars.novelZMin, "--novelZMin",
	                "Flag a sample whose novel-allele fraction is this many robust z above the "
	                "dataset's median");
	setUp.setOption(outlierPars.requireBoth, "--requireBoth",
	                "Flag only a sample that trips both thresholds");
	setUp.setOption(outlierPars.minLociFrac, "--minLociFrac",
	                "Drop a sample typed at less than this share of the panel before "
	                "standardising. At 0 the rankings are topped by near-empty samples");
	setUp.setOption(backgroundFnp, "--background",
	                "Optional reference of other populations. With it, each sample also gets a "
	                "foreign call; without it the flag is computed from the dataset's own peers "
	                "and nothing else is needed");
	setSampleMetaOption(setUp, sampleMetaFnp, false);
	setUp.setOption(geoMetaFnp, "--geoMeta",
	                "Country-to-level table; only needed with --background", !backgroundFnp.empty());
	setUp.setOption(pars.level, "--level", "Level the background populations are built at");
	setUp.setOption(pars.nFolds, "--nFolds", "Folds to hold the dataset out in");
	setUp.setOption(pars.seed, "--seed", "Seed for the fold split");
	setUp.setOption(pars.assign.minSamplesPerPop, "--minSamplesPerPop",
	                "Drop a background population with fewer samples than this");
	setUp.setOption(attributeFlaggedOnly, "--attributeFlaggedOnly",
	                "Score only the flagged samples in stage two. Faster, and the per-sample "
	                "numbers are identical -- but it throws away the samples that prefer a "
	                "foreign population without fitting home badly, which is most of them; see "
	                "the note at the top of this file");
	setUp.processDirectoryOutputName("geoAssignFlagOutliers_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	std::string testKind;
	auto test = loadAlleleTableOrPmo(testFnp.string(), &testKind);
	std::cout << "test " << testKind << ", " << test.nSamples() << " samples, " << test.nLoci()
			<< " loci" << std::endl;

	// stage one: no reference, no geography, nothing but the dataset's own peers
	std::vector<std::string> levelsInTable;
	std::vector<std::string> countryOrder;
	std::unordered_map<std::string, std::unordered_map<std::string, std::string>> geo;
	const auto centroids = CentroidLookup::builtin();
	const auto stageOne = scanDataset(test, assumedCountry, nullptr, {}, {}, geo, countryOrder,
	                                  centroids, pars);
	std::vector<std::string> notes;
	const auto flags = flagOutliers(stageOne.full, assumedCountry, outlierPars, &notes);
	for (const auto & note : notes) {
		std::cout << "note: " << note << std::endl;
	}
	uint32_t nFlagged = 0;
	for (const auto & row : flags) {
		nFlagged += row.flagged ? 1 : 0;
	}
	std::cout << nFlagged << " of " << flags.size() << " samples flagged with no reference"
			<< std::endl;
	writeLocalFit(setUp, flags);

	if (backgroundFnp.empty()) {
		std::cout << "no --background, so nothing is attributed" << std::endl;
		return 0;
	}

	// stage two: the same folds, so the two stages describe the same split
	std::string bgKind;
	SampleMeta bgFileMeta;
	auto background = loadAlleleTableOrPmo(backgroundFnp.string(), &bgKind, &bgFileMeta);
	const auto bgMeta = resolveSampleMeta(sampleMetaFnp, bgFileMeta, background.sampleName,
	                                      "--background", bgKind, std::cout);
	const auto & backgroundCountry = bgMeta.country;
	const auto & backgroundYear = bgMeta.year;
	geo = readGeoMeta(geoMetaFnp.string(), levelsInTable, &countryOrder);

	ScanPars stageTwoPars = pars;
	stageTwoPars.suppliedFolds = stageOne.foldOf;
	if (attributeFlaggedOnly) {
		for (const auto & row : flags) {
			if (row.flagged) {
				stageTwoPars.restrictTo.emplace(row.sampleName);
			}
		}
		if (stageTwoPars.restrictTo.empty()) {
			std::cout << "nothing was flagged, so there is nothing to attribute" << std::endl;
			return 0;
		}
	}
	const auto stageTwo = scanDataset(test, assumedCountry, &background, backgroundCountry,
	                                  backgroundYear, geo, countryOrder, centroids, stageTwoPars);
	for (const auto & warning : stageTwo.warnings) {
		std::cout << "note: " << warning << std::endl;
	}

	const auto attributed = attributeOutliers(flags, stageTwo.summary, backgroundCountry,
	                                          IMP_SMALL_REF_N, !attributeFlaggedOnly);
	uint32_t nPrefersForeign = 0;
	for (const auto & row : attributed) {
		nPrefersForeign += row.prefersForeign ? 1 : 0;
	}
	std::cout << nPrefersForeign << " of " << attributed.size()
			<< " attributed samples prefer a foreign population" << std::endl;
	writeAttribution(setUp, attributed);
	return 0;
}

} //namespace njhseq
