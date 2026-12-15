//
// Created by Nicholas Hathaway on 12/11/25.
//

#include "geo_assign_runner.hpp"

#include <njhseq/GeoAssign.h>
#include <njhseq/IO/OutputStream.hpp>

#include <iomanip>

namespace njhseq {

using namespace geoassign;

GeoAssignRunner::GeoAssignRunner()
	: njh::progutils::ProgramRunner(
		{
			addFunc("geoAssign", geoAssign, false),
			addFunc("geoAssignRefFreqs", geoAssignRefFreqs, false),
			addFunc("geoAssignCrossValidate", geoAssignCrossValidate, false),
			addFunc("geoAssignPlanYearBins", geoAssignPlanYearBins, false),
			addFunc("geoAssignImportScan", geoAssignImportScan, false),
			addFunc("geoAssignFlagOutliers", geoAssignFlagOutliers, false),
			addFunc("geoAssignRankLoci", geoAssignRankLoci, false),
		}, //
		"GeoAssign") {
}

namespace geoassigncli {

void setSampleMetaOption(seqSetUp & setUp, bfs::path & sampleMetaFnp, bool required) {
	setUp.setOption(sampleMetaFnp, "--sampleMeta",
	                "Table with library_sample_name and country columns, and collection_year "
	                "when year binning. Optional when the input is a PMO, which carries its own "
	                "specimen metadata; required for a flat allele table. Given alongside a PMO "
	                "it wins, so it is also how to correct or extend what the PMO says",
	                required);
}

SampleMeta resolveSampleMeta(const bfs::path & sampleMetaFnp, const SampleMeta & fromFile,
                             const std::vector<std::string> & needLabels,
                             const std::string & needDesc, const std::string & fileKind,
                             std::ostream & out) {
	SampleMeta meta = fromFile;
	const bool fileHasMeta = !fromFile.empty();
	const auto fromFileLabelled = meta.nLabelled(needLabels);

	// what each source labels is counted separately, not read off the total: a
	// --sampleMeta keyed on the wrong column labels nothing, and with a PMO behind it the
	// total still comes out complete, so a line that reported only the total would credit
	// the table for labels it did not supply
	size_t fromTableLabelled = 0;
	if (!sampleMetaFnp.empty()) {
		const auto fromTable = readSampleMeta(sampleMetaFnp.string());
		fromTableLabelled = fromTable.nLabelled(needLabels);
		meta.overlay(fromTable);
	}
	const auto labelled = meta.nLabelled(needLabels);

	if (0 == labelled) {
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error none of the " << needLabels.size() << " "
				<< needDesc << " samples has a country; ";
		if (!sampleMetaFnp.empty() && fileHasMeta) {
			ss << "neither the " << fileKind << " in " << needDesc << " nor " << sampleMetaFnp
					<< " names any of them, so check that --sampleMeta is keyed on "
					"library_sample_name";
		} else if (!sampleMetaFnp.empty()) {
			ss << sampleMetaFnp << " names none of them, so check that it is keyed on "
					"library_sample_name";
		} else if (fileHasMeta) {
			ss << "the " << fileKind << " in " << needDesc << " carries metadata but names none "
					"of them, so a --sampleMeta table is needed";
		} else if ("PMO" == fileKind) {
			ss << needDesc << " is a PMO whose specimen_info gives a country for none of them, "
					"and no --sampleMeta was given";
		} else {
			ss << needDesc << " is an " << fileKind << ", which carries no metadata at all, so "
					"--sampleMeta is required with one";
		}
		ss << "\n";
		throw std::runtime_error{ss.str()};
	}

	out << "sample metadata: " << labelled << " of " << needLabels.size() << " " << needDesc
			<< " samples labelled";
	if (sampleMetaFnp.empty()) {
		out << ", from " << needDesc << "'s own " << fileKind << " metadata";
	} else if (!fileHasMeta) {
		out << ", from --sampleMeta";
	} else {
		out << "; --sampleMeta names " << fromTableLabelled << " of them and wins where it does, "
				<< needDesc << "'s own " << fileKind << " metadata names " << fromFileLabelled;
	}
	out << std::endl;
	if (!sampleMetaFnp.empty() && 0 == fromTableLabelled) {
		out << "note: --sampleMeta names none of the " << needDesc << " samples, so every label "
				"here came from " << needDesc << " itself; check that --sampleMeta is keyed on "
				"library_sample_name" << std::endl;
	}
	return meta;
}

}  // namespace geoassigncli

namespace {

using namespace geoassigncli;

/**@brief The options every geo-assign command shares, so they stay spelled the same
 */
struct CommonGeoPars {
	bfs::path geoMetaFnp;
	bfs::path sampleMetaFnp;
	bfs::path centroidsFnp;
	bfs::path aliasesFnp;
	uint32_t minSamplesPerPop{10};
	FreqPars freq;
	ScorePars score;

	void setOptions(seqSetUp & setUp, bool sampleMetaRequired) {
		setUp.setOption(geoMetaFnp, "--geoMeta",
		                "Table of country and the levels it rolls up into: a country column plus one "
		                "column per level, e.g. sub_region, region, continent", true);
		setSampleMetaOption(setUp, sampleMetaFnp, sampleMetaRequired);
		setUp.setOption(centroidsFnp, "--countryCentroids",
		                "Country centroids to use instead of the ones compiled in; needs country, lat "
		                "and lon columns");
		setUp.setOption(aliasesFnp, "--countryAliases",
		                "Country-name aliases to use instead of the ones compiled in; needs alias and "
		                "country columns");
		setUp.setOption(minSamplesPerPop, "--minSamplesPerPop",
		                "Drop a population with fewer reference samples than this. Small reference "
		                "populations attract calls they should not, so do not lower it without reason");
		setUp.setOption(freq.kappa, "--kappa", "Dirichlet concentration of the frequency prior");
		std::string priorStr = priorName(freq.prior);
		setUp.setOption(priorStr, "--prior",
		                "Prior over a population's allele frequencies: spatial, global or flat");
		freq.prior = priorFromName(priorStr);
		setUp.setOption(freq.rhoKm, "--rhoKm",
		                "Length scale in km of the spatial prior, how far a population borrows "
		                "frequencies from its neighbours");
		std::string locusModeStr = locusModeName(score.locusMode);
		setUp.setOption(locusModeStr, "--locusMode",
		                "Which loci a sample is scored on: intersect, union or all");
		score.locusMode = locusModeFromName(locusModeStr);
	}

	[[nodiscard]] CentroidLookup centroids() const {
		if (centroidsFnp.empty()) {
			return CentroidLookup::builtin();
		}
		return CentroidLookup::fromFile(centroidsFnp.string(),
		                                aliasesFnp.empty() ? "" : aliasesFnp.string());
	}
};

/**@brief Options for one file in the run's output directory
 *
 * OutputStream holds a mutex and so cannot be returned by value; this returns the options
 * and the stream is built where it is used.
 */
OutOptions outIn(const seqSetUp & setUp, const std::string & name) {
	OutOptions opts{njh::files::make_path(setUp.pars_.directoryName_, name)};
	opts.overWriteFile_ = true;
	return opts;
}

}  // namespace

int GeoAssignRunner::geoAssign(const njh::progutils::CmdArgs & inputCommands) {
	bfs::path refFnp;
	bfs::path testFnp;
	std::string levels = "country";
	bool yearBins = false;
	bool rollUp = false;
	bool keepUndatedRefSamples = false;
	bool noTrimDetection = false;
	CommonGeoPars common;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	setUp.setOption(refFnp, "--ref",
	                "Reference: a PMO (.json/.json.gz) or a flat allele table (.tsv/.tsv.gz)", true);
	setUp.setOption(testFnp, "--test",
	                "Samples to assign: a PMO or a flat allele table, independently of --ref", true);
	setUp.setOption(levels, "--levels",
	                "Comma-separated geographic levels to assign at, e.g. country,region. Each is a "
	                "column of --geoMeta, or 'country' itself");
	setUp.setOption(yearBins, "--yearBins",
	                "Cut each reference population into place-and-year populations, so a sample is "
	                "matched against the reference of its own era");
	setUp.setOption(keepUndatedRefSamples, "--keepUndatedRefSamples",
	                "Under --yearBins, keep reference samples the binning could not place -- no "
	                "collection_year, or a year no bin covers -- as a population named for the "
	                "plain place. They are dropped by default: such a population is every undated "
	                "era of that place pooled together, its frequencies are correspondingly "
	                "diffuse, and it competes with the same place's proper bins for calls it has "
	                "not earned. Turn this on to reproduce the old behaviour, or to keep a place "
	                "that would otherwise fall below --minSamplesPerPop");
	setUp.setOption(rollUp, "--rollUp",
	                "Get every level after the first in --levels by summing the first level's "
	                "posteriors over that level's members, instead of refitting the model on "
	                "reference samples relabelled to it. Refitting pools many countries into one "
	                "population, and a pooled allele spectrum is broad enough to beat the narrow "
	                "population a sample actually came from, so a coarse level can disagree with "
	                "the country call and be wrong. Order --levels finest first");
	setUp.setOption(noTrimDetection, "--noTrimDetection",
	                "Do not try trimming the reference haplotypes to match the test set. Detection is "
	                "driven by how many alleles match, not by length, so leaving it on is usually right");
	common.setOptions(setUp, false);
	setUp.processDirectoryOutputName("geoAssign_TODAY", true);
	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);

	AssignPars pars;
	pars.levels = tokenizeString(levels, ",");
	pars.yearBins = yearBins;
	pars.rollUp = rollUp;
	pars.keepUndatedRefSamples = keepUndatedRefSamples;
	pars.detectTrimming = !noTrimDetection;
	pars.minSamplesPerPop = common.minSamplesPerPop;
	pars.freq = common.freq;
	pars.score = common.score;

	std::string refKind;
	std::string testKind;
	SampleMeta refFileMeta;
	auto ref = loadAlleleTableOrPmo(refFnp.string(), &refKind, &refFileMeta);
	auto test = loadAlleleTableOrPmo(testFnp.string(), &testKind);

	// only the reference has to be labelled, and only the reference's own metadata can
	// label it: the test samples are the ones being assigned a country, so whatever their
	// file says about where they are from is never read, here or downstream
	const auto meta = resolveSampleMeta(common.sampleMetaFnp, refFileMeta, ref.sampleName,
	                                    "--ref", refKind, std::cout);
	const auto & countryOfSample = meta.country;
	const auto & yearByName = meta.year;
	std::vector<std::string> levelsInTable;
	std::vector<std::string> countryOrder;
	const auto geo = readGeoMeta(common.geoMetaFnp.string(), levelsInTable, &countryOrder);
	const auto centroids = common.centroids();

	std::vector<int32_t> yearOfRef(ref.nSamples(), std::numeric_limits<int32_t>::min());
	if (pars.yearBins) {
		uint32_t have = 0;
		for (size_t i = 0; i < ref.nSamples(); ++i) {
			auto search = yearByName.find(ref.sampleName[i]);
			if (search != yearByName.end()) {
				yearOfRef[i] = search->second;
				++have;
			}
		}
		std::cout << "year bins on; " << have << " of " << ref.nSamples()
				<< " reference samples have a collection_year, " << (ref.nSamples() - have)
				<< (keepUndatedRefSamples
						? " kept as a population named for the plain place (--keepUndatedRefSamples)"
						: " dropped; --keepUndatedRefSamples keeps them")
				<< std::endl;
		if (0 == have) {
			// binning would then relabel nothing and, with the default, drop the whole
			// reference; say so here rather than let "no candidate populations" surface
			std::cout << "note: no reference sample has a collection_year, so --yearBins has "
					"nothing to bin" << std::endl;
		}
	}

	std::cout << "reference " << refKind << ", " << ref.nSamples() << " samples, " << ref.nLoci()
			<< " loci" << std::endl;
	std::cout << "test      " << testKind << ", " << test.nSamples() << " samples, " << test.nLoci()
			<< " loci" << std::endl;

	// every test sample, kept before the table is moved into assign(): the wide table has
	// to carry a row for each one, scored or not. A sample that dropped out silently is
	// exactly what breaks a join against a heatmap's columns.
	auto allTestSamples = test.sampleName;
	std::sort(allTestSamples.begin(), allTestSamples.end());

	const auto res = assign(std::move(ref), std::move(test), countryOfSample, geo, countryOrder,
	                        centroids, pars, yearOfRef);

	std::cout << res.match.text() << std::endl;
	for (const auto & lr : res.levels) {
		if (!lr.skipped.empty()) {
			std::cout << lr.level << ": skipped -- " << lr.skipped << std::endl;
			continue;
		}
		std::cout << lr.level << ": " << lr.model.nPops() << " populations, " << lr.model.nLoci()
				<< " loci, " << lr.scores.size() << " samples scored, " << lr.locations.size()
				<< " located";
		if (!lr.rolledFrom.empty()) {
			std::cout << ", rolled up from " << lr.rolledFrom;
		}
		std::cout << std::endl;
		if (!lr.ungrouped.empty()) {
			// these keep their own name rather than being dropped, so say so: a reader who
			// does not know that would read the row as a population of this level
			std::cout << "  no '" << lr.level << "' label, reported under their own name: ";
			for (const auto pos : iter::range(std::min<size_t>(6, lr.ungrouped.size()))) {
				std::cout << (pos > 0 ? ", " : "") << lr.ungrouped[pos];
			}
			if (lr.ungrouped.size() > 6) {
				std::cout << ", ... (" << lr.ungrouped.size() << " in all)";
			}
			std::cout << std::endl;
		}
		if (!lr.droppedPops.empty()) {
			std::cout << "  below --minSamplesPerPop " << pars.minSamplesPerPop << ": ";
			for (const auto pos : iter::range(std::min<size_t>(6, lr.droppedPops.size()))) {
				std::cout << (pos > 0 ? ", " : "") << lr.droppedPops[pos] << "("
						<< lr.droppedPopN[pos] << ")";
			}
			if (lr.droppedPops.size() > 6) {
				std::cout << ", ...";
			}
			std::cout << std::endl;
		}
	}

	{
		OutputStream out{outIn(setUp, "assignments.tsv")};
		out << "level\tlibrary_sample_name\tassignment\tposterior\tloglik\tmean_loglik\t"
				"loglik_margin_to_next\tn_loci\tnovel_allele_frac\test_lat\test_lon\t"
				"spread_km\ttop_call_dist_km" << std::endl;
		out << std::setprecision(17);
		for (const auto & lr : res.levels) {
			if (!lr.skipped.empty()) {
				continue;
			}
			std::unordered_map<std::string, const LocationEstimate *> loc;
			for (const auto & est : lr.locations) {
				loc.emplace(est.sample, &est);
			}
			for (const auto & sc : lr.scores) {
				const uint32_t top = sc.ranked.front();
				out << lr.level << "\t" << sc.sampleName << "\t" << lr.model.popName[top] << "\t"
						<< sc.posterior[top] << "\t" << sc.loglik[top] << "\t" << sc.meanLoglik(top)
						<< "\t" << sc.marginToNext() << "\t" << sc.nLoci << "\t"
						<< sc.novelAlleleFrac();
				auto search = loc.find(sc.sampleName);
				if (search != loc.end()) {
					out << "\t" << search->second->estLat << "\t" << search->second->estLon << "\t"
							<< search->second->spreadKm << "\t" << search->second->topCallDistKm
							<< std::endl;
				} else {
					out << "\tnan\tnan\tnan\tnan" << std::endl;
				}
			}
		}
	}
	{
		// one row per test sample, one column per level: the shape an annotation table
		// wants, where assignments.tsv's one row per sample per level has to be pivoted
		// first. Columns of calls join as factors, the posterior beside each one as a
		// continuous track, so a weak call can be greyed out rather than dropped.
		OutputStream out{outIn(setUp, "sample_geo_meta.tsv")};
		std::vector<const LevelResult *> kept;
		for (const auto & lr : res.levels) {
			if (lr.skipped.empty()) {
				kept.push_back(&lr);
			}
		}
		out << "library_sample_name";
		for (const auto * lr : kept) {
			out << "\t" << lr->level << "\t" << lr->level << "_posterior";
		}
		out << "\tn_loci\tnovel_allele_frac\test_lat\test_lon\tspread_km" << std::endl;
		out << std::setprecision(17);

		// per level, sample -> its call and posterior; and per level its location estimate
		std::vector<std::unordered_map<std::string, const SampleScore *>> scoreBy(kept.size());
		std::vector<std::unordered_map<std::string, const LocationEstimate *>> locBy(kept.size());
		for (const auto pos : iter::range(kept.size())) {
			for (const auto & sc : kept[pos]->scores) {
				scoreBy[pos].emplace(sc.sampleName, &sc);
			}
			for (const auto & est : kept[pos]->locations) {
				locBy[pos].emplace(est.sample, &est);
			}
		}
		for (const auto & samp : allTestSamples) {
			out << samp;
			for (const auto pos : iter::range(kept.size())) {
				auto search = scoreBy[pos].find(samp);
				if (search == scoreBy[pos].end()) {
					// empty, not a placeholder word: R reads an empty cell as NA, and
					// ComplexHeatmap has na_col for it
					out << "\t\t";
					continue;
				}
				const auto & sc = *search->second;
				out << "\t" << kept[pos]->model.popName[sc.ranked.front()] << "\t"
						<< sc.posterior[sc.ranked.front()];
			}
			// the per-sample columns come from the FIRST level, which is the fitted one and
			// carries the finest coordinates; every rolled level scores on its loci anyway
			bool wrote = false;
			if (!kept.empty()) {
				auto search = scoreBy[0].find(samp);
				if (search != scoreBy[0].end()) {
					out << "\t" << search->second->nLoci << "\t" << search->second->novelAlleleFrac();
					auto le = locBy[0].find(samp);
					if (le != locBy[0].end()) {
						out << "\t" << le->second->estLat << "\t" << le->second->estLon << "\t"
								<< le->second->spreadKm;
					} else {
						out << "\t\t\t";
					}
					wrote = true;
				}
			}
			if (!wrote) {
				out << "\t\t\t\t\t";
			}
			out << std::endl;
		}
	}
	{
		// one row per population, which is what annotates the OTHER axis: a posterior matrix
		// has samples down one side and populations along the other, and sample_geo_meta.tsv
		// only speaks to the samples. Without this a caller has to reconstruct
		// "Sudan_2015 -> Sudan -> North East Africa" by splitting strings.
		OutputStream out{outIn(setUp, "population_geo_meta.tsv")};
		std::vector<std::string> cols{"country"};
		for (const auto & lv : levelsInTable) {
			if ("country" != lv) {
				cols.push_back(lv);
			}
		}
		out << "level\tpopulation\tunit\tn_ref_samples";
		for (const auto & c : cols) {
			out << "\t" << c;
		}
		out << std::endl;
		for (const auto & lr : res.levels) {
			if (!lr.skipped.empty()) {
				continue;
			}
			const auto pit = res.parentOf.find(lr.level);
			for (const auto pos : iter::range(lr.model.nPops())) {
				const std::string & pop = lr.model.popName[pos];
				// the plain place behind a year bin; a population that is not a bin is its own
				std::string unit = pop;
				if (pit != res.parentOf.end()) {
					auto search = pit->second.find(pop);
					if (search != pit->second.end()) {
						unit = search->second;
					}
				}
				out << lr.level << "\t" << pop << "\t" << unit << "\t"
						<< (pos < lr.popN.size() ? lr.popN[pos] : 0);
				const auto git = geo.find(unit);
				for (const auto & c : cols) {
					if (c == lr.level || (c == "country" && git != geo.end())) {
						// the level's own column names the unit, and so does country when the unit
						// is one -- a year bin's unit is its country
						out << "\t" << unit;
						continue;
					}
					if (git == geo.end()) {
						// the unit is not a country, so the country table says nothing about it;
						// left empty rather than guessed
						out << "\t";
						continue;
					}
					auto lv = git->second.find(c);
					out << "\t" << (lv == git->second.end() ? std::string() : lv->second);
				}
				out << std::endl;
			}
		}
	}
	{
		OutputStream out{outIn(setUp, "match_report.txt")};
		out << res.match.text();
	}
	{
		// the posterior over every population, not only the call: a sample pulled between
		// two neighbours is the interesting case and the call alone hides it
		OutputStream out{outIn(setUp, "posteriors.tsv")};
		out << "level\tlibrary_sample_name\tpopulation\trank\tposterior\tloglik" << std::endl;
		out << std::setprecision(17);
		for (const auto & lr : res.levels) {
			if (!lr.skipped.empty()) {
				continue;
			}
			for (const auto & sc : lr.scores) {
				for (const auto rank : iter::range(sc.ranked.size())) {
					const uint32_t pop = sc.ranked[rank];
					out << lr.level << "\t" << sc.sampleName << "\t" << lr.model.popName[pop] << "\t"
							<< (rank + 1) << "\t" << sc.posterior[pop] << "\t" << sc.loglik[pop]
							<< std::endl;
				}
			}
		}
	}

	return 0;
}

} //namespace njhseq
