#pragma once
//
// Created by Nicholas Hathaway on 12/11/25.
//
// Geographic assignment of Plasmodium falciparum infections from microhaplotypes: the
// command-line face of njhseq::geoassign (see njhseq/GeoAssign.h).
//
// The reference and the test set may each be a PMO (.json/.json.gz) or a flat allele
// table (.tsv/.tsv.gz), in any combination; nothing below the loader can tell which was
// given. A reference PMO is preferred, because it carries the specimen metadata the
// levels are built from and can hold region, sub-region and continent alongside country.
// That is also why --sampleMeta is optional: a PMO states the country and collection year
// of every specimen it holds, so the table is only needed for a flat allele table, or to
// override or extend what a PMO says.
//

#include <njhcpp/progutils.h>
#include <njhseq/GeoAssign.h>
#include <njhseq/common.h>
#include <njhseq/programUtils/seqSetUp.hpp>

namespace njhseq {

namespace geoassigncli {

/**@brief The metadata to label samples with: what the input files carry, overlaid by --sampleMeta
 *
 * --sampleMeta is optional because a reference PMO already states the country and
 * collection year of every specimen it holds; requiring the table alongside it would be
 * requiring the caller to restate the file and keep the two in step by hand. When the
 * table is given it wins, so it remains the way to correct or extend what a file says.
 *
 * A flat allele table carries no metadata, so with one of those and no --sampleMeta there
 * is nothing to build populations from. This refuses then, rather than letting an empty
 * model surface further down as an error about populations, which says nothing about the
 * metadata that was actually missing. It refuses on the same grounds when the sources
 * between them label none of the samples that need labelling.
 *
 * @param sampleMetaFnp --sampleMeta, or empty if it was not given
 * @param fromFile the metadata carried by the file holding the samples that need
 *        labelling, and only that file: the metadata of a file whose samples do not need
 *        labelling is not an answer here, and taking it would both override the right
 *        source and make "this file carries no metadata" indistinguishable from "it
 *        carries metadata about other samples"
 * @param needLabels the sample names that have to come out labelled, i.e. the reference's
 * @param needDesc what those samples are, for the report and the refusal, e.g. "--ref"
 * @param fileKind that file's kind as the loader reported it, "PMO" or "allele table", so
 *        a refusal can say whether the file could have carried metadata at all
 * @param out where to report what labelled what
 */
[[nodiscard]] geoassign::SampleMeta resolveSampleMeta(
		const bfs::path & sampleMetaFnp, const geoassign::SampleMeta & fromFile,
		const std::vector<std::string> & needLabels, const std::string & needDesc,
		const std::string & fileKind, std::ostream & out);

/**@brief The --sampleMeta option, spelled the same way by every one of these commands
 *
 * @param required true only where no input file can ever carry the metadata
 */
void setSampleMetaOption(seqSetUp & setUp, bfs::path & sampleMetaFnp, bool required);

}  // namespace geoassigncli

class GeoAssignRunner : public njh::progutils::ProgramRunner {
public:
	GeoAssignRunner();

	/**@brief The pipeline: reference plus test in, per-level assignments out*/
	static int geoAssign(const njh::progutils::CmdArgs & inputCommands);

	/**@brief Reference allele frequencies and coverage, for checking a reference*/
	static int geoAssignRefFreqs(const njh::progutils::CmdArgs & inputCommands);

	/**@brief Cross-validate a reference against itself, grouped splits included*/
	static int geoAssignCrossValidate(const njh::progutils::CmdArgs & inputCommands);

	/**@brief Plan place-and-year populations from a reference*/
	static int geoAssignPlanYearBins(const njh::progutils::CmdArgs & inputCommands);

	/**@brief Scan a dataset for infections that do not look local*/
	static int geoAssignImportScan(const njh::progutils::CmdArgs & inputCommands);

	/**@brief Flag outliers within a population with no reference, then optionally attribute*/
	static int geoAssignFlagOutliers(const njh::progutils::CmdArgs & inputCommands);

	/**@brief Rank loci by how well they separate populations*/
	static int geoAssignRankLoci(const njh::progutils::CmdArgs & inputCommands);
};

} //  namespace njhseq
