#pragma once

//
// Created by Nicholas Hathaway on 5/8/24.
//

#include <njhcpp/progutils.h>


namespace njhseq {

class kmerSetExpRunner : public njh::progutils::ProgramRunner {
public:
	kmerSetExpRunner();

	static int getUniqueSequenceRegions(const njh::progutils::CmdArgs & inputCommands);
	static int findKmersInSets(const njh::progutils::CmdArgs & inputCommands);
	static int getKmerSetDistBetween(const njh::progutils::CmdArgs & inputCommands);

	static int findUniqKmersFromGenomeSubRegionsMultiple(const njh::progutils::CmdArgs & inputCommands);
	static int findUniqKmersBetweenSeqSetsMulti(const njh::progutils::CmdArgs & inputCommands);
	static int findKmersUniqueAndConservedToSet(const njh::progutils::CmdArgs & inputCommands);

	static int filterUniqueKmerSetForEntropy(const njh::progutils::CmdArgs & inputCommands);
	static int addToUniqKmersSet(const njh::progutils::CmdArgs & inputCommands);
	static int reportOnUniqKmersSet(const njh::progutils::CmdArgs & inputCommands);
	static int uniqKmersSetToFasta(const njh::progutils::CmdArgs & inputCommands);

	static int extractByKmerUniqueSets(const njh::progutils::CmdArgs & inputCommands);
	static int extractByCountingUniqKmersFromSets(const njh::progutils::CmdArgs & inputCommands);

	static int countingUniqKmersFromSetsPerRead(const njh::progutils::CmdArgs & inputCommands);
	static int countingUniqKmersFromSetsBestSet(const njh::progutils::CmdArgs & inputCommands);
	static int countingUniqKmersFromSetsInUnmappedAlns(const njh::progutils::CmdArgs & inputCommands);
	static int countingUniqKmersFromSetsInUnmappedAlnsBestSet(const njh::progutils::CmdArgs & inputCommands);
	static int countingUniqKmersFromSetsInRegionsAlnsBestSet(const njh::progutils::CmdArgs & inputCommands);
	static int countingUniqKmersFromSets(const njh::progutils::CmdArgs & inputCommands);

	static int getBasicKmerSetCountInfo(const njh::progutils::CmdArgs & inputCommands);

	static int writeSortedKmers(const njh::progutils::CmdArgs & inputCommands);
	static int buildSpeciesKmerDb(const njh::progutils::CmdArgs & inputCommands);
	static int speciesKeepRegions(const njh::progutils::CmdArgs & inputCommands);
	static int subsetSpeciesKmerDb(const njh::progutils::CmdArgs & inputCommands);
	static int writeSpeciesKmerTables(const njh::progutils::CmdArgs & inputCommands);
	static int speciesAssignmentMatrix(const njh::progutils::CmdArgs & inputCommands);
	static int speciesScreenCall(const njh::progutils::CmdArgs & inputCommands);
	static int bamSpeciesScreenExtract(const njh::progutils::CmdArgs & inputCommands);
	static int createMinimallyNonRedundantDownSampledSet(const njh::progutils::CmdArgs & inputCommands);


	static int createKmerPresenceMatrixFromSets(const njh::progutils::CmdArgs & inputCommands);

	static int getUniqueKmersFromRandomSubsamples(const njh::progutils::CmdArgs & inputCommands);

	static int estimateKmerSubSamples(const njh::progutils::CmdArgs & inputCommands);
  static int rarifySequencesSubSamples(const njh::progutils::CmdArgs & inputCommands);


};



} // namespace njhseq

