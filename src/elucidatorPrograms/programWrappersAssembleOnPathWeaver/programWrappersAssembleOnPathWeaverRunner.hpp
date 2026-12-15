#pragma once

/*
 * programWrappersAssembleOnPathWeaverRunner.hpp
 *
 *  Created on: Sep 8, 2021
 *      Author: nick
 */


#include <njhcpp/progutils.h>
#include <njhseq/common.h>
#include <njhseq/programUtils/seqSetUp.hpp>

namespace njhseq {


class programWrappersAssembleOnPathWeaverRunner : public njh::progutils::ProgramRunner {
 public:
	programWrappersAssembleOnPathWeaverRunner();




	static int runUnicyclerOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runSpadesOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runMegahitOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runSavageOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runPolyteOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runVelvetOptimizerAndMetaVelvetOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runPRICEOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runTrinityOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runRayOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runIDBAUDOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runMIRAOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runFermiLiteOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runMHM2OnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runSkesaOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runSauteOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runHaploflowOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runCliqueSNVOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);
	static int runPenguinOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands);


	static int runUnicyclerOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runSpadesOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runMegahitOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runSavageOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runPolyteOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runVelvetOptimizerAndMetaVelvetOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runPRICEOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runTrinityOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runRayOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runIDBAUDOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runMIRAOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);
	static int runFermiLiteOnPathWeaverRegionsAndUnmapped(const njh::progutils::CmdArgs & inputCommands);










	static int runUnicyclerOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runSpadesOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runMegahitOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runSavageOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runPolyteOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runVelvetOptimizerAndMetaVelvetOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runPRICEOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runTrinityOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runRayOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runIDBAUDOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runMIRAOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runFermiLiteOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runMHM2OnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runSkesaOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runSauteOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runHaploflowOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runCliqueSNVOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);
	static int runPenguinOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands);



  static int convertAssemblyNameMeta(const njh::progutils::CmdArgs & inputCommands);

};



}  // namespace njhseq






