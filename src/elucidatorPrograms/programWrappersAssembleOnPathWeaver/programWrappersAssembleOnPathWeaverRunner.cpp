/*
 * programWrappersAssembleOnPathWeaverRunner.cpp
 *
 *  Created on: Sep 8, 2021
 *      Author: nick
 */


#include "elucidator/objects/seqContainers.h"
#include "elucidator/objects/BioDataObject.h"
#include "elucidator/seqToolsUtils/seqToolsUtils.hpp"


#include <njhseq/objects/seqObjects/seqKmers.h>
#include <njhseq/system.h>
#include <PathWeaver/objects/bam/RegionInvestigatorInBam.hpp>
#include <utility>

#include "programWrappersAssembleOnPathWeaverRunner.hpp"
#include "otherAssemblersUtils.hpp"

namespace njhseq {

programWrappersAssembleOnPathWeaverRunner::programWrappersAssembleOnPathWeaverRunner()
    : njh::progutils::ProgramRunner(
          {

					 addFunc("runSpadesOnPathWeaverRegions", runSpadesOnPathWeaverRegions, false),
					 addFunc("runUnicyclerOnPathWeaverRegions", runUnicyclerOnPathWeaverRegions, false),
					 addFunc("runMegahitOnPathWeaverRegions", runMegahitOnPathWeaverRegions, false),
					 addFunc("runPRICEOnPathWeaverRegions", runPRICEOnPathWeaverRegions, false),
					 addFunc("runSavageOnPathWeaverRegions", runSavageOnPathWeaverRegions, false),
					 addFunc("runPolyteOnPathWeaverRegions", runPolyteOnPathWeaverRegions, false),

					 addFunc("runVelvetOptimizerAndMetaVelvetOnPathWeaverRegions", runVelvetOptimizerAndMetaVelvetOnPathWeaverRegions, false),
					 addFunc("runTrinityOnPathWeaverRegions", runTrinityOnPathWeaverRegions, false),
					 addFunc("runIDBAUDOnPathWeaverRegions", runIDBAUDOnPathWeaverRegions, false),
					 addFunc("runRayOnPathWeaverRegions", runRayOnPathWeaverRegions, false),
					 addFunc("runMIRAOnPathWeaverRegions", runMIRAOnPathWeaverRegions, false),
					 addFunc("runFermiLiteOnPathWeaverRegions", runFermiLiteOnPathWeaverRegions, false),
					 addFunc("runMHM2OnPathWeaverRegions", runMHM2OnPathWeaverRegions, false),
					 addFunc("runSkesaOnPathWeaverRegions", runSkesaOnPathWeaverRegions, false),
					 addFunc("runSauteOnPathWeaverRegions", runSauteOnPathWeaverRegions, false),
					 addFunc("runHaploflowOnPathWeaverRegions", runHaploflowOnPathWeaverRegions, false),
					 addFunc("runCliqueSNVOnPathWeaverRegions", runCliqueSNVOnPathWeaverRegions, false),
					 addFunc("runPenguinOnPathWeaverRegions", runPenguinOnPathWeaverRegions, false),

					 addFunc("runSpadesOnPathWeaverRegionsAndUnmapped", runSpadesOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runUnicyclerOnPathWeaverRegionsAndUnmapped", runUnicyclerOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runMegahitOnPathWeaverRegionsAndUnmapped", runMegahitOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runPRICEOnPathWeaverRegionsAndUnmapped", runPRICEOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runSavageOnPathWeaverRegionsAndUnmapped", runSavageOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runPolyteOnPathWeaverRegionsAndUnmapped", runPolyteOnPathWeaverRegionsAndUnmapped, false),

					 addFunc("runVelvetOptimizerAndMetaVelvetOnPathWeaverRegionsAndUnmapped", runVelvetOptimizerAndMetaVelvetOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runTrinityOnPathWeaverRegionsAndUnmapped", runTrinityOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runIDBAUDOnPathWeaverRegionsAndUnmapped", runIDBAUDOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runRayOnPathWeaverRegionsAndUnmapped", runRayOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runMIRAOnPathWeaverRegionsAndUnmapped", runMIRAOnPathWeaverRegionsAndUnmapped, false),
					 addFunc("runFermiLiteOnPathWeaverRegionsAndUnmapped", runFermiLiteOnPathWeaverRegionsAndUnmapped, false),






          	addFunc("runUnicyclerOnUniqueKmerExtraction", runUnicyclerOnUniqueKmerExtraction, false),
						addFunc("runSpadesOnUniqueKmerExtraction", runSpadesOnUniqueKmerExtraction, false),
          	addFunc("runMegahitOnUniqueKmerExtraction", runMegahitOnUniqueKmerExtraction, false),
          	addFunc("runSavageOnUniqueKmerExtraction", runSavageOnUniqueKmerExtraction, false),
						addFunc("runPolyteOnUniqueKmerExtraction", runPolyteOnUniqueKmerExtraction, false),
						addFunc("runVelvetOptimizerAndMetaVelvetOnUniqueKmerExtraction", runVelvetOptimizerAndMetaVelvetOnUniqueKmerExtraction, false),
						addFunc("runPRICEOnUniqueKmerExtraction", runPRICEOnUniqueKmerExtraction, false),
						addFunc("runTrinityOnUniqueKmerExtraction", runTrinityOnUniqueKmerExtraction, false),
						addFunc("runRayOnUniqueKmerExtraction", runRayOnUniqueKmerExtraction, false),
						addFunc("runIDBAUDOnUniqueKmerExtraction", runIDBAUDOnUniqueKmerExtraction, false),
						addFunc("runMIRAOnUniqueKmerExtraction", runMIRAOnUniqueKmerExtraction, false),
						addFunc("runFermiLiteOnUniqueKmerExtraction", runFermiLiteOnUniqueKmerExtraction, false),
						addFunc("runMHM2OnUniqueKmerExtraction", runMHM2OnUniqueKmerExtraction, false),
						addFunc("runSkesaOnUniqueKmerExtraction", runSkesaOnUniqueKmerExtraction, false),
						addFunc("runSauteOnUniqueKmerExtraction", runSauteOnUniqueKmerExtraction, false),
						addFunc("runHaploflowOnUniqueKmerExtraction", runHaploflowOnUniqueKmerExtraction, false),
						addFunc("runCliqueSNVOnUniqueKmerExtraction", runCliqueSNVOnUniqueKmerExtraction, false),
						addFunc("runPenguinOnUniqueKmerExtraction", runPenguinOnUniqueKmerExtraction, false),


            addFunc("convertAssemblyNameMeta", convertAssemblyNameMeta, false),
           },//,
          "programWrappersAssembleOnPathWeaverRunner") {

}



int programWrappersAssembleOnPathWeaverRunner::convertAssemblyNameMeta(const njh::progutils::CmdArgs & inputCommands) {
  seqSetUp setUp(inputCommands);
  setUp.processDebug();
  setUp.processVerbose();
  setUp.processDefaultReader(seqSetUp::singleInFormatsAvailable_, true);

  setUp.finishSetUp(std::cout);
  setUp.startARunLog(setUp.pars_.directoryName_);

  SeqIO reader(setUp.pars_.ioOptions_);
  reader.openIn();
  reader.openOut();

  seqInfo seq;
  while (reader.readNextRead(seq)) {
    auto assembly_info = DefaultAssembleNameInfo(seq.name_);
    MetaDataInName meta;
    meta.addMeta("coverage", assembly_info.coverage_);
    meta.addMeta("length", assembly_info.len_);
    seq.name_.append(meta.createMetaName());
    reader.write(seq);
  }
  return 0;
}

// the run<Assembler>OnPathWeaverRegions commands are in RunAssemblersOnPathWeaverRegions.cpp

}  // namespace njhseq

