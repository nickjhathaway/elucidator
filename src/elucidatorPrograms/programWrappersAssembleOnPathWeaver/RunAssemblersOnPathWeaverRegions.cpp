/*
 * RunAssemblersOnPathWeaverRegions.cpp
 *
 * The run<Assembler>OnPathWeaverRegions commands. Each assembler is an OtherAssemblerAdapter that only knows how to
 * run its program on one region's reads and where its contigs and coverage are; everything else (taking the reads
 * from the BAM, trimming, counting, writing the final tables, cleaning up) is done the same way for every assembler
 * by runOtherAssemblerOnRegions() in otherAssemblersRegionDriver.cpp.
 *
 * The reads every assembler gets are the region's raw reads from the sample's BAM: duplicates kept, as sequenced
 * (mates not flipped into one orientation), and no strand-bias correction, so the comparison to PathWeaver is with
 * the fastqs the assemblers would normally be given.
 */

#include "programWrappersAssembleOnPathWeaverRunner.hpp"
#include "otherAssemblersRegionDriver.hpp"
#include "otherAssemblersUtils.hpp"

namespace njhseq {

namespace {

/**@brief the file name to give a program that's run from inside the region's working directory */
std::string fname(const bfs::path & fnp){
	return fnp.filename().string();
}

std::string logName(const std::string & program){
	return njh::pasteAsStr(program, "RunLog_", njh::getCurrentDate(), ".txt");
}

void requirePairs(const AssemblerRegionInput & input, const std::string & program){
	if(!input.reads_.hasPairs()){
		std::stringstream ss;
		ss << program << " needs paired reads, region " << input.regionUid_ << " has only " << input.reads_.singles_ << " unpaired reads" << "\n";
		throw std::runtime_error{ss.str()};
	}
}

/**@brief write the run output to a json in the program's output directory, for debugging with --keepTemporaryFiles */
void logRunOutput(const njh::sys::RunOutput & runOutput, const bfs::path & dir, const std::string & program){
	if(bfs::exists(dir)){
		OutputStream out(njh::files::make_path(dir, program + "RunOutput.json"));
		out << njh::json::toJson(runOutput) << std::endl;
	}
}

std::vector<double> coverageFromNames(const std::vector<seqInfo> & contigs, const std::function<double(const std::string &)> & parse){
	std::vector<double> ret;
	ret.reserve(contigs.size());
	for(const auto & contig : contigs){
		ret.emplace_back(parse(contig.name_));
	}
	return ret;
}

/**@brief MEGAHIT, contigs are final.contigs.fa with headers like "k99_0 flag=1 multi=94.5593 len=1027" (multi is the coverage) */
class MegahitAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	std::string extraOptions_;
	bfs::path outDir_{"megahitOut"};

	[[nodiscard]] std::string name() const override { return "megahit"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--megahitNumThreads", "megahit Num Threads");
		setUp.setOption(extraOptions_, "--extraMegahitOptions", "extra Megahit Options");
		setUp.setOption(outDir_, "--megahitOutDir", "megahit Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("megahit");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && megahit ";
		if(input.reads_.hasPairs()){
			cmd << " -1 " << fname(input.reads_.pairedR1_) << " -2 " << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			cmd << " -r " << fname(input.reads_.singlesFnp_);
		}
		auto log = logName("megahit");
		cmd << " -t " << numThreads_ << " " << extraOptions_ << " -o " << outDir_ << " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		logRunOutput(runOutput, fullOutDir, "megahit");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, "final.contigs.fa"));
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			return DefaultAssembleNameInfo(name, true).coverage_;
		});
		return {ret};
	}
};

/**@brief SPAdes, metaSPAdes (--runMeta) and rnaSPAdes (--extraSpadesOptions=--rna), headers like NODE_1_length_300_cov_25.3 */
class SpadesAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	std::string extraOptions_;
	bool runMeta_{false};
	bfs::path outDir_{"spadesOut"};

	[[nodiscard]] std::string name() const override { return "spades"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--spadesNumThreads", "spades Num Threads");
		setUp.setOption(extraOptions_, "--extraSpadesOptions", "extra Spades Options, e.g. --extraSpadesOptions=\"--rna\" for rnaSPAdes");
		setUp.setOption(runMeta_, "--runMeta", "Run metaSPAdes (metaspades.py), which takes only one paired library so unpaired reads aren't given to it");
		if(runMeta_){
			outDir_ = "metaspadesOut";
		}
		setUp.setOption(outDir_, "--spadesOutDir", "spades Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow(runMeta_ ? "metaspades.py" : "spades.py");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && " << (runMeta_ ? "metaspades.py" : "spades.py");
		if(runMeta_){
			requirePairs(input, "metaspades.py");
		}
		if(input.reads_.hasPairs()){
			cmd << " -1 " << fname(input.reads_.pairedR1_) << " -2 " << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles() && !runMeta_){
			cmd << " -s " << fname(input.reads_.singlesFnp_);
		}
		auto log = logName("spades");
		cmd << " -t " << numThreads_ << " " << extraOptions_ << " -o " << outDir_ << " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		logRunOutput(runOutput, fullOutDir, "spades");
		auto contigsFnp = njh::files::make_path(fullOutDir, "contigs.fasta");
		if(njh::strToLowerRet(extraOptions_).find("--rna") != std::string::npos) {
			contigsFnp = njh::files::make_path(fullOutDir, "transcripts.fasta");
		}
		AssembledContigs ret;
		ret.contigs_ = readContigs(contigsFnp);
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			return DefaultAssembleNameInfo(name).coverage_;
		});
		return {ret};
	}
};

/**@brief Unicycler, headers like "1 length=300 depth=1.00x" */
class UnicyclerAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	std::string extraOptions_;
	bfs::path outDir_{"unicyclerOut"};

	[[nodiscard]] std::string name() const override { return "unicycler"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--unicyclerNumThreads", "unicycler Num Threads");
		setUp.setOption(extraOptions_, "--extraUnicyclerOptions", "extra Unicycler Options (Unicycler before 0.5 ran Pilon by default, give --extraUnicyclerOptions=\"--no_pilon\" for those)");
		setUp.setOption(outDir_, "--unicyclerOutDir", "unicycler Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("unicycler");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream rawCmd;
		rawCmd << "cd " << input.workDir_ << " && unicycler ";
		if(input.reads_.hasPairs()){
			rawCmd << " -1 " << fname(input.reads_.pairedR1_) << " -2 " << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			rawCmd << " -s " << fname(input.reads_.singlesFnp_);
		}
		rawCmd << " -t " << numThreads_ << " " << extraOptions_ << " -o " << outDir_ << " ";
		//Unicycler's defaults are for whole genomes, scale its minimum sizes down for short regions
		if(input.minRegionLen_ < 1000){
			auto minComponentSize = static_cast<uint32_t>(std::max(input.minRegionLen_ * .10, 1.0));
			rawCmd << " --min_fasta_length " << minComponentSize << " --min_component_size " << minComponentSize << " --min_dead_end_size " << minComponentSize << " ";
		}
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		auto log = logName("unicycler");
		auto runOutput = runAssemblerCmdThrow(rawCmd.str() + " > " + log + " 2>&1", njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		logRunOutput(runOutput, fullOutDir, "unicycler");
		std::regex unicyclerNamePat{R"(^(\d+) length=(\d+) depth=([0-9.]+)x.*)"};
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, "assembly.fasta"));
		ret.coverage_ = coverageFromNames(ret.contigs_, [&unicyclerNamePat](const std::string & name){
			return DefaultAssembleNameInfo(name, unicyclerNamePat).coverage_;
		});
		return {ret};
	}
};

/**@brief fermi-lite (fml-asm), all reads given as one single end fastq, contigs are a fastq on stdout
 *
 * A region where every read is shorter than fml-asm's min overlap length (-l, default 33) is failed without running
 * fml-asm: such reads can't overlap so there's nothing to assemble, and with more than one thread fml-asm hangs on
 * them forever, asleep (seen on 2 x 32bp reads, PfSMARRTer Pf3D7_13_v3-2545091-2545258 in 2S1-2C5-xxx10).
 */
class FermiLiteAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	std::string extraOptions_;

	/**@brief fml-asm's min overlap length, -l in --extraFermiLiteOptions (as "-l 40" or "-l40") or its default of 33 */
	[[nodiscard]] uint32_t minOverlap() const {
		uint32_t ret = 33;
		auto toks = tokenizeString(extraOptions_, "whitespace");
		for(uint32_t pos = 0; pos < toks.size(); ++pos){
			std::string val;
			if("-l" == toks[pos] && pos + 1 < toks.size()){
				val = toks[pos + 1];
			}else if(njh::beginsWith(toks[pos], "-l") && toks[pos].size() > 2){
				val = toks[pos].substr(2);
			}
			if(!val.empty() && std::all_of(val.begin(), val.end(), ::isdigit)){
				ret = njh::StrToNumConverter::stoToNum<uint32_t>(val);
			}
		}
		return ret;
	}

	[[nodiscard]] std::string name() const override { return "FermiLite"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--fermiLiteNumThreads", "fermiLite Num Threads");
		setUp.setOption(extraOptions_, "--extraFermiLiteOptions", "extra FermiLite Options");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("fml-asm");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::vector<bfs::path> files;
		if(input.reads_.hasPairs()){
			files.emplace_back(input.reads_.pairedR1_);
			files.emplace_back(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			files.emplace_back(input.reads_.singlesFnp_);
		}
		auto inputFnp = njh::files::make_path(input.workDir_, "fermiLiteInput.fastq");
		concatenateFiles(files, OutOptions(inputFnp));
		{
			const uint32_t minOverlapLen = minOverlap();
			size_t longestRead = 0;
			SeqInput reader(SeqIOOptions::genFastqIn(inputFnp));
			reader.openIn();
			seqInfo seq;
			while(reader.readNextRead(seq)){
				longestRead = std::max(longestRead, len(seq));
			}
			if(longestRead < minOverlapLen){
				AssembledContigs ret;
				ret.error_ = njh::pasteAsStr("every read is shorter than fml-asm's min overlap length (-l ", minOverlapLen,
						"), longest is ", longestRead, "bp, so nothing to assemble; fml-asm wasn't run (it hangs on these)");
				return {ret};
			}
		}
		auto log = logName("fermiLite");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && fml-asm -t " << numThreads_ << " " << extraOptions_
				<< " " << fname(inputFnp) << " > fermiLiteOutput.fastq 2> " << log;
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		logRunOutput(runOutput, input.workDir_, "fermiLite");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(input.workDir_, "fermiLiteOutput.fastq"));
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			return FermiLiteNameParse(name).coverage_;
		});
		return {ret};
	}
};

/**@brief Ray, needs pairs, coverage is the mode k-mer coverage from BiologicalAbundances/_DeNovoAssembly/Contigs.tsv
 *
 * The old wrapper used PathWeaver's chosen k-mer length for each region; now Ray uses its own default unless --RayKmerLength is given.
 */
class RayAdapter : public OtherAssemblerAdapter {
public:
	uint32_t kmerLength_{0};
	std::string extraOptions_;
	bfs::path outDir_{"RayOut"};

	[[nodiscard]] std::string name() const override { return "Ray"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(kmerLength_, "--RayKmerLength", "Ray Kmer Length, 0 to use Ray's default");
		setUp.setOption(extraOptions_, "--extraRayOptions", "extra Ray Options");
		setUp.setOption(outDir_, "--RayOutDir", "Ray Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("Ray");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		requirePairs(input, "Ray");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && Ray ";
		if(kmerLength_ > 0){
			cmd << " -k " << kmerLength_;
		}
		cmd << " -p " << fname(input.reads_.pairedR1_) << " " << fname(input.reads_.pairedR2_);
		if(input.reads_.hasSingles()){
			cmd << " -s " << fname(input.reads_.singlesFnp_);
		}
		auto log = logName("Ray");
		cmd << " " << extraOptions_ << " -o " << outDir_ << " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		logRunOutput(runOutput, fullOutDir, "Ray");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, "Contigs.fasta"), false);
		auto coverageInfo = njh::files::make_path(fullOutDir, "BiologicalAbundances/_DeNovoAssembly/Contigs.tsv");
		if(bfs::exists(coverageInfo)){
			std::unordered_map<std::string, double> kmerCoverage;
			table covTab(coverageInfo, "\t", true);
			for(const auto & row : covTab){
				kmerCoverage[row[covTab.getColPos("#Contig name")]] = njh::StrToNumConverter::stoToNum<double>(row[covTab.getColPos("Mode k-mer coverage depth")]);
			}
			for(const auto & contig : ret.contigs_){
				ret.coverage_.emplace_back(njh::in(contig.name_, kmerCoverage) ? kmerCoverage[contig.name_] : 0.0);
			}
		}
		return {ret};
	}
};

/**@brief IDBA-UD, needs pairs (merged into one fasta with fq2fa), gives no coverage */
class IDBAUDAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	std::string extraOptions_;
	bfs::path outDir_{"IDBAUDOut"};

	[[nodiscard]] std::string name() const override { return "IDBAUD"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--IDBAUDNumThreads", "IDBAUD Num Threads");
		setUp.setOption(extraOptions_, "--extraIDBAUDOptions", "extra IDBAUD Options");
		setUp.setOption(outDir_, "--IDBAUDOutDir", "IDBAUD Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("fq2fa");
		njh::sys::requireExternalProgramThrow("idba_ud");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		requirePairs(input, "idba_ud");
		auto log = logName("IDBAUD");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_
				<< " && fq2fa --merge " << fname(input.reads_.pairedR1_) << " " << fname(input.reads_.pairedR2_) << " idbaInput.fasta"
				<< " && idba_ud -r idbaInput.fasta --num_threads " << numThreads_ << " " << extraOptions_ << " -o " << outDir_
				<< " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		logRunOutput(runOutput, fullOutDir, "IDBAUD");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, "contig.fa"), false);
		return {ret};
	}
};

/**@brief Trinity, pairs or (if there are none) the unpaired reads, gives no coverage */
class TrinityAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	uint32_t maxMemory_{10};
	std::string extraOptions_;
	bfs::path outDir_{"TrinityOut"};

	[[nodiscard]] std::string name() const override { return "Trinity"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(maxMemory_, "--TrinityMaxMemory", "Trinity Max Memory (in gigabytes)");
		setUp.setOption(numThreads_, "--TrinityNumThreads", "Trinity Num Threads");
		setUp.setOption(extraOptions_, "--extraTrinityOptions", "extra Trinity Options");
		setUp.setOption(outDir_, "--TrinityOutDir", "Trinity Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("Trinity");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && Trinity ";
		if(input.reads_.hasPairs()){
			cmd << " --left " << fname(input.reads_.pairedR1_) << " --right " << fname(input.reads_.pairedR2_);
		}else{
			cmd << " --single " << fname(input.reads_.singlesFnp_);
		}
		auto log = logName("Trinity");
		//Trinity refuses a --min_contig_length below 100
		cmd << " --seqType fq --CPU " << numThreads_
				<< " --max_memory " << maxMemory_ << "G"
				<< " --min_contig_length " << std::max<uint32_t>(input.minFinalLength_, 100)
				<< " " << extraOptions_
				<< " --output " << outDir_
				<< " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		logRunOutput(runOutput, fullOutDir, "Trinity");
		//newer Trinity writes <outDir>.Trinity.fasta next to the output directory
		auto contigsFnp = njh::files::make_path(fullOutDir, "Trinity.fasta");
		auto newerContigsFnp = njh::files::make_path(input.workDir_, outDir_.string() + ".Trinity.fasta");
		if(!bfs::exists(contigsFnp) && bfs::exists(newerContigsFnp)){
			contigsFnp = newerContigsFnp;
		}
		AssembledContigs ret;
		ret.contigs_ = readContigs(contigsFnp, false);
		return {ret};
	}
};

/**@brief MIRA, run from a manifest, the read count per contig (nseq= in its headers) is used directly as the contig's count */
class MIRAAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	uint32_t attempts_{3};
	std::string extraOptions_;
	bfs::path outDir_{"MIRAOut"};

	[[nodiscard]] std::string name() const override { return "MIRA"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(attempts_, "--miraAttempts", "times to re-run MIRA when it fails");
		setUp.setOption(numThreads_, "--MIRANumThreads", "MIRA Num Threads");
		setUp.setOption(extraOptions_, "--extraMIRAOptions", "extra MIRA Options, added to the manifest's parameters line");
		setUp.setOption(outDir_, "--MIRAOutDir", "MIRA project name, its output is <name>_assembly in each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("mira");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		const auto project = outDir_.filename().string();
		{
			OutputStream manifest(njh::files::make_path(input.workDir_, "mira_manifest.txt"));
			manifest << "project = " << project << std::endl;
			manifest << "job = genome,denovo,accurate" << std::endl;
			manifest << "parameters = -CO:force_nonIUPACconsensus_perseqtype=yes -GENERAL:number_of_threads=" << numThreads_
							 << " " << extraOptions_
							 << " COMMON_SETTINGS -NW:cmrnl=no -NW:cac=warn -NW:csrn=no -NW:cdrn=no" << std::endl;
			if(input.reads_.hasPairs()){
				//MIRA pairs the reads by a /1 /2 at the end of their names
				for(const auto & mate : std::vector<std::pair<bfs::path, std::string>>{{input.reads_.pairedR1_, "/1"}, {input.reads_.pairedR2_, "/2"}}){
					SeqInput reader(SeqIOOptions::genFastqIn(mate.first));
					reader.openIn();
					SeqOutput writer(SeqIOOptions::genFastqOut(njh::files::make_path(input.workDir_, "mira_" + fname(mate.first))));
					writer.openOut();
					seqInfo seq;
					while(reader.readNextRead(seq)){
						seq.name_.append(mate.second);
						writer.write(seq);
					}
					writer.closeOut();
				}
				manifest << "readgroup = " << input.sample_ << "--" << input.regionUid_ << std::endl;
				manifest << "autopairing" << std::endl;
				manifest << "data = mira_" << fname(input.reads_.pairedR1_) << " mira_" << fname(input.reads_.pairedR2_) << std::endl;
				manifest << "technology = solexa" << std::endl;
				manifest << "template_size = 50 1000 autorefine" << std::endl;
				manifest << "segment_placement = ---> <---" << std::endl;
			}
			if(input.reads_.hasSingles()){
				manifest << "readgroup = " << input.sample_ << "--" << input.regionUid_ << "-single" << std::endl;
				manifest << "data = " << fname(input.reads_.singlesFnp_) << std::endl;
				manifest << "technology = solexa" << std::endl;
			}
		}
		auto log = logName("MIRA");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && mira mira_manifest.txt >> " << log << " 2>&1";
		auto runOutput = njh::sys::run({cmd.str()});
		uint32_t attempt = 1;
		while(!runOutput.success_ && attempt <= attempts_){
			runOutput = njh::sys::run({cmd.str()});
			++attempt;
		}
		if(!runOutput.success_){
			runAssemblerCmdThrow("false", njh::files::make_path(input.workDir_, log), njh::pasteAsStr(__PRETTY_FUNCTION__, ", mira failed ", attempt, " times"));
		}
		auto fullOutDir = njh::files::make_path(input.workDir_, project + "_assembly");
		logRunOutput(runOutput, fullOutDir, "MIRA");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, project + "_d_results", project + "_out.unpadded.fasta"));
		for(const auto & contig : ret.contigs_){
			MIRAAssembleNameInfo info(contig.name_);
			ret.coverage_.emplace_back(info.coverage_);
			ret.readCounts_.emplace_back(info.seqNumber_);
		}
		return {ret};
	}
};

/**@brief SAVAGE (from HaploConduct), gives no coverage, pairs given with --revcomp */
class SavageAdapter : public OtherAssemblerAdapter {
public:
	bfs::path haploconductPath_{"haploconduct"};
	uint32_t numThreads_{1};
	std::string extraOptions_;
	bfs::path outDir_{"savageOut"};
	uint32_t split_{0};

	[[nodiscard]] std::string name() const override { return "savage"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(haploconductPath_, "--haploconductPath", "haploconduct to run, a name in PATH or a path to it (its conda environment needs to be active)");
		setUp.setOption(numThreads_, "--savageNumThreads", "savage Num Threads");
		setUp.setOption(split_, "--savageSplit", "savage --split, 0 (default) to split into patches of about 750x coverage (SAVAGE: 500 < coverage/split < 1000)");
		setUp.setOption(extraOptions_, "--extraSavageOptions", "extra Savage Options");
		setUp.setOption(outDir_, "--savageOutDir", "savage Out Directory name, relative to each region's working directory");
		if(std::string::npos != haploconductPath_.string().find('/')){
			haploconductPath_ = njh::files::normalize(haploconductPath_);
		}
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow(haploconductPath_.string());
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && " << haploconductPath_.string() << " savage ";
		if(input.reads_.hasPairs()){
			cmd << " -p1 " << fname(input.reads_.pairedR1_) << " -p2 " << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			cmd << " -s " << fname(input.reads_.singlesFnp_);
		}
		//the pairs are forward-reverse, --revcomp reverse complements the -p2 reads
		if(input.reads_.hasPairs()){
			cmd << " --revcomp ";
		}
		//by default, split so each patch has about 750x coverage
		uint32_t split = split_;
		if(0 == split){
			split = std::max<uint32_t>(1, static_cast<uint32_t>(std::round(input.reads_.perBaseCoverage_ * input.reads_.subSampleFrac_ / 750.0)));
		}
		auto log = logName("savage");
		cmd << " -t " << numThreads_ << " --split " << split << " " << extraOptions_ << " -o " << outDir_ << " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		logRunOutput(runOutput, fullOutDir, "savage");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, "contigs_stage_c.fasta"));
		return {ret};
	}
};

/**@brief POLYTE (from HaploConduct), gives no coverage
 *
 * --hap_cov is the expected coverage per haplotype. The old wrapper set it to PathWeaver's coverage divided by the
 * number of haplotypes PathWeaver found, which gave POLYTE PathWeaver's answer; now it's the region's coverage
 * (as if there were one haplotype) unless --polyteHapCov is given.
 */
class PolyteAdapter : public OtherAssemblerAdapter {
public:
	bfs::path haploconductPath_{"haploconduct"};
	uint32_t numThreads_{1};
	double hapCov_{0};
	std::string extraOptions_;

	[[nodiscard]] std::string name() const override { return "polyte"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(haploconductPath_, "--haploconductPath", "haploconduct to run, a name in PATH or a path to it (its conda environment needs to be active)");
		setUp.setOption(numThreads_, "--polyteNumThreads", "polyte Num Threads");
		setUp.setOption(hapCov_, "--polyteHapCov", "polyte --hap_cov, the expected coverage per haplotype, 0 to use the region's per base coverage");
		setUp.setOption(extraOptions_, "--extraSavageOptions,--extraPolyteOptions", "extra polyte Options");
		if(std::string::npos != haploconductPath_.string().find('/')){
			haploconductPath_ = njh::files::normalize(haploconductPath_);
		}
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow(haploconductPath_.string());
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && " << haploconductPath_.string() << " polyte ";
		if(input.reads_.hasPairs()){
			cmd << " -p1 " << fname(input.reads_.pairedR1_) << " -p2 " << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			cmd << " -s " << fname(input.reads_.singlesFnp_);
		}
		const double hapCov = hapCov_ > 0 ? hapCov_ : input.reads_.perBaseCoverage_ * input.reads_.subSampleFrac_;
		auto log = logName("polyte");
		cmd << " -t " << numThreads_
				<< " --hap_cov " << hapCov;
		if(input.reads_.insertSizeMedian_ > 0){
			cmd << " --insert_size " << input.reads_.insertSizeMedian_ << " --stddev " << input.reads_.insertSizeSD_;
		}
		cmd << " " << extraOptions_ << " > " << log << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		logRunOutput(runOutput, input.workDir_, "polyte");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(input.workDir_, "contigs.fasta"));
		return {ret};
	}
};

/**@brief PRICE (PriceTI), needs pairs, uses the region's median insert size, gives no coverage */
class PRICEAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	uint32_t numberOfCycles_{10};
	std::string extraOptions_;
	bfs::path outDir_{"price_output"};

	[[nodiscard]] std::string name() const override { return "PRICE"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--PRICENumThreads", "PRICE Num Threads");
		setUp.setOption(numberOfCycles_, "--PRICENumberOfCycles", "PRICE number of cycles (-nc)");
		setUp.setOption(extraOptions_, "--extraPRICEOptions", "extra PRICE Options");
		setUp.setOption(outDir_, "--PRICEOutDir", "PRICE Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("PriceTI");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		requirePairs(input, "PriceTI");
		if(0 == input.reads_.insertSizeMedian_){
			throw std::runtime_error{"PriceTI needs an insert size, but none of region " + input.regionUid_ + "'s pairs map facing each other"};
		}
		auto fullOutDir = njh::files::make_path(input.workDir_, outDir_);
		njh::files::makeDirP(njh::files::MkdirPar{fullOutDir});
		auto log = njh::files::make_path(outDir_, logName("PRICE"));
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && PriceTI ";
		if(numThreads_ > 1){
			cmd << " -a " << numThreads_;
		}
		//-dbmax is set to the longest paired read
		uint64_t maxPairedReadLen = 0;
		for(const auto & fnp : {input.reads_.pairedR1_, input.reads_.pairedR2_}){
			for(const auto & read : readContigs(fnp, false)){
				maxPairedReadLen = std::max<uint64_t>(maxPairedReadLen, len(read));
			}
		}
		//the amplicon size is the region's median insert size
		cmd << " -fpp " << fname(input.reads_.pairedR1_) << " " << fname(input.reads_.pairedR2_) << " " << input.reads_.insertSizeMedian_ << " 95 "
				<< " -nc " << numberOfCycles_;
		if(maxPairedReadLen > 0){
			cmd << " -dbmax " << maxPairedReadLen;
		}
		if(input.reads_.hasSingles()){
			cmd << " -icf " << fname(input.reads_.singlesFnp_) << " 2 1 1 ";
		}else{
			cmd << " -picf 400 " << fname(input.reads_.pairedR1_) << " 1 1 1 -picf 400 " << fname(input.reads_.pairedR2_) << " 1 1 1 ";
		}
		cmd << " " << extraOptions_ << " -o " << outDir_.string() << "/price_out.fasta > " << log.string() << " 2>&1";
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		logRunOutput(runOutput, fullOutDir, "PRICE");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, njh::pasteAsStr("price_out.cycle", numberOfCycles_, ".fasta")));
		return {ret};
	}
};

/**@brief VelvetOptimiser and then MetaVelvet on VelvetOptimiser's best parameters, two outputs
 *
 * Output 0 (Velvet) goes in --dout, output 1 (MetaVelvet) in --dout with Velvet swapped for MetaVelvet in its name.
 * Contigs are broken at runs of N and contigs below --coverageCutOff are dropped, as the old wrapper did.
 */
class VelvetAdapter : public OtherAssemblerAdapter {
public:
	uint32_t startKmer_{31};
	uint32_t endKmer_{71};
	uint32_t kmerStep_{10};
	std::string optFuncKmer_{"n50"};
	std::string optFuncCov_{"n50"};
	uint32_t numThreads_{1};
	bool breakUpAmbigousContigs_{true};
	double coverageCutOff_{2.0};
	std::string extraOptions_;
	bfs::path outDir_{"VelvetOptimiserOutDir"};
	std::string velvetOptimiserCmd_{"velvetoptimiser"};

	[[nodiscard]] std::string name() const override { return "Velvet"; }
	[[nodiscard]] VecStr outputNames() const override { return VecStr{"Velvet", "MetaVelvet"}; }
	[[nodiscard]] bfs::path outputDirectory(uint32_t outputIndex, const bfs::path & mainDirectory) const override {
		return 0 == outputIndex ? mainDirectory : metaVelvetDirFromVelvetDir(mainDirectory);
	}
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(velvetOptimiserCmd_, "--velvet_optimiser_cmd", "velvet optimiser cmd, e.g velvetoptimiser, VelvetOptimiser.pl");
		setUp.setOption(startKmer_, "--velvetStartKmer", "velvet Start Kmer Size");
		setUp.setOption(endKmer_, "--velvetEndKmer", "velvet End Kmer");
		setUp.setOption(kmerStep_, "--velvetKmerStep", "velvet Kmer Step");
		setUp.setOption(optFuncKmer_, "--optFuncKmer", "optimizer Func Kmer");
		setUp.setOption(optFuncCov_, "--optFuncCov", "optimizer Func Coverage");
		bool doNotBreakUpAmbigousContigs = false;
		setUp.setOption(doNotBreakUpAmbigousContigs, "--doBreakUpAmbigousContigs", "Do not Break Up Ambigous Contigs at Ns");
		breakUpAmbigousContigs_ = !doNotBreakUpAmbigousContigs;
		setUp.setOption(coverageCutOff_, "--coverageCutOff", "Contigs with a coverage below this are dropped");
		setUp.setOption(numThreads_, "--velvetNumOfThreads", "velvet Num Of Threads");
		setUp.setOption(extraOptions_, "--extraVelvetOptimiserOptions", "Extra options to give to VelvetOptimiser");
		setUp.setOption(outDir_, "--VelvetOptimiserOutDir", "VelvetOptimiser Out Directory name, relative to each region's working directory");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("meta-velvetg");
		njh::sys::requireExternalProgramThrow("velveth");
		njh::sys::requireExternalProgramThrow("velvetg");
		njh::sys::requireExternalProgramThrow(velvetOptimiserCmd_);
	}

	[[nodiscard]] AssembledContigs readVelvetContigs(const bfs::path & contigsFnp) const {
		AssembledContigs ret;
		auto contigs = readContigs(contigsFnp);
		auto coverage = coverageFromNames(contigs, [](const std::string & name){
			return DefaultAssembleNameInfo(name).coverage_;
		});
		if(breakUpAmbigousContigs_){
			auto pieces = breakUpContigsOnNs(contigs, coverage);
			ret.contigs_ = pieces.first;
			ret.coverage_ = pieces.second;
		}else{
			ret.contigs_ = contigs;
			ret.coverage_ = coverage;
		}
		ret.minCoverage_ = coverageCutOff_;
		return ret;
	}

	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		//An OpenMP build of velvet (e.g. bioconda's) starts one thread per core unless OMP_NUM_THREADS is set, and
		//VelvetOptimiser runs -t velvet jobs at once on top of that, so each job is held to OMP_NUM_THREADS=1 and -t
		//alone decides how many cores VelvetOptimiser uses. Velvet runs OMP_NUM_THREADS + 1 threads, so
		//OMP_THREAD_LIMIT must not be set to 1: velveth then hangs forever
		std::stringstream preCovCutOff;
		preCovCutOff << "cd " << input.workDir_ << " && export OMP_NUM_THREADS=1 && " << velvetOptimiserCmd_ << " -f '";
		if(input.reads_.hasPairs()){
			preCovCutOff << " -fastq -shortPaired -separate " << fname(input.reads_.pairedR1_) << " " << fname(input.reads_.pairedR2_) << " ";
		}
		if(input.reads_.hasSingles()){
			preCovCutOff << " -fastq -short " << fname(input.reads_.singlesFnp_) << " ";
		}
		preCovCutOff << "'"
				<< " -t " << numThreads_
				<< " -s " << startKmer_
				<< " -e " << endKmer_
				<< " -x " << kmerStep_
				<< " -optFuncKmer '" << optFuncKmer_ << "'"
				<< " -optFuncCov '" << optFuncCov_ << "'"
				<< " " << extraOptions_
				<< " --d " << outDir_
				<< " -o '-exp_cov auto' ";
		auto vOptFullOutputDir = njh::files::make_path(input.workDir_, outDir_);
		//VelvetOptimiser runs with its own minimum coverage cut off (-m 0) and is retried with -m -1 when it fails
		auto log = logName("VelvetOptimzer");
		auto vOptRunOutput = njh::sys::run({njh::pasteAsStr(preCovCutOff.str(), " > ", log, " 2>&1")});
		if(!vOptRunOutput.success_){
			if(bfs::exists(vOptFullOutputDir)){
				bfs::rename(vOptFullOutputDir, njh::files::prependFileBasename(vOptFullOutputDir, "failed_"));
			}
			vOptRunOutput = runAssemblerCmdThrow(njh::pasteAsStr(preCovCutOff.str(), " -m -1 > ", log, " 2>&1"), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		}
		logRunOutput(vOptRunOutput, vOptFullOutputDir, "VelvetOptimiser");

		std::vector<AssembledContigs> ret;
		ret.emplace_back(readVelvetContigs(njh::files::make_path(vOptFullOutputDir, "contigs.fa")));

		//now MetaVelvet with the velveth and velvetg parameters VelvetOptimiser picked
		AssembledContigs metaVelvet;
		try {
			auto logfiles = njh::files::gatherFiles(vOptFullOutputDir, "_Logfile.txt");
			if(1 != logfiles.size()){
				std::stringstream ss;
				ss << "couldn't determine VelvetOptimiser's log file in " << vOptFullOutputDir << ", found " << logfiles.size() << ": " << njh::conToStr(logfiles, ", ") << "\n";
				throw std::runtime_error{ss.str()};
			}
			InputStream logFileIn(InOptions(logfiles.front()));
			std::string line;
			bool encounteredFinalInfo = false;
			std::string velvethArgs;
			std::string velvetgArgs;
			while(njh::files::crossPlatGetline(logFileIn, line)){
				if(njh::beginsWith(line, "Final optimised assembly details")){
					encounteredFinalInfo = true;
				}
				if(encounteredFinalInfo && std::string::npos != line.find(':')){
					auto toks = tokenizeString(line, ":");
					if(toks.size() == 2 && "Velveth parameter string" == toks[0]){
						njh::trim(toks[1]);
						velvethArgs = toks[1];
					}
					if(toks.size() == 2 && "Velvetg parameter string" == toks[0]){
						njh::trim(toks[1]);
						velvetgArgs = njh::replaceString(toks[1], "-clean yes", "");
					}
				}
			}
			if(velvethArgs.empty() || velvetgArgs.empty()){
				throw std::runtime_error{"couldn't determine the velveth and velvetg args from " + logfiles.front().string()};
			}
			bfs::path velvetOutputDir = njh::files::make_path(outDir_, "MetaVelvetOutDir", "optimized_velvet_run");
			njh::files::makeDirP(njh::files::MkdirPar{njh::files::make_path(input.workDir_, outDir_, "MetaVelvetOutDir")});
			auto mvLog = njh::files::make_path(input.workDir_, "MetaVelvetRunLog.txt");
			//meta-velvetg gets the insert size (when there are pairs) and a maximum peak coverage of twice the region's
			//coverage (at least 500)
			const double regionCoverage = input.reads_.perBaseCoverage_ * input.reads_.subSampleFrac_;
			const double maxPeakCov = std::max(500.0, std::ceil(regionCoverage * 2));
			std::stringstream metaVelvetArgs;
			metaVelvetArgs << " -max_peak_cov " << maxPeakCov;
			if(input.reads_.hasPairs() && input.reads_.insertSizeMedian_ > 0){
				metaVelvetArgs << " -ins_length " << input.reads_.insertSizeMedian_;
			}
			std::stringstream cmd;
			cmd << "cd " << input.workDir_
					<< " && export OMP_NUM_THREADS=" << numThreads_
					<< " && velveth " << velvetOutputDir << " " << velvethArgs.substr(velvethArgs.find(' '))
					<< " && velvetg " << velvetOutputDir << " " << velvetgArgs.substr(velvetgArgs.find(' '))
					<< " && meta-velvetg " << velvetOutputDir << metaVelvetArgs.str()
					<< " > " << mvLog.filename() << " 2>&1";
			auto runOutput = runAssemblerCmdThrow(cmd.str(), mvLog, __PRETTY_FUNCTION__);
			logRunOutput(runOutput, njh::files::make_path(input.workDir_, velvetOutputDir), "MetaVelvet");
			metaVelvet = readVelvetContigs(njh::files::make_path(input.workDir_, velvetOutputDir, "meta-velvetg.contigs.fa"));
		} catch (std::exception & e) {
			metaVelvet.error_ = e.what();
		}
		ret.emplace_back(metaVelvet);
		return ret;
	}
};

/**@brief MetaHipMer2 (mhm2.py), headers like "Contig12 35.000000" (the second field is the depth) */
class MHM2Adapter : public OtherAssemblerAdapter {
public:
	MHM2RunPars pars_;
	bool includeUnpaired_{false};
	uint32_t minCtgPrintLen_{0};

	[[nodiscard]] std::string name() const override { return "MHM2"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(includeUnpaired_, "--mhm2IncludeUnpaired", "Also give MHM2 the unpaired reads (-u); off by default because MHM2 2.2.2.0 hangs on them");
		setUp.setOption(minCtgPrintLen_, "--mhm2MinCtgPrintLen", "MHM2 --min-ctg-print-len; 0 (default) uses the region's length (or --minFinalLength if longer): MHM2's own default of 500 drops amplicon contigs, "
				"and much lower lets through short low-depth fragments that can't span the region and so mark every region partial (the job megahit's own 200bp minimum does)");
		setUp.setOption(pars_.mhm2Py_, "--mhm2Py", "mhm2.py to run, a name in PATH or a path to it, needs upcxx-run in PATH");
		setUp.setOption(pars_.procs_, "--mhm2NumThreads", "number of MHM2 processes per region (mhm2.py --procs)");
		setUp.setOption(pars_.sharedHeap_, "--mhm2SharedHeap", "UPC++ shared heap per process (mhm2.py --shared-heap, e.g. 256MB or 2%), default is mhm2.py's 10% of memory");
		setUp.setOption(pars_.extraOptions_, "--extraMHM2Options", "extra MHM2 Options, e.g. --extraMHM2Options=\"-k 21,33,55 -s 0\"");
		setUp.setOption(pars_.outDir_, "--mhm2OutDir", "MHM2 Out Directory name, relative to each region's working directory");
		pars_.normalizeProgramPath();
	}
	void requirePrograms() const override {
		pars_.requirePrograms();
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		//MHM2 2.2.2.0 reads an -u file as one half of a pair with an empty mate and never finishes, so by default it only gets the pairs
		if(!includeUnpaired_){
			requirePairs(input, "MHM2 (without --mhm2IncludeUnpaired)");
		}
		//MHM2 can't read gzip and pairs reads by a /1 /2 name suffix, so the reads are re-written for it
		auto mhm2Reads = writeReadsForMHM2(input.reads_.pairedR1_, input.reads_.pairedR2_,
				includeUnpaired_ ? input.reads_.singlesFnp_ : bfs::path{}, input.workDir_);
		auto log = logName("mhm2");
		std::stringstream cmd;
		const uint32_t minCtgPrintLen = minCtgPrintLen_ > 0 ? minCtgPrintLen_ : std::max(input.minFinalLength_, input.minRegionLen_);
		cmd << "cd " << input.workDir_ << " && " << pars_.genCmd(mhm2Reads, minCtgPrintLen, log);
		auto runOutput = runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		auto fullOutDir = njh::files::make_path(input.workDir_, pars_.outDir_);
		logRunOutput(runOutput, fullOutDir, "mhm2");
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(fullOutDir, "final_assembly.fasta"));
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			return MHM2AssembleNameInfo(name).coverage_;
		});
		return {ret};
	}
};

/**@brief The minimum contig length to ask an assembler for when none was given: --minFinalLength, so contigs that only
 * partly cover a region are reported as other assemblers' are. Tools whose own default is 200-1000 would drop amplicon
 * contigs and the partial contigs of longer regions.
 */
uint32_t defaultMinContigLen(uint32_t given, const AssemblerRegionInput & input){
	return given > 0 ? given : input.minFinalLength_;
}

/**@brief SKESA (NCBI), contigs headers like "Contig_1_123.575" (the last field is the average k-mer count)
 *
 * --vector_percent is set to 1 (off) by default: SKESA drops any 19-mer found in more than 5% of the reads as adapter or
 * vector, and in one targeted region's reads most k-mers are in far more than 5% of them.
 */
class SkesaAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	uint32_t minContig_{0};
	double vectorPercent_{1};
	std::string extraOptions_;

	[[nodiscard]] std::string name() const override { return "SKESA"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--skesaNumThreads", "skesa --cores");
		setUp.setOption(minContig_, "--skesaMinContig", "skesa --min_contig; 0 (default) uses --minFinalLength, skesa's own default of 200 drops amplicon contigs");
		setUp.setOption(vectorPercent_, "--skesaVectorPercent", "skesa --vector_percent; 1 (default) turns the vector filter off, which otherwise removes most k-mers of a targeted region");
		setUp.setOption(extraOptions_, "--extraSkesaOptions", "extra skesa options");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("skesa");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && skesa ";
		if(input.reads_.hasPairs()){
			cmd << " --reads " << fname(input.reads_.pairedR1_) << "," << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			cmd << " --reads " << fname(input.reads_.singlesFnp_);
		}
		auto log = logName("skesa");
		cmd << " --cores " << numThreads_
				<< " --min_contig " << defaultMinContigLen(minContig_, input)
				<< " --vector_percent " << vectorPercent_
				<< " " << extraOptions_
				<< " --contigs_out skesaContigs.fasta > " << log << " 2>&1";
		runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		AssembledContigs ret;
		ret.contigs_ = readContigs(njh::files::make_path(input.workDir_, "skesaContigs.fasta"));
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			//a contig skesa closed into a circle is named "Contig_1_543.449_Circ [topology=circular]"
			auto toks = tokenizeString(tokenizeString(name, "whitespace").front(), "_");
			if(toks.size() > 1 && "Circ" == toks.back()){
				toks.pop_back();
			}
			return njh::StrToNumConverter::stoToNum<double>(toks.back());
		});
		return {ret};
	}
};

/**@brief SAUTE (NCBI's targeted assembler in the skesa package), run against the region's expanded reference
 *
 * Every path through SAUTE's graph is output (--all_variants), headers like "<target>:1:2:95209 3 1 6 2": the graph,
 * the variant's number, the sum of its segments' k-mer counts, then the segments it goes through. That sum is used
 * as the variant's coverage.
 */
class SauteAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	double vectorPercent_{1};
	uint32_t maxVariants_{1000};
	std::string extraOptions_;

	[[nodiscard]] std::string name() const override { return "SAUTE"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--sauteNumThreads", "saute --cores");
		setUp.setOption(vectorPercent_, "--sauteVectorPercent", "saute --vector_percent; 1 (default) turns the vector filter off, which otherwise removes most k-mers of a targeted region");
		setUp.setOption(maxVariants_, "--sauteMaxVariants", "saute --max_variants, the most variant paths written per target");
		setUp.setOption(extraOptions_, "--extraSauteOptions", "extra saute options");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("saute");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && saute ";
		if(input.reads_.hasPairs()){
			cmd << " --reads " << fname(input.reads_.pairedR1_) << "," << fname(input.reads_.pairedR2_);
		}
		if(input.reads_.hasSingles()){
			cmd << " --reads " << fname(input.reads_.singlesFnp_);
		}
		auto log = logName("saute");
		cmd << " --targets " << fname(input.expandedRefFnp_)
				<< " --cores " << numThreads_
				<< " --vector_percent " << vectorPercent_
				<< " --max_variants " << maxVariants_
				<< " " << extraOptions_
				<< " --gfa saute.gfa --all_variants sauteAllVariants.fasta > " << log << " 2>&1";
		runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);

		AssembledContigs ret;
		auto variantsFnp = njh::files::make_path(input.workDir_, "sauteAllVariants.fasta");
		if(bfs::exists(variantsFnp)){
			ret.contigs_ = readContigs(variantsFnp);
		}
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			//"<graph>:<variant>:<sum> seg seg ...", the sum is after the last colon (the graph name can hold colons)
			auto toks = tokenizeString(name, "whitespace");
			auto lastColon = toks.front().rfind(':');
			if(std::string::npos == lastColon || lastColon + 1 == toks.front().size()){
				std::stringstream ss;
				ss << "couldn't parse the SAUTE variant header " << name << "\n";
				throw std::runtime_error{ss.str()};
			}
			return njh::StrToNumConverter::stoToNum<double>(toks.front().substr(lastColon + 1));
		});
		return {ret};
	}
};

/**@brief Haploflow, contigs headers like "Contig_0_flow_87.8922_cc_0" (the flow is the strain's coverage)
 *
 * Haploflow takes one read file, so pairs and singles are given together as unpaired reads.
 */
class HaploflowAdapter : public OtherAssemblerAdapter {
public:
	uint32_t kmerLength_{41};
	uint32_t filter_{0};
	std::string extraOptions_;

	[[nodiscard]] std::string name() const override { return "Haploflow"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(kmerLength_, "--haploflowKmer", "haploflow --k, odd");
		setUp.setOption(filter_, "--haploflowFilter", "haploflow --filter (minimum contig length); 0 (default) uses the region's length (or --minFinalLength if longer): haploflow's own default of 500 drops amplicon contigs, and a lower one lets through short fragments that mark a region partial");
		setUp.setOption(extraOptions_, "--extraHaploflowOptions", "extra haploflow options, e.g. --extraHaploflowOptions=\"--strict 1\"");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("haploflow");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		VecStr readFiles;
		if(input.reads_.hasPairs()){
			readFiles.emplace_back(fname(input.reads_.pairedR1_));
			readFiles.emplace_back(fname(input.reads_.pairedR2_));
		}
		if(input.reads_.hasSingles()){
			readFiles.emplace_back(fname(input.reads_.singlesFnp_));
		}
		auto log = logName("haploflow");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && cat " << njh::conToStr(readFiles, " ") << " > haploflowReads.fastq"
				<< " && haploflow --read-file haploflowReads.fastq --out haploflowOut"
				<< " --k " << kmerLength_
				<< " --filter " << (filter_ > 0 ? filter_ : std::max(input.minFinalLength_, input.minRegionLen_))
				<< " --log haploflowLog.txt"
				<< " " << extraOptions_
				<< " > " << log << " 2>&1";
		runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		AssembledContigs ret;
		auto contigsFnp = njh::files::make_path(input.workDir_, "haploflowOut", "contigs.fa");
		if(bfs::exists(contigsFnp)){
			ret.contigs_ = readContigs(contigsFnp);
		}
		ret.coverage_ = coverageFromNames(ret.contigs_, [](const std::string & name){
			auto flowPos = name.find("_flow_");
			if(std::string::npos == flowPos){
				std::stringstream ss;
				ss << "couldn't find the flow in the Haploflow contig name " << name << "\n";
				throw std::runtime_error{ss.str()};
			}
			auto start = flowPos + 6;
			auto end = name.find('_', start);
			return njh::StrToNumConverter::stoToNum<double>(name.substr(start, std::string::npos == end ? std::string::npos : end - start));
		});
		return {ret};
	}
};

/**@brief CliqueSNV (snv-illumina), reference-based haplotype reconstruction rather than assembly
 *
 * The region's reads are aligned to its expanded reference with minimap2 (-x sr) and CliqueSNV is run on the sorted BAM.
 * Headers are like "0_fr_0.62" (the haplotype's frequency), which is turned into a read count with the region's reads.
 * Deletions come out as '-' and are removed. Haplotypes are built from cliques of at least two linked SNVs, so a
 * haplotype that differs from the consensus by a single SNV isn't reported; only the consensus is then.
 * Only the first reference sequence is used when a region UID has more than one.
 */
class CliqueSNVAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	double minFreq_{0.05};
	uint32_t minCount_{10};
	std::string cliquesnvCmd_{"cliquesnv"};
	std::string extraOptions_;

	[[nodiscard]] std::string name() const override { return "CliqueSNV"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--cliquesnvNumThreads", "CliqueSNV -threads (and minimap2 -t)");
		setUp.setOption(minFreq_, "--cliquesnvMinFreq", "CliqueSNV -tf, minimum haplotype frequency (CliqueSNV's default)");
		setUp.setOption(minCount_, "--cliquesnvMinCount", "CliqueSNV -t, minimum reads supporting a linked SNV pair (CliqueSNV's default)");
		setUp.setOption(cliquesnvCmd_, "--cliquesnvCmd", "command to run CliqueSNV, e.g. cliquesnv (bioconda) or \"java -jar clique-snv.jar\"");
		setUp.setOption(extraOptions_, "--extraCliqueSNVOptions", "extra CliqueSNV options");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("minimap2");
		njh::sys::requireExternalProgramThrow("samtools");
		njh::sys::requireExternalProgramThrow(tokenizeString(cliquesnvCmd_, "whitespace").front());
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		{
			auto refs = readContigs(input.expandedRefFnp_, false);
			SeqOutput::write(std::vector<seqInfo>{refs.front()}, SeqIOOptions::genFastaOut(njh::files::make_path(input.workDir_, "cliquesnvRef.fasta")));
		}
		auto log = logName("cliquesnv");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && (";
		bool header = true;
		if(input.reads_.hasPairs()){
			cmd << " minimap2 -a -x sr -t " << numThreads_ << " cliquesnvRef.fasta " << fname(input.reads_.pairedR1_) << " " << fname(input.reads_.pairedR2_) << " 2>> " << log << ";";
			header = false;
		}
		if(input.reads_.hasSingles()){
			cmd << " minimap2 -a -x sr -t " << numThreads_ << " cliquesnvRef.fasta " << fname(input.reads_.singlesFnp_) << " 2>> " << log << (header ? "" : " | grep -v '^@'") << ";";
		}
		cmd << " ) > cliquesnvAln.sam"
				<< " && samtools sort -o cliquesnvAln.bam cliquesnvAln.sam 2>> " << log
				<< " && samtools index cliquesnvAln.bam 2>> " << log
				<< " && " << cliquesnvCmd_ << " -m snv-illumina -in cliquesnvAln.bam -outDir cliquesnvOut"
				<< " -threads " << numThreads_
				<< " -tf " << minFreq_
				<< " -t " << minCount_
				<< " " << extraOptions_
				<< " >> " << log << " 2>&1";
		runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		AssembledContigs ret;
		auto hapsFnp = njh::files::make_path(input.workDir_, "cliquesnvOut", "cliquesnvAln.fasta");
		if(bfs::exists(hapsFnp)){
			ret.contigs_ = readContigs(hapsFnp);
		}
		for(auto & hap : ret.contigs_){
			hap.removeGaps();
			auto frPos = hap.name_.find("_fr_");
			if(std::string::npos == frPos){
				std::stringstream ss;
				ss << "couldn't find the frequency in the CliqueSNV haplotype name " << hap.name_ << "\n";
				throw std::runtime_error{ss.str()};
			}
			ret.readCounts_.emplace_back(njh::StrToNumConverter::stoToNum<double>(hap.name_.substr(frPos + 4)) * input.reads_.totalReads());
		}
		return {ret};
	}
};

/**@brief PenguiN (penguin nuclassemble from the plass package), headers like "0 len:336" with no coverage
 *
 * PenguiN extends each seed read greedily into its own contig, so it writes many copies of each haplotype (139 contigs
 * spanning a 225bp region with 2 haplotypes in a test: 71 and 47 copies, then a tail of 1-5 copy variants). No
 * coverage is given, so every distinct contig (after trimming) gets an equal share. Pairs are given when there are any
 * (PenguiN takes either pairs or one read file), otherwise the unpaired reads.
 */
class PenguinAdapter : public OtherAssemblerAdapter {
public:
	uint32_t numThreads_{1};
	uint32_t minContigLen_{0};
	std::string extraOptions_;

	[[nodiscard]] std::string name() const override { return "PenguiN"; }
	void setOptions(seqSetUp & setUp) override {
		setUp.setOption(numThreads_, "--penguinNumThreads", "penguin --threads (penguin's own default is every core)");
		setUp.setOption(minContigLen_, "--penguinMinContigLen", "penguin --min-contig-len; 0 (default) uses --minFinalLength, penguin's own default of 1000 drops amplicon contigs");
		setUp.setOption(extraOptions_, "--extraPenguinOptions", "extra penguin nuclassemble options");
	}
	void requirePrograms() const override {
		njh::sys::requireExternalProgramThrow("penguin");
	}
	[[nodiscard]] std::vector<AssembledContigs> run(const AssemblerRegionInput & input) const override {
		auto log = logName("penguin");
		std::stringstream cmd;
		cmd << "cd " << input.workDir_ << " && penguin nuclassemble ";
		if(input.reads_.hasPairs()){
			cmd << fname(input.reads_.pairedR1_) << " " << fname(input.reads_.pairedR2_);
		}else{
			cmd << fname(input.reads_.singlesFnp_);
		}
		cmd << " penguinContigs.fasta penguinTmp"
				<< " --threads " << numThreads_
				<< " --min-contig-len " << defaultMinContigLen(minContigLen_, input)
				<< " " << extraOptions_
				<< " > " << log << " 2>&1";
		runAssemblerCmdThrow(cmd.str(), njh::files::make_path(input.workDir_, log), __PRETTY_FUNCTION__);
		AssembledContigs ret;
		auto contigsFnp = njh::files::make_path(input.workDir_, "penguinContigs.fasta");
		if(bfs::exists(contigsFnp)){
			ret.contigs_ = readContigs(contigsFnp, false);
		}
		//no coverage: an equal share per distinct contig
		return {ret};
	}
};

} // namespace

int programWrappersAssembleOnPathWeaverRunner::runSkesaOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	SkesaAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runSauteOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	SauteAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runHaploflowOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	HaploflowAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runCliqueSNVOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	CliqueSNVAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runPenguinOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	PenguinAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runMegahitOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	MegahitAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runSpadesOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	SpadesAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runUnicyclerOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	UnicyclerAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runFermiLiteOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	FermiLiteAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runRayOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	RayAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runIDBAUDOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	IDBAUDAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runTrinityOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	TrinityAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runMIRAOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	MIRAAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runSavageOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	SavageAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runPolyteOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	PolyteAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runPRICEOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	PRICEAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runVelvetOptimizerAndMetaVelvetOnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	VelvetAdapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}

int programWrappersAssembleOnPathWeaverRunner::runMHM2OnPathWeaverRegions(const njh::progutils::CmdArgs & inputCommands) {
	MHM2Adapter adapter;
	return runOtherAssemblerOnRegions(inputCommands, adapter);
}


//the same assemblers on the k-mer sets of a unique k-mer extraction, see runOtherAssemblerOnKmerSets()
int programWrappersAssembleOnPathWeaverRunner::runSkesaOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	SkesaAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runSauteOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	SauteAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runHaploflowOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	HaploflowAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runCliqueSNVOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	CliqueSNVAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runPenguinOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	PenguinAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runMegahitOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	MegahitAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runSpadesOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	SpadesAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runUnicyclerOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	UnicyclerAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runFermiLiteOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	FermiLiteAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runRayOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	RayAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runIDBAUDOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	IDBAUDAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runTrinityOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	TrinityAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runMIRAOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	MIRAAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runSavageOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	SavageAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runPolyteOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	PolyteAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runPRICEOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	PRICEAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runVelvetOptimizerAndMetaVelvetOnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	VelvetAdapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}
int programWrappersAssembleOnPathWeaverRunner::runMHM2OnUniqueKmerExtraction(const njh::progutils::CmdArgs & inputCommands) {
	MHM2Adapter adapter;
	return runOtherAssemblerOnKmerSets(inputCommands, adapter);
}

}  // namespace njhseq
