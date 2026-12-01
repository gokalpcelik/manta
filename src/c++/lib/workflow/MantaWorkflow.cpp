//
// Manta - Structural Variant and Indel Caller
// Copyright (c) 2013-2019 Illumina, Inc.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
//

#include "workflow/MantaWorkflow.hpp"

#include "workflow/Util.hpp"

#include <utility>

namespace workflow {

RunDirs::RunDirs(const std::string& runDir)
  : run(runDir),
    work(joinPath(runDir, "workspace")),
    results(joinPath(runDir, "results")),
    stats(joinPath(results, "stats")),
    variants(joinPath(results, "variants")),
    evidence(joinPath(results, "evidence")) {}

void RunDirs::create() const {
  for (const std::string* dir : {&run, &work, &results, &stats, &variants, &evidence}) ensureDir(*dir);
}

CallRegions prepareCallRegions(const Settings& settings, const ReferenceChroms& reference) {
  std::vector<GenomeRegion> genomeRegions;
  for (const std::string& region : settings.getList("regionStrList")) {
    genomeRegions.push_back(parseGenomeRegion(region));
  }
  return getCallRegions(reference, genomeRegions, settings.get("callRegionsBed"));
}

namespace {

typedef std::vector<std::string> Strings;

std::string zeroPad(const size_t value, const size_t width) {
  std::string result(std::to_string(value));
  if (result.size() < width) result.insert(0, width - result.size(), '0');
  return result;
}

class WorkflowBuilder {
public:
  WorkflowBuilder(const Settings& settings, const Programs& programs, const unsigned cores)
    : _settings(settings),
      _programs(programs),
      _cores(cores),
      _dirs(settings.require("runDir")),
      _referenceFasta(settings.require("referenceFasta")),
      _normalBams(settings.getList("normalBamList")),
      _tumorBams(settings.getList("tumorBamList")),
      _isRna(settings.getBool("isRNA")),
      _isRetainTempFiles(settings.getBool("isRetainTempFiles")),
      _isHighDepthFilter(!(settings.getBool("isExome") || settings.getBool("isRNA"))),
      _reference(readReferenceChroms(_referenceFasta + ".fai")),
      _callRegions(prepareCallRegions(settings, _reference)) {
    const bool hasCallMemOverride(settings.has("callMemMbOverride"));
    _estimateMemMb = hasCallMemOverride ? settings.getInt("callMemMbOverride")
                                        : settings.getMemMb("estimateMemMb");
    _hyGenMemMb = hasCallMemOverride ? settings.getInt("callMemMbOverride")
                                     : settings.getMemMb("hyGenLocalMemMb");
    _mergeMemMb = settings.getMemMb("mergeMemMb");
    _allBams    = _normalBams;
    _allBams.insert(_allBams.end(), _tumorBams.begin(), _tumorBams.end());
  }

  TaskGraph build() {
    const std::string statsTask(addAlignmentStats());
    addTool("summarizeStats", "SummarizeAlignmentStats",
            {"--align-stats", statsPath(), "--output-file", joinPath(_dirs.stats, "alignmentStatsSummary.txt")},
            {statsTask});

    Strings graphDependencies{statsTask};
    if (_isHighDepthFilter && !_settings.getBool("useExistingChromDepths")) {
      const std::string depthTask(addChromDepth());
      if (!depthTask.empty()) graphDependencies.push_back(depthTask);
    }
    const std::string checkTask(addLocusGraph(graphDependencies));
    addCandidateGeneration(checkTask);
    return std::move(_tasks);
  }

private:
  std::string statsPath() const { return joinPath(_dirs.work, "alignmentStats.xml"); }
  std::string chromDepthPath() const { return joinPath(_dirs.work, "chromDepth.txt"); }
  std::string graphPath() const { return joinPath(_dirs.work, "svLocusGraph.bin"); }
  std::string hyGenDir() const { return joinPath(_dirs.work, "svHyGen"); }

  std::string add(
      const std::string& label,
      const Strings&     command,
      const Strings&     dependencies,
      const long         memMb = DEFAULT_TASK_MEM_MB,
      const unsigned     cores = 1) {
    Task task;
    task.label        = label;
    task.command      = command;
    task.dependencies = dependencies;
    task.memMb        = memMb;
    task.cores        = cores;
    _tasks.push_back(task);
    return label;
  }

  /// add one of the C++ calling programs
  std::string addTool(
      const std::string& label,
      const std::string& program,
      const Strings&     arguments,
      const Strings&     dependencies,
      const long         memMb = DEFAULT_TASK_MEM_MB,
      const unsigned     cores = 1) {
    Strings command{_programs.get(program)};
    command.insert(command.end(), arguments.begin(), arguments.end());
    return add(label, command, dependencies, memMb, cores);
  }

  /// add a step implemented by the manta program itself
  std::string addStep(
      const std::string& label,
      const Strings&     arguments,
      const Strings&     dependencies,
      const long         memMb = DEFAULT_TASK_MEM_MB) {
    Strings command{_programs.manta, INTERNAL_STEP_COMMAND};
    command.insert(command.end(), arguments.begin(), arguments.end());
    return add(label, command, dependencies, memMb);
  }

  std::string addListFile(
      const std::string& label,
      const std::string& path,
      const Strings&     items,
      const Strings&     dependencies) {
    Task task;
    task.label        = label;
    task.listFile     = path;
    task.listItems    = items;
    task.dependencies = dependencies;
    task.cores        = 0;
    task.memMb        = 0;
    _tasks.push_back(task);
    return label;
  }

  std::string addAlignmentStats() {
    const std::string prefix("getAlignmentStats_");
    const std::string tmpDir(statsPath() + ".tmpdir");
    const std::string dirTask(addStep(prefix + "makeTmpDir", {"mkdir", tmpDir}, {}));

    Strings tmpFiles;
    Strings statsTasks;
    for (size_t index(0); index < _allBams.size(); ++index) {
      const std::string indexString(zeroPad(index, 3));
      tmpFiles.push_back(joinPath(tmpDir, "alignmentStats.xml." + indexString + ".xml"));
      Strings arguments{"--ref", _referenceFasta, "--output-file", tmpFiles.back(), "--align-file",
                        _allBams[index]};
      if (_settings.has("defaultAlignStatsFile") && !_settings.get("defaultAlignStatsFile").empty()) {
        arguments.insert(arguments.end(), {"--default-stats-file", _settings.get("defaultAlignStatsFile")});
      }
      statsTasks.push_back(
          addTool(prefix + "generateStats_" + indexString, "GetAlignmentStats", arguments, {dirTask}));
    }

    Strings mergeArguments{"--output-file", statsPath()};
    for (const std::string& tmpFile : tmpFiles) {
      mergeArguments.insert(mergeArguments.end(), {"--align-stats-file", tmpFile});
    }
    const std::string mergeTask(
        addTool(prefix + "mergeStats", "MergeAlignmentStats", mergeArguments, statsTasks));
    if (!_isRetainTempFiles) addStep(prefix + "removeTmpDir", {"rmdir", tmpDir}, {mergeTask});
    return mergeTask;
  }

  /// \return the final task, or an empty string if there are no inputs for depth estimation
  std::string addChromDepth() {
    const Strings& bams(_normalBams.empty() ? _tumorBams : _normalBams);
    if (bams.empty()) return "";

    const std::string prefix("getChromDepth_");
    const std::string tmpDir(chromDepthPath() + ".tmpdir");
    const std::string dirTask(addStep(prefix + "makeTmpDir", {"mkdir", tmpDir}, {}));
    const auto        chromGroups(getDepthChromGroups(_reference, _callRegions.skippedChroms));
    if (chromGroups.empty()) throw std::runtime_error("No chromosomes selected for depth estimation");

    Strings sampleFiles;
    Strings sampleTasks;
    for (size_t bamIndex(0); bamIndex < bams.size(); ++bamIndex) {
      const std::string indexString(zeroPad(bamIndex, 3));
      const std::string sampleFile(joinPath(tmpDir, "chromDepth.txt." + indexString + ".txt"));
      sampleFiles.push_back(sampleFile);

      const std::string samplePrefix(prefix + "sample" + indexString + "_");
      const std::string sampleTmpDir(sampleFile + ".tmpdir");
      const std::string sampleDirTask(
          addStep(samplePrefix + "makeTmpDir", {"mkdir", sampleTmpDir}, {dirTask}));

      Strings groupFiles;
      Strings groupTasks;
      for (const std::vector<size_t>& group : chromGroups) {
        std::string chromId(getRobustChromId(group.front(), _reference.order[group.front()]));
        if (group.size() > 1) {
          chromId += "_to_" + getRobustChromId(group.back(), _reference.order[group.back()]);
        }
        groupFiles.push_back(joinPath(sampleTmpDir, baseName(sampleFile) + "_" + chromId));
        Strings arguments{"--ref", _referenceFasta, "--align-file", bams[bamIndex], "--output",
                          groupFiles.back()};
        for (const size_t chromIndex : group) {
          arguments.insert(arguments.end(), {"--chrom", _reference.order[chromIndex]});
        }
        groupTasks.push_back(addTool(samplePrefix + "estimateChromDepth_" + chromId, "GetChromDepth",
                                     arguments, {sampleDirTask}, _estimateMemMb));
      }
      const std::string listPath(sampleFile + ".list");
      const std::string listTask(
          addListFile(samplePrefix + "catChromDepthInputList", listPath, groupFiles, groupTasks));
      sampleTasks.push_back(
          addStep(samplePrefix + "catChromDepth", {"cat", sampleFile, listPath}, {listTask}));
    }

    Strings mergeArguments{"merge-chrom-depth", chromDepthPath()};
    mergeArguments.insert(mergeArguments.end(), sampleFiles.begin(), sampleFiles.end());
    const std::string mergeTask(addStep(prefix + "mergeChromDepth", mergeArguments, sampleTasks));
    if (!_isRetainTempFiles) addStep(prefix + "removeTmpDir", {"rmdir", tmpDir}, {mergeTask});
    return mergeTask;
  }

  std::string addLocusGraph(const Strings& dependencies) {
    const std::string tmpDir(graphPath() + ".tmpdir");
    const std::string dirTask(addStep("makeGraphTmpDir", {"mkdir", tmpDir}, dependencies));

    static const long MEGABASE(1000000);
    const auto        groups(getGenomeSegmentGroups(
        getGenomeSegments(_reference, _callRegions, _settings.getInt("scanSizeMb") * MEGABASE)));

    Strings graphFiles;
    Strings graphTasks;
    for (const std::vector<GenomeSegment>& group : groups) {
      std::string groupId(group.front().id);
      if (group.size() > 1) groupId += "_to_" + group.back().id;
      graphFiles.push_back(joinPath(tmpDir, "svLocusGraph." + groupId + ".bin"));

      Strings arguments{"--output-file", graphFiles.back(), "--align-stats", statsPath()};
      for (const GenomeSegment& segment : group) {
        arguments.insert(arguments.end(), {"--region", segment.regionString()});
      }
      arguments.insert(arguments.end(),
                       {"--min-candidate-sv-size", minCandidateVariantSize(), "--min-edge-observations",
                        _settings.require("minEdgeObservations"), "--ref", _referenceFasta});
      for (const std::string& bam : _normalBams) arguments.insert(arguments.end(), {"--align-file", bam});
      for (const std::string& bam : _tumorBams) {
        arguments.insert(arguments.end(), {"--tumor-align-file", bam});
      }
      if (_isHighDepthFilter) arguments.insert(arguments.end(), {"--chrom-depth", chromDepthPath()});
      if (_isRna) arguments.insert(arguments.end(), {"--ignore-anom-proper-pair", "--rna"});

      graphTasks.push_back(addTool("makeLocusGraph_" + groupId, "EstimateSVLoci", arguments, {dirTask},
                                   _estimateMemMb));
    }
    if (graphFiles.empty()) {
      throw std::runtime_error("No SV Locus graphs to create. Possible target region parse error.");
    }

    const std::string listPath(joinPath(tmpDir, "list.svLocusGraph.txt"));
    const std::string listTask(addListFile("mergeLocusGraphInputList", listPath, graphFiles, graphTasks));
    const std::string mergeTask(addTool("mergeLocusGraph", "MergeSVLoci",
                                        {"--output-file", graphPath(), "--graph-file-list", listPath},
                                        {listTask}, _mergeMemMb));
    const std::string checkTask(addTool("checkLocusGraph", "CheckSVLoci", {"--graph-file", graphPath()},
                                        {mergeTask}, _mergeMemMb));
    if (!_isRetainTempFiles) addStep("removeTmpDir", {"rmdir", tmpDir}, {mergeTask});
    addTool("locusGraphStats", "SummarizeSVLoci",
            {"--global", "--graph-file", graphPath(), "--output-file",
             joinPath(_dirs.stats, "svLocusGraphStats.tsv")},
            {mergeTask}, _mergeMemMb);
    return checkTask;
  }

  std::string minCandidateVariantSize() const {
    return _settings.require(_isRna ? "rnaMinCandidateVariantSize" : "minCandidateVariantSize");
  }

  void addCandidateGeneration(const std::string& graphTask) {
    const std::string dirTask(addStep(RESCORE_FIRST_TASK, {"mkdir", hyGenDir()}, {graphTask}));

    const bool isTumorNormal(!_normalBams.empty() && !_tumorBams.empty());
    const bool isTumorOnly(!isTumorNormal && !_tumorBams.empty());

    // candidate generation uses a single bin, parallelism comes from its threads
    const std::string binString("0000");
    const auto        hyGenFile = [&](const std::string& stem) {
      return joinPath(hyGenDir(), stem + "." + binString + ".vcf");
    };
    const std::string candidateVcf(hyGenFile("candidateSV"));
    std::string       diploidVcf, somaticVcf, tumorVcf, rnaVcf;

    Strings arguments{"--threads", std::to_string(_cores),
                      "--align-stats", statsPath(),
                      "--graph-file", graphPath(),
                      "--bin-index", "0",
                      "--bin-count", "1",
                      "--max-edge-count", _settings.require("graphNodeMaxEdgeCount"),
                      "--min-candidate-sv-size", minCandidateVariantSize(),
                      "--min-candidate-spanning-count", _settings.require("minCandidateSpanningCount"),
                      "--min-scored-sv-size", _settings.require("minScoredVariantSize"),
                      "--ref", _referenceFasta,
                      "--candidate-output-file", candidateVcf};
    const auto append = [&arguments](const Strings& more) {
      arguments.insert(arguments.end(), more.begin(), more.end());
    };

    if (isTumorOnly) {
      tumorVcf = hyGenFile("tumorSV");
      append({"--tumor-output-file", tumorVcf});
    } else if (_isRna) {
      rnaVcf = hyGenFile("rnaFusion");
      append({"--rna-output-file", rnaVcf});
    } else {
      diploidVcf = hyGenFile("diploidSV");
      append({"--diploid-output-file", diploidVcf,
              "--min-qual-score", _settings.require("minDiploidVariantScore"),
              "--min-pass-qual-score", _settings.require("minPassDiploidVariantScore"),
              "--min-pass-gt-score", _settings.require("minPassDiploidGTScore")});
      if (isTumorNormal) {
        somaticVcf = hyGenFile("somaticSV");
        append({"--somatic-output-file", somaticVcf,
                "--min-somatic-score", _settings.require("minSomaticScore"),
                "--min-pass-somatic-score", _settings.require("minPassSomaticScore")});
      }
    }

    const bool isRemoteReadRetrieval(_settings.getBool(
        (isTumorOnly || isTumorNormal) ? "enableRemoteReadRetrievalForInsertionsInCancerCallingModes"
                                       : "enableRemoteReadRetrievalForInsertionsInGermlineCallingModes"));
    if (isRemoteReadRetrieval) append({"--enable-remote-read-retrieval"});
    if (_isHighDepthFilter) append({"--chrom-depth", chromDepthPath()});

    const std::string edgeRuntimeLog(joinPath(hyGenDir(), "edgeRuntimeLog." + binString + ".txt"));
    append({"--edge-runtime-log", edgeRuntimeLog,
            "--edge-stats-log", joinPath(_dirs.stats, "svCandidateGenerationStats.xml"),
            "--edge-stats-report", joinPath(_dirs.stats, "svCandidateGenerationStats.tsv")});

    const bool        isEvidenceBam(_settings.getBool("isGenerateSupportBam"));
    const std::string evidenceStub(joinPath(hyGenDir(), "evidence_" + binString));
    if (isEvidenceBam) append({"--evidence-bam-stub", evidenceStub});

    for (const std::string& bam : _normalBams) append({"--align-file", bam});
    for (const std::string& bam : _tumorBams) append({"--tumor-align-file", bam});

    if (_isRna) append({"--ignore-anom-proper-pair"});
    // overlapping pairs are always used for RNA calling
    if (_isRna || _settings.getBool("useOverlapPairEvidence")) append({"--use-overlapping-pair"});
    if (_isRna) {
      append({"--rna"});
      if (_settings.getBool("isUnstrandedRNA")) append({"--unstranded"});
    }
    if (_settings.getBool("isOutputContig")) append({"--output-contigs"});
    if (!_settings.getBool("enableEvidenceSignalFilter")) append({"--skip-evidence-signal-filter"});

    const std::string hyGenTask(addTool("generateCandidateSV_" + binString, "GenerateSVCandidates",
                                        arguments, {dirTask}, _hyGenMemMb, _cores));

    Strings evidenceSortTasks;
    if (isEvidenceBam) {
      for (size_t index(0); index < _allBams.size(); ++index) {
        const std::string stem(evidenceStub + ".bam_" + std::to_string(index));
        evidenceSortTasks.push_back(
            addStep("sortEvidenceBam_" + binString + "_" + std::to_string(index),
                    {"sort-evidence-bam", _programs.samtools, stem + ".bam", stem + ".sorted.bam"},
                    {hyGenTask}));
      }
    }

    addVcfOutputs(hyGenTask, candidateVcf, diploidVcf, somaticVcf, tumorVcf, rnaVcf);

    if (isEvidenceBam) addEvidenceBamOutputs(evidenceSortTasks);

    const std::string logList(joinPath(hyGenDir(), "list.edgeRuntimeLog.txt"));
    const std::string logListTask(
        addListFile("sortEdgeRuntimeLogsInputList", logList, {edgeRuntimeLog}, {hyGenTask}));
    addStep("sortEdgeRuntimeLogs",
            {"sort-edge-logs", logList, joinPath(_dirs.work, "edgeRuntimeLog.txt")}, {logListTask});
  }

  /// sort one raw VCF into its final compressed and indexed form
  /// \return the sort task
  std::string addVcfOutput(
      const std::string& dependency,
      const std::string& rawVcf,
      const std::string& outputPath,
      const std::string& label,
      const Strings&     sortOptions) {
    const std::string headerTask(addStep(
        "fixVcfHeader_" + label, {"fix-vcf-header", rawVcf, _settings.get("configCommandLine")}, {dependency}));
    const std::string listPath(joinPath(hyGenDir(), "list." + label + ".txt"));
    const std::string listTask(addListFile(label + "InputList", listPath, {rawVcf}, {headerTask}));
    Strings           arguments{"sort-vcf", listPath, outputPath};
    arguments.insert(arguments.end(), sortOptions.begin(), sortOptions.end());
    const std::string sortTask(addStep("sort_" + label, arguments, {listTask}));
    addStep("tabix_" + label, {"tabix-vcf", outputPath}, {sortTask});
    return sortTask;
  }

  void addVcfOutputs(
      const std::string& hyGenTask,
      const std::string& candidateVcf,
      const std::string& diploidVcf,
      const std::string& somaticVcf,
      const std::string& tumorVcf,
      const std::string& rnaVcf) {
    const std::string candidateOutput(joinPath(_dirs.variants, "candidateSV.vcf.gz"));
    const std::string candidateSortTask(
        addVcfOutput(hyGenTask, candidateVcf, candidateOutput, "sortCandidateSV", {"--all"}));
    // scored DNA calls may report inversions as <INV>, candidates and RNA fusions never do
    Strings scoredOptions;
    if (_settings.getBool("convertInversions")) scoredOptions = {"--convert-inversions", _referenceFasta};
    if (!diploidVcf.empty()) {
      Strings diploidOptions{"--ploidy-filter", joinPath(hyGenDir(), "diploidSV.vcf.temp")};
      diploidOptions.insert(diploidOptions.end(), scoredOptions.begin(), scoredOptions.end());
      addVcfOutput(hyGenTask, diploidVcf, joinPath(_dirs.variants, "diploidSV.vcf.gz"), "sortDiploidSV",
                   diploidOptions);
    }
    if (!somaticVcf.empty()) {
      addVcfOutput(hyGenTask, somaticVcf, joinPath(_dirs.variants, "somaticSV.vcf.gz"), "sortSomaticSV",
                   scoredOptions);
    }
    if (!tumorVcf.empty()) {
      addVcfOutput(
          hyGenTask, tumorVcf, joinPath(_dirs.variants, "tumorSV.vcf.gz"), "sortTumorSV", scoredOptions);
    }
    if (!rnaVcf.empty()) {
      addVcfOutput(hyGenTask, rnaVcf, joinPath(_dirs.variants, "rnaSV.vcf.gz"), "sortRnaSV", {});
    }

    const long maxSmallIndelSize(_settings.getInt("minScoredVariantSize") - 1);
    if (maxSmallIndelSize < 1) return;
    const std::string smallOutput(joinPath(_dirs.variants, "candidateSmallIndels.vcf.gz"));
    const std::string extractTask(addStep(
        "extractSmallIndels",
        {"extract-small-indels", candidateOutput, std::to_string(maxSmallIndelSize), smallOutput},
        {candidateSortTask}));
    addStep("extractSmallIndels_tabix", {"tabix-vcf", smallOutput}, {extractTask});
  }

  void addEvidenceBamOutputs(const Strings& sortTasks) {
    for (size_t index(0); index < _allBams.size(); ++index) {
      const std::string indexString(std::to_string(index));
      std::string       prefix(baseName(_allBams[index]));
      const size_t      dot(prefix.rfind('.'));
      if (dot != std::string::npos && dot != 0) prefix.resize(dot);
      const std::string finalBam(
          joinPath(_dirs.evidence, "evidence_" + indexString + "." + prefix + ".bam"));

      const std::string mergeTask(addStep(
          "merge_evidenceBam_" + indexString,
          {"merge-evidence-bam", _programs.samtools, hyGenDir(), indexString, finalBam,
           joinPath(hyGenDir(), "list.evidence.bam_" + indexString + ".txt")},
          sortTasks));
      addStep("index_evidenceBam_" + indexString, {"index-bam", finalBam}, {mergeTask});
    }
  }

  const Settings&       _settings;
  const Programs&       _programs;
  const unsigned        _cores;
  const RunDirs         _dirs;
  const std::string     _referenceFasta;
  const Strings         _normalBams;
  const Strings         _tumorBams;
  Strings               _allBams;
  const bool            _isRna;
  const bool            _isRetainTempFiles;
  const bool            _isHighDepthFilter;
  const ReferenceChroms _reference;
  const CallRegions     _callRegions;
  long                  _estimateMemMb = 0;
  long                  _hyGenMemMb    = 0;
  long                  _mergeMemMb    = 0;
  TaskGraph             _tasks;
};

}  // namespace

TaskGraph buildMantaWorkflow(const Settings& settings, const Programs& programs, const unsigned cores) {
  return WorkflowBuilder(settings, programs, cores).build();
}

}  // namespace workflow
