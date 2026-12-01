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

/// \file
/// \brief Validation of the inputs of an analysis
///

#include "workflow/Config.hpp"

#include "workflow/Py2Compat.hpp"
#include "workflow/Regions.hpp"
#include "workflow/Util.hpp"

#include "htslib/hts.h"
#include "htslib/sam.h"

#include <memory>

namespace workflow {

namespace {

/// chromosome lengths of a fasta index, which must have the standard five columns
std::map<std::string, long> getFastaInfo(const std::string& fasta) {
  const std::string           faiPath(fasta + ".fai");
  std::map<std::string, long> result;
  unsigned                    lineIndex(0);
  for (const std::string& line : readLines(faiPath)) {
    const std::vector<std::string> words(pySplitWhitespace(line));
    if (words.size() != 5) {
      throw ChromError(
          "Unexpected format for line number '" + std::to_string(lineIndex) + "' of fasta index file: '" +
          faiPath + "'\n\tRe-running fasta indexing may fix the issue. To do so, run: \"samtools faidx " +
          fasta + "\"");
    }
    result[words[0]] = pyInt(words[1]);
    lineIndex++;
  }
  return result;
}

struct BamChrom {
  long   size  = 0;
  size_t order = 0;
};

struct BamChroms {
  std::vector<std::string>        names;  ///< in header order
  std::map<std::string, BamChrom> info;
};

std::string readHeaderText(const std::string& path) {
  const std::unique_ptr<samFile, int (*)(samFile*)> file(sam_open(path.c_str(), "r"), &hts_close);
  if (!file) throw ChromError("Can't open BAM/CRAM file: '" + path + "'");
  const std::unique_ptr<sam_hdr_t, void (*)(sam_hdr_t*)> header(sam_hdr_read(file.get()), &sam_hdr_destroy);
  if (!header) throw ChromError("Can't read the header of BAM/CRAM file: '" + path + "'");

  const char*       text(sam_hdr_str(header.get()));
  std::string       result((text == nullptr) ? "" : text);
  const bool        hasSequenceLines(result.compare(0, 3, "@SQ") == 0 || result.find("\n@SQ") != std::string::npos);
  if (!hasSequenceLines) {
    // BAM files may list their sequences only in the binary part of the header
    if (!result.empty() && result.back() != '\n') result += '\n';
    for (int tid(0); tid < sam_hdr_nref(header.get()); ++tid) {
      result += std::string("@SQ\tSN:") + sam_hdr_tid2name(header.get(), tid) +
                "\tLN:" + std::to_string(sam_hdr_tid2len(header.get(), tid)) + "\n";
    }
  }
  return result;
}

BamChroms getBamChroms(const std::string& path) {
  BamChroms result;
  size_t    index(0);
  for (const std::string& line : pySplit(readHeaderText(path), '\n')) {
    if (line.compare(0, 3, "@SQ") != 0) continue;
    const std::vector<std::string> words(pySplit(pyStrip(line), '\t'));
    const auto error = [&path]() { return ChromError("Unexpected BAM/CRAM header for file '" + path + "'"); };
    if (words.size() < 3) throw error();

    std::map<std::string, std::string> values;
    for (size_t word(1); word < words.size(); ++word) {
      const size_t colon(words[word].find(':'));
      if (colon == std::string::npos) throw error();
      values[words[word].substr(0, colon)] = words[word].substr(colon + 1);
    }
    if (!values.count("SN") || !values.count("LN")) throw error();

    BamChrom chrom;
    chrom.size  = pyInt(values["LN"]);
    chrom.order = index++;
    if (chrom.size <= 0) {
      throw ChromError("Unexpected chromosome size '" + std::to_string(chrom.size) +
                       "' in BAM/CRAM header for file '" + path + "'");
    }
    const std::string& name(values["SN"]);
    if (!result.info.count(name)) result.names.push_back(name);
    result.info[name] = chrom;
  }
  return result;
}

std::string ordinalString(const size_t n) {
  const size_t key((n < 14) ? n : (n % 10));
  const char*  suffix((key == 1) ? "st" : (key == 2) ? "nd" : (key == 3) ? "rd" : "th");
  return std::to_string(n) + suffix;
}

/// The reference and all alignment files must have the same chromosomes with the same
/// lengths, and the alignment files must list them in the same order.
void checkChromSet(
    const std::string&              referenceFasta,
    const std::vector<std::string>& bams,
    const std::vector<std::string>& labels) {
  const std::map<std::string, long> reference(getFastaInfo(referenceFasta));
  const std::string                 mismatch("Reference genome mismatch: ");

  const BamChroms first(getBamChroms(bams.at(0)));
  for (const std::string& chrom : first.names) {
    const auto iter(reference.find(chrom));
    if (iter == reference.end()) {
      throw ChromError(mismatch + "Reference fasta file is missing a chromosome found in the " + labels[0] +
                       " BAM/CRAM file: '" + chrom + "'");
    }
    if (iter->second != first.info.at(chrom).size) {
      throw ChromError(mismatch + "The length of chromosome '" + chrom + "' is " + std::to_string(iter->second) +
                       " in the reference fasta file but " + std::to_string(first.info.at(chrom).size) +
                       " in the " + labels[0] + " BAM/CRAM file");
    }
  }
  for (const auto& chrom : reference) {
    if (!first.info.count(chrom.first)) {
      throw ChromError(mismatch + labels[0] + " BAM/CRAM file is missing a chromosome found in the reference " +
                       "fasta file: '" + chrom.first + "'");
    }
  }

  for (size_t index(1); index < bams.size(); ++index) {
    BamChroms compare(getBamChroms(bams[index]));
    for (const std::string& chrom : first.names) {
      const auto iter(compare.info.find(chrom));
      if (iter == compare.info.end()) {
        throw ChromError(mismatch + labels[index] + " BAM/CRAM file is missing a chromosome found in the " +
                         labels[0] + " BAM/CRAM file: '" + chrom + "'");
      }
      const BamChrom& expected(first.info.at(chrom));
      if (expected.size != iter->second.size) {
        throw ChromError(mismatch + "The length of chromosome '" + chrom + "' is " +
                         std::to_string(expected.size) + " in the " + labels[0] + " BAM/CRAM file, but " +
                         std::to_string(iter->second.size) + " in the " + labels[index] + " BAM/CRAM file");
      }
      if (expected.order != iter->second.order) {
        throw ChromError(mismatch + "Chromosome '" + chrom + "' is ordered " +
                         ordinalString(expected.order + 1) + " in the " + labels[0] + " BAM/CRAM file, but " +
                         ordinalString(iter->second.order + 1) + " in the " + labels[index] + " BAM/CRAM file");
      }
      compare.info.erase(iter);
    }
    if (!compare.info.empty()) {
      throw ChromError(mismatch + labels[0] + " BAM/CRAM file is missing a chromosome found in the " +
                       labels[index] + " BAM/CRAM file: '" + compare.info.begin()->first + "'");
    }
  }
}

/// convert to an absolute path and check that the file exists
std::string existingFile(const std::string& path, const std::string& label) {
  const std::string result(absolutePath(path));
  if (!isFile(result)) throw UsageError("Can't find " + label + ": '" + result + "'");
  return result;
}

bool hasAlignmentIndex(const std::string& path) {
  for (const char* extension : {".bai", ".csi", ".crai"}) {
    if (isFile(path + extension)) return true;
  }
  return endsWith(path, ".bam") && isFile(path.substr(0, path.size() - 4) + ".bai");
}

std::vector<std::string> checkAlignmentFiles(const std::vector<std::string>& paths, const std::string& label) {
  std::vector<std::string> result;
  for (const std::string& path : paths) {
    result.push_back(existingFile(path, label + " BAM/CRAM file"));
    const std::string& file(result.back());
    if (!endsWith(file, ".bam") && !endsWith(file, ".cram")) {
      throw UsageError("Input alignment files should be in BAM/CRAM format and with extension .bam/.cram: '" +
                       file + "'");
    }
    if (!hasAlignmentIndex(file)) {
      throw UsageError("Can't find any expected BAM/CRAM index files for: '" + file + "'");
    }
  }
  return result;
}

}  // namespace

void validateSettings(Settings& settings) {
  if (!settings.has("runDir")) throw UsageError("No run directory specified");
  settings.set("runDir", absolutePath(settings.get("runDir")));

  if (!settings.has("referenceFasta")) throw UsageError("No reference fasta file specified");
  const std::string referenceFasta(existingFile(settings.get("referenceFasta"), "reference"));
  settings.set("referenceFasta", referenceFasta);
  const std::string faiPath(referenceFasta + ".fai");
  if (!isFile(faiPath)) throw UsageError("Can't find expected fasta index file: '" + faiPath + "'");

  std::string bed(settings.get("callRegionsBed"));
  if (settings.has("callRegionsBed")) {
    if (!isFile(bed)) throw UsageError("Can't find expected call-regions bed file: '" + bed + "'");
    if (!isFile(bed + ".tbi")) {
      throw UsageError("Can't find expected call-regions bed index file: '" + bed + ".tbi'");
    }
    bed = absolutePath(bed);
    settings.set("callRegionsBed", bed);
  }

  std::vector<GenomeRegion> regions;
  const std::vector<std::string> regionStrings(settings.getList("regionStrList"));
  for (const std::string& region : regionStrings) regions.push_back(parseGenomeRegion(region));

  if (!bed.empty() || !regions.empty()) {
    const std::map<std::string, long> reference(getFastaInfo(referenceFasta));
    if (!bed.empty()) {
      for (const std::string& chrom : getTabixChromNames(bed)) {
        if (!reference.count(chrom)) {
          throw UsageError("Chromosome label '" + chrom + "', in call regions bed file '" + bed +
                           "', not found in reference genome.");
        }
      }
    }
    for (size_t index(0); index < regions.size(); ++index) {
      if (!reference.count(regions[index].chrom)) {
        throw UsageError("Chromosome label '" + regions[index].chrom + "', parsed from region argument '" +
                         regionStrings[index] + "', not found in reference genome.");
      }
    }
  }

  const size_t normalCount(settings.getList("normalBamList").size());
  const size_t tumorCount(settings.getList("tumorBamList").size());
  if (normalCount == 0 && tumorCount == 0) {
    throw UsageError("No normal or tumor sample alignment files specified");
  }
  if (tumorCount > 1) throw UsageError("Can't accept more then one tumor sample");
  if (tumorCount > 0 && normalCount > 1) {
    throw UsageError("Can't accept multiple normal samples for tumor subtraction");
  }
  if (settings.getBool("isRNA")) {
    if (normalCount != 1 || tumorCount != 0) {
      throw UsageError("RNA mode currently requires exactly one normal sample");
    }
  } else if (settings.getBool("isUnstrandedRNA")) {
    throw UsageError("Unstranded only applied for RNA inputs");
  }

  if (settings.has("defaultAlignStatsFile")) {
    settings.set("defaultAlignStatsFile",
                 existingFile(settings.get("defaultAlignStatsFile"), "default align stats"));
  }

  const std::vector<std::string> normalBams(
      checkAlignmentFiles(settings.getList("normalBamList"), "normal sample"));
  const std::vector<std::string> tumorBams(
      checkAlignmentFiles(settings.getList("tumorBamList"), "tumor sample"));
  settings.setList("normalBamList", normalBams);
  settings.setList("tumorBamList", tumorBams);

  std::vector<std::string> bams(normalBams);
  std::vector<std::string> labels(normalBams.size(), "Normal");
  bams.insert(bams.end(), tumorBams.begin(), tumorBams.end());
  labels.insert(labels.end(), tumorBams.size(), "Tumor");
  checkChromSet(referenceFasta, bams, labels);

  std::set<std::string> seen;
  for (const std::string& bam : bams) {
    if (!seen.insert(bam).second) throw UsageError("Repeated input BAM/CRAM file: " + bam);
  }

  // report unusable numbers now rather than when they are first needed
  for (const char* key : {"minScoredVariantSize", "scanSizeMb"}) settings.getInt(key);
  if (settings.has("callMemMbOverride")) settings.getInt("callMemMbOverride");
  for (const char* key : {"estimateMemMb", "mergeMemMb", "hyGenLocalMemMb"}) settings.getMemMb(key);
  if (settings.getInt("scanSizeMb") < 1) throw UsageError("The scan size must be at least 1 megabase");
}

}  // namespace workflow
