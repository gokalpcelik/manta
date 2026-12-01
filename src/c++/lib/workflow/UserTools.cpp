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

#include "workflow/UserTools.hpp"

#include "workflow/Py2Compat.hpp"

#include "htslib/faidx.h"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <deque>
#include <map>
#include <memory>
#include <ostream>
#include <set>
#include <stdexcept>
#include <vector>

namespace workflow {

namespace {

typedef std::vector<std::string> Strings;

bool startsWith(const std::string& str, const std::string& prefix) {
  return str.compare(0, prefix.size(), prefix) == 0;
}

std::string join(Strings::const_iterator begin, const Strings::const_iterator end, const char delimiter) {
  std::string result;
  for (Strings::const_iterator iter(begin); iter != end; ++iter) {
    if (iter != begin) result += delimiter;
    result += *iter;
  }
  return result;
}

Strings splitRecord(const std::string& line, const size_t minColumns) {
  Strings words(pySplit(pyStrip(line), '\t'));
  if (words.size() < minColumns) throw std::runtime_error("Unexpected format in VCF record: " + line);
  return words;
}

// ---- inversion conversion

typedef std::map<std::string, std::string> InfoMap;

struct InversionRecord {
  explicit InversionRecord(const std::string& line) : words(splitRecord(line, 8)) {
    chrom = words[0];
    pos   = pyInt(words[1]);
    id    = words[2];
    ref   = words[3];
    alt   = words[4];
    info  = pySplit(words[7], ';');
    for (const std::string& item : info) {
      const Strings parts(pySplit(item, '='));
      infoMap[parts[0]] = (parts.size() > 1) ? parts[1] : "";
    }

    // an inversion is a breakend whose mate lies on the same chromosome in reverse orientation
    if (!alt.empty() && alt.front() == '[') {
      isInv5 = parseMate('[');
    } else if (!alt.empty() && alt.back() == ']') {
      isInv3 = parseMate(']');
    }
  }

  bool isInversion() const { return isInv3 || isInv5; }

  const std::string& getInfo(const std::string& key) const {
    const auto iter(infoMap.find(key));
    if (iter == infoMap.end()) {
      throw std::runtime_error("Record " + id + " lacks the INFO value " + key);
    }
    return iter->second;
  }

  Strings     words;
  std::string chrom;
  long        pos = 0;
  std::string id;
  std::string ref;
  std::string alt;
  Strings     info;
  InfoMap     infoMap;
  bool        isInv3  = false;
  bool        isInv5  = false;
  long        matePos = -1;

private:
  /// \return true if the mate is on the same chromosome
  bool parseMate(const char bracket) {
    const Strings parts(pySplit(alt, bracket));
    const Strings mate((parts.size() > 1) ? pySplit(parts[1], ':') : Strings());
    if (mate.size() != 2) throw std::runtime_error("Unexpected breakend allele in record " + id + ": " + alt);
    matePos = pyInt(mate[1]);
    return mate[0] == chrom;
  }
};

/// mate record ID -> INFO values of the mate, which is empty until the mate has been seen
typedef std::map<std::string, std::pair<bool, InfoMap>> MateMap;

/// true if the pair of which record is the first member can be described by one <INV> record
bool isConvertible(const InversionRecord& record, const MateMap& mates) {
  // an INV5 junction is reported one base before the first breakend
  if (record.isInv5 && record.pos <= 1) return false;
  if (!record.infoMap.count("IMPRECISE")) return true;
  const bool hasInterval(std::any_of(record.info.begin(), record.info.end(), [](const std::string& item) {
    return startsWith(item, "CIPOS");
  }));
  if (!hasInterval) return true;
  const auto mate(mates.find(record.getInfo("MATEID")));
  return mate != mates.end() && mate->second.first && mate->second.second.count("CIPOS");
}

/// what is to be done with the records of a file
struct ConversionPlan {
  explicit ConversionPlan(const std::vector<InversionRecord>& records) {
    std::vector<const InversionRecord*> firstOfPairs;
    for (const InversionRecord& record : records) {
      if (!record.isInversion()) continue;
      const auto iter(mates.find(record.id));
      if (iter != mates.end()) {
        iter->second = {true, record.infoMap};
      } else {
        mates[record.getInfo("MATEID")] = {false, InfoMap()};
        firstOfPairs.push_back(&record);
      }
    }
    for (const InversionRecord* record : firstOfPairs) {
      if (isConvertible(*record, mates)) continue;
      const std::string& mateId(record->getInfo("MATEID"));
      unconverted.insert(record->id);
      unconverted.insert(mateId);
      mates.erase(mateId);
    }
    for (const InversionRecord& record : records) {
      if (isDropped(record) || isConverted(record)) continue;
      const auto event(record.infoMap.find("EVENT"));
      if (event != record.infoMap.end()) unchangedEvents.insert(event->second);
    }
  }

  /// the second record of each pair is dropped
  bool isDropped(const InversionRecord& record) const { return mates.count(record.id) != 0; }

  bool isConverted(const InversionRecord& record) const {
    return record.isInversion() && !isDropped(record) && !unconverted.count(record.id);
  }

  MateMap               mates;
  std::set<std::string> unconverted;      ///< records of the pairs which stay as they are
  std::set<std::string> unchangedEvents;  ///< events with a record which stays as it is
};

/// the text between the first and second "MantaBND" of an identifier
std::string breakendIdSuffix(const std::string& id) {
  static const std::string tag("MantaBND");
  const size_t             begin(id.find(tag));
  if (begin == std::string::npos) throw std::runtime_error("Unexpected breakend identifier: " + id);
  const size_t start(begin + tag.size());
  const size_t end(id.find(tag, start));
  return id.substr(start, (end == std::string::npos) ? std::string::npos : end - start);
}

/// the first count characters, where a negative count drops one character from the end
std::string leadingPart(const std::string& str, const long count) {
  if (count >= 0) return str.substr(0, static_cast<size_t>(count));
  return str.substr(0, str.empty() ? 0 : str.size() - 1);
}

void convertRecord(InversionRecord& record, const ConversionPlan& plan, const ReferenceFetcher& reference) {
  // the position of an INV5 junction is the base before the inverted sequence
  if (record.isInv5) {
    record.pos--;
    record.matePos--;
    record.ref = reference(record.chrom, record.pos, record.pos);
  }

  const std::string idSuffix(breakendIdSuffix(record.id));
  const size_t      colon(idSuffix.rfind(':'));
  const long        idLength((colon == std::string::npos) ? -1 : static_cast<long>(colon));
  record.id  = "MantaINV" + leadingPart(idSuffix, idLength);
  record.alt = "<INV>";

  Strings info{"END=" + std::to_string(record.matePos)};
  for (const std::string& item : record.info) {
    if (startsWith(item, "SVTYPE")) {
      info.push_back("SVTYPE=INV");
      info.push_back("SVLEN=" + std::to_string(record.matePos - record.pos));
    } else if (startsWith(item, "CIPOS")) {
      info.push_back(item);
      if (record.infoMap.count("IMPRECISE")) {
        // the confidence interval of the end is that of the mate's position
        const auto& mate(plan.mates.at(record.getInfo("MATEID")));
        info.push_back("CIEND=" + mate.second.at("CIPOS"));
      } else if (record.infoMap.count("HOMLEN")) {
        info.push_back("CIEND=-" + record.getInfo("HOMLEN") + ",0");
      }
    } else if (startsWith(item, "HOMSEQ") && record.isInv5) {
      const Strings interval(pySplit(record.getInfo("CIPOS"), ','));
      if (interval.size() < 2) throw std::runtime_error("Unexpected CIPOS in record " + record.id);
      info.push_back("HOMSEQ=" + reference(record.chrom, record.pos + pyInt(interval[0]) + 1,
                                           record.pos + pyInt(interval[1])));
    } else if (startsWith(item, "MATEID") || startsWith(item, "BND_DEPTH") ||
               startsWith(item, "MATE_BND_DEPTH")) {
      continue;
    } else if (startsWith(item, "EVENT")) {
      const std::string& event(record.getInfo("EVENT"));
      if (plan.unchangedEvents.count(event)) {
        // renaming would separate this record from the other records of its event
        info.push_back(item);
      } else {
        // like a record identifier, the event identifier loses its last field
        const std::string suffix(breakendIdSuffix(event));
        info.push_back("EVENT=MantaINV" + suffix.substr(0, suffix.rfind(':')));
      }
    } else {
      info.push_back(item);
    }
  }
  info.push_back(record.isInv3 ? "INV3" : "INV5");
  record.info = info;
}

}  // namespace

ReferenceFetcher makeFastaFetcher(const std::string& fastaPath) {
  const std::shared_ptr<faidx_t> index(fai_load(fastaPath.c_str()), &fai_destroy);
  if (!index) throw std::runtime_error("Can't load the index of: " + fastaPath);

  return [index](const std::string& chrom, const long start, const long end) {
    hts_pos_t                                    length(0);
    const std::unique_ptr<char, void (*)(void*)> sequence(
        faidx_fetch_seq64(index.get(), chrom.c_str(), start - 1, end - 1, &length), &std::free);
    if (!sequence || length < 0) {
      throw std::runtime_error("Can't read reference sequence of chromosome " + chrom);
    }
    std::string result(sequence.get(), static_cast<size_t>(length));
    std::transform(result.begin(), result.end(), result.begin(), [](unsigned char c) {
      return std::toupper(c);
    });
    return result;
  };
}

void convertInversions(const VcfLines& input, const ReferenceFetcher& reference, std::ostream& output) {
  std::vector<InversionRecord> records;
  for (const std::string& line : input) {
    if (!startsWith(line, "#")) records.emplace_back(line);
  }
  const ConversionPlan plan(records);

  const auto isDefined = [&input](const std::string& prefix) {
    return std::any_of(input.begin(), input.end(), [&prefix](const std::string& line) {
      return startsWith(line, prefix);
    });
  };
  // header definitions to add, which are empty once written or if the input has them
  std::string infoHeader;
  if (!isDefined("##INFO=<ID=INV3,")) {
    infoHeader +=
        "##INFO=<ID=INV3,Number=0,Type=Flag,Description=\"Inversion breakends open 3' of reported "
        "location\">\n";
  }
  if (!isDefined("##INFO=<ID=INV5,")) {
    infoHeader +=
        "##INFO=<ID=INV5,Number=0,Type=Flag,Description=\"Inversion breakends open 5' of reported "
        "location\">\n";
  }
  std::string altHeader;
  if (!isDefined("##ALT=<ID=INV,")) altHeader = "##ALT=<ID=INV,Description=\"Inversion\">\n";
  const auto writeOnce = [&output](std::string& header) {
    output << header;
    header.clear();
  };

  // records of the current position are held so that moved records stay in order
  std::deque<std::string> buffer;
  std::string             bufferChrom;
  long                    bufferPos(-1);
  const auto              flush = [&]() {
    for (const std::string& line : buffer) output << line;
    buffer.clear();
  };

  size_t recordIndex(0);
  for (const std::string& line : input) {
    if (startsWith(line, "#")) {
      // definitions go before the first one of their kind, or else end the header
      const bool isColumnNames(startsWith(line, "#CHROM"));
      if (isColumnNames || startsWith(line, "##FORMAT=")) writeOnce(infoHeader);
      if (isColumnNames || startsWith(line, "##ALT=")) writeOnce(altHeader);
      output << line;
      continue;
    }

    InversionRecord& record(records[recordIndex++]);
    if (plan.isDropped(record)) continue;
    if (plan.isConverted(record)) convertRecord(record, plan, reference);

    Strings words{record.chrom,
                  std::to_string(record.pos),
                  record.id,
                  record.ref,
                  record.alt,
                  record.words[5],
                  record.words[6],
                  join(record.info.begin(), record.info.end(), ';')};
    words.insert(words.end(), record.words.begin() + 8, record.words.end());
    const std::string newLine(join(words.begin(), words.end(), '\t') + "\n");

    if (record.chrom != bufferChrom || record.pos > bufferPos) {
      flush();
      buffer.push_back(newLine);
      bufferChrom = record.chrom;
      bufferPos   = record.pos;
    } else if (record.pos < bufferPos) {
      buffer.push_front(newLine);
    } else {
      buffer.push_back(newLine);
    }
  }
  flush();
}

DeNovoResult scoreDeNovo(
    const VcfLines&    input,
    const std::string& probandId,
    const std::string& fatherId,
    const std::string& motherId) {
  DeNovoResult                  result;
  unsigned                      passedCount(0);
  unsigned                      filteredCount(0);
  std::map<std::string, unsigned> genotypeCounts;

  bool        isFormatAdded(false);
  std::string columnNames;
  long        proband(-1), father(-1), mother(-1);

  for (const std::string& line : input) {
    if (startsWith(line, "#")) {
      if (!isFormatAdded && startsWith(line, "##FORMAT")) {
        result.vcf.push_back("##FORMAT=<ID=DQ,Number=1,Type=Integer,Description=\"De novo quality score\">\n");
        isFormatAdded = true;
      }
      result.vcf.push_back(line);
      columnNames = line;
      continue;
    }

    if (proband < 0 || father < 0 || mother < 0) {
      const Strings names(pySplitWhitespace(columnNames));
      for (size_t column(0); column < names.size(); ++column) {
        if (names[column] == probandId) {
          proband = static_cast<long>(column);
        } else if (names[column] == fatherId) {
          father = static_cast<long>(column);
        } else if (names[column] == motherId) {
          mother = static_cast<long>(column);
        }
      }
      std::string missing((proband < 0) ? probandId : "");
      if (father < 0) missing += "," + fatherId;
      if (mother < 0) missing += "," + motherId;
      if (!missing.empty()) {
        throw std::runtime_error("The sample ID " + missing + " does not exist in the vcf.");
      }
    }

    Strings tokens(pySplitWhitespace(line));
    const auto token = [&](const long column) -> const std::string& {
      if (column >= static_cast<long>(tokens.size())) {
        throw std::runtime_error("Unexpected format in VCF record: " + line);
      }
      return tokens[static_cast<size_t>(column)];
    };
    const Strings format(pySplit(token(8), ':'));
    // the last "GT" entry, or the last entry if there is none
    size_t genotypeIndex(format.size() - 1);
    for (size_t i(0); i < format.size(); ++i) {
      if (format[i] == "GT") genotypeIndex = i;
    }
    const bool isGenotypePresent(format[genotypeIndex] == "GT");
    const auto genotype = [&](const long column) {
      const Strings values(pySplit(token(column), ':'));
      const size_t  index(isGenotypePresent ? genotypeIndex : values.size() - 1);
      if (index >= values.size()) throw std::runtime_error("Record has no genotype: " + line);
      return values[index];
    };
    const std::string probandGenotype(genotype(proband));
    const std::string fatherGenotype(genotype(father));
    const std::string motherGenotype(genotype(mother));

    bool isConsistent(false);
    for (const std::string& paternal : pySplit(fatherGenotype, '/')) {
      for (const std::string& maternal : pySplit(motherGenotype, '/')) {
        const std::string inherited(std::min(paternal, maternal) + "/" + std::max(paternal, maternal));
        if (inherited == probandGenotype) isConsistent = true;
      }
    }

    if (!isConsistent) {
      std::string filter(token(6));
      std::transform(
          filter.begin(), filter.end(), filter.begin(), [](unsigned char c) { return std::toupper(c); });
      if (filter == "PASS") {
        passedCount++;
      } else {
        filteredCount++;
      }
      genotypeCounts[probandGenotype + "-" + fatherGenotype + "-" + motherGenotype]++;
    }
    for (size_t column(9); column < tokens.size(); ++column) {
      if (static_cast<long>(column) == proband) {
        tokens[column] += isConsistent ? ":0" : ":60";
      } else {
        tokens[column] += ":.";
      }
    }
    tokens[8] += ":DQ";
    result.vcf.push_back(join(tokens.begin(), tokens.end(), '\t') + "\n");
  }

  result.stats = "# of passed SVs: " + std::to_string(passedCount) + "\n# of filtered SVs: " +
                 std::to_string(filteredCount) + "\nprobandGT-fatherGT-motherGT\tcounts\n";
  for (const auto& entry : genotypeCounts) {
    result.stats += entry.first + "\t" + std::to_string(entry.second) + "\n";
  }
  return result;
}

void updateSampleFilter(const VcfLines& input, std::ostream& output) {
  static const std::string label("SampleFT");

  bool isDescriptionFound(false);
  for (const std::string& line : input) {
    if (startsWith(line, "##")) {
      if (startsWith(line, "##FILTER") && line.find(label) != std::string::npos) isDescriptionFound = true;
    } else if (startsWith(line, "#")) {
      if (!isDescriptionFound) {
        output << "##FILTER=<ID=" << label
               << ",Description=\"No sample passes all the sample-level filters (at the field FORMAT/FT)\">\n";
      }
    }
    if (startsWith(line, "#")) {
      output << line;
      continue;
    }

    Strings words(splitRecord(line, 9));
    Strings filters(pySplit(words[6], ';'));
    if (filters[0] == "." || filters[0] == "PASS") filters.clear();
    const Strings format(pySplit(words[8], ':'));

    bool       isPassed(false);
    const auto ft(std::find(format.begin(), format.end(), "FT"));
    if (ft != format.end() && format[0] != ".") {
      const size_t index(static_cast<size_t>(ft - format.begin()));
      for (size_t column(9); column < words.size(); ++column) {
        const Strings values(pySplit(words[column], ':'));
        if (index >= values.size()) throw std::runtime_error("Missing sample FT value in record: " + line);
        if (values[index] == "PASS") {
          isPassed = true;
          break;
        }
      }
    }

    const auto existing(std::find(filters.begin(), filters.end(), label));
    const bool isLabelled(existing != filters.end());
    // a record needs the label exactly when no sample passes
    if (isLabelled != isPassed) {
      output << line;
      continue;
    }
    if (isPassed) {
      filters.erase(existing);
    } else {
      filters.push_back(label);
    }
    words[6] = filters.empty() ? "PASS" : join(filters.begin(), filters.end(), ';');
    output << join(words.begin(), words.end(), '\t') << "\n";
  }
}

}  // namespace workflow
