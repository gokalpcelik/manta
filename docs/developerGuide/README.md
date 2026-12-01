Manta Developer Guide
=====================

## Table of Contents

[//]: # (BEGIN automated TOC section, any edits will be overwritten on next source refresh)

* [Scope](#scope)
* [Developer Build Notes](#developer-build-notes)
  * [Building and testing](#building-and-testing)
  * [Reproducibility rules](#reproducibility-rules)
* [General Debugging Notes](#general-debugging-notes)
  * [General Debugging: Address Sanitizer](#general-debugging-address-sanitizer)
  * [General Debugging: Inspecting temporary files](#general-debugging-inspecting-temporary-files)
* [Coding Guidelines](#coding-guidelines)
  * [Source formatting](#source-formatting)
  * [Git conventions](#git-conventions)
    * [Commit messages](#commit-messages)
    * [Commit consolidation](#commit-consolidation)
  * [Changelog conventions](#changelog-conventions)
  * [Branching and release tagging guidelines](#branching-and-release-tagging-guidelines)
  * [Error handling](#error-handling)
    * [General Policies](#general-policies)
    * [Exception Details](#exception-details)
    * [Logging](#logging)
  * [Unit tests](#unit-tests)
* [IDE support](#ide-support)
  * [Clion](#clion)
* [Special Topic Guides](#special-topic-guides)

[//]: # (END automated TOC section, any edits will be overwritten on next source refresh)


## Scope

This guide provides:
* protocols for contributing new or modified methods
* methods to debug stability or runtime issues
* methods to debug suspected false or missing variant calls
* high-level architectural documentation

Information is added as pertinent questions/discussions come up in the contributor community,
so this guide is not intended to provide complete coverage of the above topics.

For end user documentation describing how to run an analysis and interpret its output,
please see the [User Guide](../userGuide/README.md).

## Developer Build Notes

The following section provides a supplement to the standard build
instructions including additional details of interest to methods
developers.

### Building and testing

See [installation](../userGuide/installation.md) for the dependencies and the basic
build. Unit tests and end to end tests of the `manta` command run with:

    ctest --test-dir build --output-on-failure

Useful CMake options:

| Option | Default | Effect |
|---|---|---|
| `CMAKE_BUILD_TYPE` | `Release` | `Debug`, `Release` or `RelWithDebInfo` |
| `MANTA_BUILD_TESTS` | `ON` | build the tests |
| `MANTA_WERROR` | `OFF` | treat compiler warnings as errors |
| `MANTA_SANITIZE` | `OFF` | build with address and undefined-behaviour sanitizers |

### Reproducibility rules

Variant calls are required to be reproducible, and identical to manta 1.6.0 unless a
change is intended:

* `NDEBUG` is never defined, and `-ffp-contract=off` is set. Do not add `-ffast-math`
  or `-march` flags.
* Results must not depend on the iteration order of `std::unordered_map` or
  `std::unordered_set`, which differs between standard library releases. Where an order
  affects results, use `blt_util/StableOrderStringMap.hpp` or an ordered container.
* `workflow/Py2Compat.hpp` reproduces behaviours of the Python 2 workflow of 1.6.0 which
  affect results.

The scripts in [test/parity](../../test/parity/README.md) compare a build with the
official 1.6.0 release on real data.

## General Debugging Notes

### General Debugging: Address Sanitizer

Configure a separate build directory with `-DMANTA_SANITIZE=ON`.

### General Debugging: Inspecting temporary files

To keep all temporary files which the workflow would normally delete, add
`--retainTempFiles` to the `manta` command:

    manta [other_options...] --retainTempFiles

## Coding Guidelines

The project language is C++17. Test and helper scripts are written in bash.

### Source formatting

* Basic formatting restrictions on c++ code:
  * spaces instead of tabs
  * 2-space indents
* Note the above restrictions, in addition to others, are enforced by a clang-format script which is occasionally run on
the develop branch (see [run_cxx_formatter.bash](../../scratch/source_check_and_format/run_cxx_formatter.bash))
* Name formatting for all newly introduced code:
  * Make variable/type names self-documenting whereever this is practical, e.g. sampleCount, breakpointRegion, etc.
  * Lowercase camelCase variable names
  * Uppercase CamelCase type names
  * Private class members start with a leading underscore, e.g. `_sampleName`.
* Otherwise, follow local code conventions

### Git conventions

#### Commit messages

All git commit messages should be prepended with either the associated JIRA or github issue id. For example:

```
MANTA-123 Improve insertion genotype accuracy

Improve assembly and realignemnt of large insertions to reduce hom->het undercall.
```

Very minor updates may be made without an associated ticket. In these cases providing a category prefix for
the minor change is still encouraged to provide context, for instance:

```
docs: Fix paths in user guide examples
```

```
build: Close new warnings from clang-4.0.0
```

All git commit messages should conform to practices outlined here:

http://chris.beams.io/posts/git-commit/


#### Commit consolidation

On any single-developer research branch, history editing is encouraged within the branch to collapse bugs and
build a more clear feature-by-feature story for other other developers to follow.

In all other situations history editing is discouraged and a conventional merge-based workflow is preferred.

### Changelog conventions

The primary function of the changelog is to help end-users weigh the benefits and risks or updating to a newer version.

To this end:
- Changelog entries should be made for any major branch merge, bug fix, or generally something that would change
a user's interaction at the configuration step, change the format/interpretation of the output or change
the variant calling performance.
- The project changelog follows many of the conventions suggested in [keepachangelog](http://keepachangelog.com/en/1.0.0/).
Consistent with this formatting, changelog entries should be more descriptive and end-user focused than git commit
entries. JIRA or github ticket IDs should be listed at the end of the Changelog description to help developers link
issues, without making this the emphasis of each changelog entry.
- Each major branch with an end-user impact should add a changelog entry to the Unreleased section of the changelog
prior to merging the branch.
- For consistency with the git commit log, try to follow a similar summary style even though descriptions can be much
longer, for instance by starting all major bullet points with an imperitive verb.


### Branching and release tagging guidelines

All features and bugfixes are developed on separate branches. Branch names should contain the corresponding JIRA ticket
id or contain the key "github${issueNumber}' to refer to the corresponding issue on github.com. After code
review and testing, all branches intended for release are merged to the 'develop' branch. Releases are tagged
on the development branch, and the corresponding release tag can be pushed to the 'master' branch. Thus the master
branch always represents the most recent stable release. As required version specific development branches are
created to support continued bugfix iterations on older releases. These branches replace the patch number in the
release version with an "x", for instance the "v2.4.x" branch would be used to provide bugfix updates "v2.4.2",
"v2.4.3", etc.

### Error handling

#### General Policies

* Exceptions with informative contextual details are encouraged whenever possible.
* To quickly express invariants it is acceptable to add `assert()`'s first, and transition to exceptions as code stabilizes.
* Note that the build process will never define `NDEBUG` to compile out assert statements, even in release code.
* Exceptions are never thrown with the intent to recover -- this is not a web browser. The goal is to:
  * Fail at the first sign of trouble.
  * Provide as much helpful contextual information as possible, including context from multiple layers of the stack.
* Warnings are discouraged. If considering a warning you should probably just fail per the above policy.

#### Exception Details

* Preferred exception pattern is to use an internal class `GeneralException` derived from `boost::exception`:

```c++

#include "common/Exceptions.hpp"

#include <sstream>

void
foo(const char* name)
{
    using namespace illumina::common;

    std::ostringstream oss;
    oss << "Unrecognized variant scoring model name: '" << name << "'";
    BOOST_THROW_EXCEPTION(GeneralException(oss.str()));
}
```

* Best practice for exception messages designed to avoid redundant boilerplate at the throw site:
  * Avoid adding a standard "ERROR" or "EXCEPTION" prefix
  * Avoid ending the message with a newline. For multi-line exception messages the ending newline may make sense on a case-by-case basis.

* Context at the original throw site is often supplemented by a 'catch and release' block to add
information at a few critical points on the stack as the stack is unwound. Typically this is information which
is unavailable at the throw site.
  * The preferred method to implement this is to use `boost::error_info`. This only works for exceptions derived from `illumina::common::ExceptionData`, such as the above noted `GeneralException` class.
  * The first template argument to `boost::error_info` (`edge_error_info` in the example below) is an arbitrary empty struct, the name of which will be printed with the metadata proceeding the given string (this seems to be some kind of tag dispatch mechanism in the boost exception library). The coding convention is to create an informative category
  name for each instance where this exception decoration pattern occurs.
  * An example of using this pattern in code follows:

```c++
catch (illumina::common::ExceptionData& e)
{
    // decorate an in-flight exception:
    std::ostringstream oss;
    oss << "Can't find return edge to node index: " << _index << ":" << fromIndex << " in remote node index: " << _index << ":" << fromNodeEdgeIter.first << "\n"
        << "\tlocal_node: " << fromNode
        << "\tremote_node: " << remoteNode;

    // Note that the struct 'edge_error_info" is just an arbitrary tag name applied to this string, any name can be
    // used for this purpose at each exception decoration site:
    e << boost::error_info<struct edge_error_info,std::string>(oss.str());
    throw;
}
```

  * More details on `boost::error_info` usage:

```c++
catch (illumina::common::ExceptionData& e)
{
    // use a boost error_info type to supplement the current exception message
    e << boost::error_info<struct extra_exception_message,std::string>("FOO");

    //  to further supplement the exception message, change the tag struct to
    // create another boost error_info type
    e << boost::error_info<struct current_candidate_info,std::string>("BAR");

    // Note that repeating any type will result in only the last message being
    // printed to standard error, eg:
    //
    // e << boost::error_info<struct special_message, std::string>("BAR1");
    // e << boost::error_info<struct special_message, std::string>("BAR2");
    //
    // ...would result in only the second message "BAR2", being rended in the final exception message.

    throw;
}
```

  * A more general backup to the above method that works for all exception types is a simple stderr print at the catch
  site. In this case the information will be a bit out of order, but this will get the job done:

```c++
catch (...)
{
    log_os << "Exception caught in align_pos() while realigning segment: "
           << static_cast<int>(r.second) << " of read: " << (*r.first) << "\n";
    throw;
}
```

##### Exception example

The following example shows an exception message with two messages added during stack unwinding using the
boost::error_info mechanism described above (Additional cmdline/version details are added at the end of the
message by the lowest-level catch site for each binary).

```
FATAL_ERROR: 2018-Jan-02 16:27:53 /src/c++/lib/applications/GenerateSVCandidates/SVCandidateAssemblyRefiner.cpp(985): Throw in function void processLargeInsertion(const SVCandidate&, pos_t, pos_t, const GlobalAligner<int>&, const std::vector<unsigned int>&, const std::set<int>&, SVCandidateAssemblyData&, const GSCOptions&)
Dynamic exception type: boost::exception_detail::clone_impl<illumina::common::GeneralException>
std::exception::what: Large insertion alignment procedure produced invalid zero-length alignment target

[runGSC(GSCOptions const&, char const*, char const*)::current_edge_info*] = Exception caught while processing graph edge: edgeinfo locus:node1:node2: 3360:0:0
        node1:LocusNode: GenomeInterval: 19:[44215749,44215797) n_edges: 1 out_count: 18 evidence: [44215637,44215909)
        EdgeTo: 0 out_count: 18
        node1:EndUserGenomeInterval: chr20:44215750-44215797

[SVCandidateProcessor::evaluateCandidate(EdgeInfo const&, SVMultiJunctionCandidate const&, SVCandidateSetData const&, bool, SVEvidenceWriterData&)::assembly_candidate_info*] = Exception caught while attempting to assemble SVCandidate:
        isImprecise?: 1
        forwardTranscriptStrandReadCount: 0 ; reverseTranscriptStrandReadCount: 0
        index candidate:assemblyAlign:assemblySegment: 0:0:0
        Breakend: GenomeInterval: 19:[44215749,44215797) COMPLEX
        SVBreakendLowResEvidence: pair: 0 local_pair: 0 cigar: 0 softclip: 0 semialign: 6 shadow: 0 split_align: 0 unknown: 0

        Breakend: GenomeInterval: 19:[44215749,44215797) UNKNOWN
        SVBreakendLowResEvidence: pair: 0 local_pair: 0 cigar: 0 softclip: 0 semialign: 0 shadow: 0 split_align: 0 unknown: 0



cmdline:        /install/libexec/GenerateSVCandidates --align-stats /MantaWorkflow/workspace/alignmentStats.xml --graph-file /MantaWorkflow/workspace/svLocusGraph.bin --bin-index 197 --bin-count 256 --max-edge-count 10 --min-candidate-sv-size 8 --min-candidate-spanning-count 3 --min-scored-sv-size 50 --ref /Homo_sapiens/NCBI/GRCh38Decoy/Sequence/WholeGenomeFasta/genome.fa --candidate-output-file /MantaWorkflow/workspace/svHyGen/candidateSV.0197.vcf --diploid-output-file /MantaWorkflow/workspace/svHyGen/diploidSV.0197.vcf --min-qual-score 10 --min-pass-qual-score 20 --min-pass-gt-score 15 --edge-runtime-log /MantaWorkflow/workspace/svHyGen/edgeRuntimeLog.0197.txt --edge-stats-log /MantaWorkflow/workspace/svHyGen/edgeStats.0197.xml --align-file /alignedSamples/NA12878/PCRfree/NA12878-PCRFree_S1.bam
version:        1.2.2-15-g34b1b79-dirty
buildTime:      2018-01-03T00:25:46.835456Z
compiler:       g++-5.4.0
```

#### Logging

* The workflow logs through `workflow/Engine.cpp`.
* At the binary (c++) layer, there is no logger at present. Direct all error messaging to `std::cerr`.

### Unit tests

* Unit tests are enabled for a subset of the c++ code
* All tests use the boost unit test framework
* All tests are run with `ctest` and are required to pass
* Unit tests are already enabled for every library "test" subdirectory, additional tests in these directories will be automatically detected
  * Example [svgraph unit tests directory](../../src/c++/lib/svgraph/test)

## IDE support

Little support for any specific IDE is provided, except as made available by cmake generators. IDE-specific configuration files maintained in the project are described below.

### Clion

A subset of code formatting settings which can be imported into Clion are available in the configuration file

`${MANTA_REPO_PATH}/scratch/ideConfiguration/CLion/referenceCodeStyleSettings.xml`

..note that the automated `astyle` formatting settings still define the project defaults, the above configuration simply provides a starting point for CLion which is closer to the project's formatting norms.


## Special Topic Guides

The following items provide more in-depth details on a subsection of the methods/debugging protocol, etc.

* [Alignment Library](alignment.md)
* [Breakend Graph Queries](breakendGraph.md)
* [Debug Single SV](debugSingleSV.md)
* [Debug Full Manta Run](debugSingleSV.md)
* [Manta VCF ID field](ID.md)
* [Test assembler directly from BAM input](testAssembler.md)

