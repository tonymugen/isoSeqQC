# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Build Commands

```sh
# Configure and build (Release)
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build .

# Install (may require root)
cmake --install .

# Build and run tests (adds address+leak sanitizers and _GLIBCXX_ASSERTIONS automatically)
mkdir buildTest && cd buildTest
cmake -DCMAKE_BUILD_TYPE=Test -DBUILD_TESTS=ON ..
cmake --build .
./tests

# Run a single test by name
./tests "Safe BAM reading works"

# Build documentation (requires doxygen and pdflatex)
cd build
cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_DOCS=ON ..
cmake --build .
```

Build types: `Release`, `Debug`, `Profile`, `Test`. `-DBUILD_TESTS=ON` (with any build type) fetches Catch2, builds `tests`, compiles and links all first-party targets with the address/leak sanitizers (when the compiler can link them), and defines `_GLIBCXX_ASSERTIONS` for libstdc++ bounds checks.

## Architecture

This is a C++17 library (`isoseqAln`) and three CLI tools that assess quality of [Iso-Seq](https://www.pacb.com/wp-content/uploads/2018-10-NA-UGM-Iso-Seq-Method.pdf) long-read RNA alignments. htslib is fetched and built automatically by CMake via `ExternalProject_Add`.

**Source layout:**
- `include/` — public headers (`isoseqAlgn.hpp`, `helperFunctions.hpp`); API documentation lives here as Doxygen comments
- `src/` — library implementation (`isoseqAlgn.cpp`, `helperFunctions.cpp`)
- `apps/` — CLI entry points: `exoncoverage.cpp`, `partialmaps.cpp`, `addremaps.cpp`
- `tests/` — Catch2 test suite (`tests.cpp`) and test data (BAM/GFF/SAM files)

All code lives in `namespace isaSpace`.

**Core data flow:**

1. `BAMsafeReader` — wraps htslib BGZF file I/O; temporarily sets the BAM file read-only while open. Observed file deletions were most likely caused by a non-NUL-terminated `bgzf_open` mode string (now fixed); the guard is kept as a precaution
2. `BAMrecord` — parses a primary BAM record plus its local secondary alignments from raw `bam1_t`; exposes CIGAR-based match status vectors and poorly-mapped region detection via a sliding-window BIC change-point algorithm (`ReadMatchWindowBIC`)
3. `ExonGroup` — represents all exons of a gene parsed from GFF3; provides exon coverage quality calculations against a `BAMrecord`
4. `BAMtoGenome` — pairs `BAMrecord` objects with their overlapping `ExonGroup` by streaming both the BAM and GFF together; drives `saveReadCoverageStats()` and `saveUnmappedRegions()` used by `exoncoverage` and `partialmaps`
5. `BAMfile` — loads all primary BAM records for `addremaps`, which merges re-mapped read portions as secondary alignments and rewrites CIGAR strings

**Helper functions** (`helperFunctions.hpp/cpp`) handle GFF parsing (`parseGFF`, `parseGFFline`), CIGAR-to-match-vector conversion, thread range partitioning (`makeThreadRanges`), CLI parsing (`parseCL`, `extractCLinfo`), BAM record manipulation (`unmatchCIGARregion` with its helpers `getCIGARstateVector`, `getCIGARfromState` and `exportModifiedBAMrecord`; `addRemappedSecondaryAlignment`), and BAM writing (`openBGZFtoAppend`, `appendBAMrecords`).

**Parallelism:** `saveReadCoverageStats` and `saveUnmappedRegions` split work using `makeThreadRanges` and `std::thread`. `makeThreadRanges` treats a thread count of zero as one.

**Re-mapping (`partialmaps` → external aligner → `addremaps`):**
- `partialmaps` writes each poorly mapped read portion as a FASTQ record named `<read name>_<start>_<end>` (0-based, end exclusive, in original read orientation). `parseRemappedReadName` splits at the last two underscores and returns an empty `ReadPortion` unless both coordinates are digit-only, fit in `size_t`, and `start < end`.
- `addRemappedSecondaryAlignment` skips a remap whose range is empty or starts at or past the read end, truncates a range that runs past the read end, and skips a remap whose CIGAR query length differs from the range length. It pads the remap CIGAR with soft clips for the rest of the read; the clips are swapped when the primary and remap strands differ.
- The `--remap-cutoff` / `remapAlignedFractionCutoff` value is an aligned fraction, not identity: (M + =) / (M + I + S + = + X) over the remap's own CIGAR, excluding the added flanking clips. `M` counts mismatches as matches.
- `unmatchCIGARregion` sets leading and trailing hard clips aside, edits the rest, and puts them back on the outside of the soft clips.

**GFF parsing (`parseGFF`):** an mRNA starts a gene, keyed by its `Parent` attribute; consecutive mRNAs sharing a `Parent` are merged into one gene, and an mRNA without a `Parent` is dropped. Exons are kept only if they follow an mRNA on the same chromosome; genes with no exons are dropped. Comment, empty and short lines are skipped. The `ExonGroup` constructor skips exons with unparsable coordinates, a start below 1, or start > end.

**Other edge-case rules:** `getSequenceAndQuality` clamps the interval to the read (an inverted or out-of-range interval gives empty strings). `getPeaks`/`getValleys` count values equal to the threshold and always end with the `cend()` sentinel.

## Code Style

- Compiler warnings are treated strictly (Wall, Wextra, Wconversion, Wpedantic, Wshadow, etc. — see `CMakeLists.txt`)
- `clang-tidy` is configured via `.clang-tidy` (most checks enabled; excludes abseil, boost, google, llvm, and a few others)
  - Because `.clang-tidy` enables `*`, aliased checks report the same issue under each name. A targeted `NOLINT` must list every alias, e.g. `// NOLINT(misc-static-assert,cert-dcl03-c)`
  - `misc-static-assert` flags every runtime `assert()` with glibc 2.44 (a false positive caused by glibc's macro expansion); these cannot become `static_assert`
- Use `[[nodiscard]]` on all functions returning values that should not be ignored
- Custom deleters (`BAMheaderDeleter`, `BAMrecordDeleter`, `BGZFhandleDeleter`) wrap htslib raw pointers into `std::unique_ptr`
- Positions: read positions are 0-based, reference/GFF positions are 1-based throughout
- All variable and function names are in camelCase except for `main`. Class and struct names are always capitalized.
- when a closing parenthesis is immediately followed by another, insert a space before and after the internal function call
