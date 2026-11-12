/*
 * Copyright (c) 2024-2025 Anthony J. Greenberg and Rebekah Rogers
 *
 * Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
 * THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
 * BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER
 * IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
 * THE POSSIBILITY OF SUCH DAMAGE.
 */

/// Genomic analyses helper functions
/** \file
 * \author Anthony J. Greenberg and Rebekah Rogers
 * \copyright Copyright (c) 2024 Anthony J. Greenberg and Rebekah Rogers
 * \version 0.2
 *
 * Definitions of class-external functions needed by genomic analyses.
 *
 */

#pragma once

#include <memory>
#include <array>
#include <string>
#include <utility> // for std::pair
#include <vector>

#include "sam.h"

#include "isoseqAlgn.hpp"

namespace isaSpace {
	/** \brief Number of GFF file fields */
	constexpr size_t nGFFfields{9UL};
	/** \brief Alias for BAM record and exon group pair vector */
	using bamGFFvector = std::vector< std::pair<BAMrecord, ExonGroup> >;

	/** \brief Extract a name 
	 *
	 * Extract a token name from GFF attributes.
	 *
	 * \param[in] tokenAndAttrList field token and the list of attributes
	 */
	[[nodiscard]] std::string extractAttributeName(const TokenAttibuteListPair &tokenAndAttrList);

	/** \brief Extract parent name
	 *
	 * Extract the value of the `Parent=` attribute from the provided GFF attribute string.
	 *
	 * \param[in] attributeString GFF attribute string
	 * \return parent name
	 */
	[[nodiscard]] std::string extractParentName(const std::string &attributeString);

	/** \brief Test for range overlap
	 *
	 * The first position in each range need not be before the second in the same range.
	 *
	 * \param[in] range1 first range
	 * \param[in] range2 second range
	 * \return `true` if there is overlap
	 */
	[[nodiscard]] bool rangesOverlap(const std::pair<hts_pos_t, hts_pos_t> &range1, const std::pair<hts_pos_t, hts_pos_t> &range2) noexcept;

	/** \brief Parse a GFF line into fields
	 *
	 *
	 * Places `FAIL` in the first element if the number of fields is not `nGFFfields` as required by the GFF specification.
	 *
	 * \param[in] gffLine one line of a GFF file
	 * \return each GFF field in a separate element
	 */
	[[nodiscard]] std::array<std::string, nGFFfields> parseGFFline(const std::string &gffLine);

	/** \brief Parse a GFF file
	 *
	 * Extract exons from a GFF file and group them by gene and chromosome/linkage group.
	 * The map keys are linkage groups, scaffolds, or chromosomes plus strand ID.
	 * Exons belong to the gene named by the `Parent` attribute of the closest preceding mRNA line.
	 * Exons that either precede the first mRNA, follow an mRNA without a `Parent` attribute,
	 * or are on a different chromosome from their mRNA are dropped, as are genes without exons.
	 * Comment lines, empty lines, and lines with fewer than nine tab-separated fields are skipped.
	 *
	 * \param[in] gffFileName GFF file name
	 * \return collection of exon group vectors by chromosome and strand
	 */
	[[nodiscard]] std::unordered_map< std::string, std::vector<ExonGroup> > parseGFF(const std::string &gffFileName);

	/** \brief Identify peaks in numerical data 
	 *
	 * Returns iterators to the maximal elements of each run of values at or above the provided threshold.
	 * The first of equal maximal values is returned.
	 * Last element is the `const_iterator` to the end of the vector unless it is empty, and is the only element if there are no peaks.
	 *
	 * \param[in] values vector of values
	 * \param[in] threshold value that must be reached for a peak call
	 * \return vector of iterators to peak elements
	 *
	 */
	[[nodiscard]] std::vector<std::vector<float>::const_iterator> getPeaks(const std::vector<float> &values, const float &threshold);

	/** \brief Identify valleys in numerical data 
	 *
	 * Returns iterators to the minimal elements of each run of values at or below the provided threshold.
	 * The first of equal minimal values is returned.
	 * Last element is the `const_iterator` to the end of the vector unless it is empty, and is the only element if there are no valleys.
	 *
	 * \param[in] values vector of values
	 * \param[in] threshold value that the valley values must not exceed
	 * \return vector of iterators to valley elements
	 *
	 */
	[[nodiscard]] std::vector<std::vector<float>::const_iterator> getValleys(const std::vector<float> &values, const float &threshold);

	/** \brief Returns a vector with CIGAR state for each read position
	 *
	 * The returned vector can be longer than the read.
	 * Positions that are present only in the reference are included.
	 *
	 * \param[in] bamRecord the BAM record with the CIGAR field to convert
	 * \return vector with a CIGAR state per read or reference position
	 *
	 */
	[[nodiscard]] std::vector<uint32_t> getCIGARstateVector(const std::unique_ptr<bam1_t, BAMrecordDeleter> &bamRecord);

	/** \brief Convert a per-position CIGAR state vector range to a CIGAR vector
	 *
	 * \param[in] begin start iterator into a CIGAR state vector
	 * \param[in] end iterator to one past the end of a CIGAR state vector
	 * \return a CIGAR vector
	 */
	[[nodiscard]] std::vector<uint32_t> getCIGARfromState(const std::vector<uint32_t>::const_iterator &begin, const std::vector<uint32_t>::const_iterator &end);

	/** \brief Read match status along the reference
	 *
	 * Parses CIGAR to track read (query) match/mismatch (1.0 for match, 0.0 for mismatch) status along the reference.
	 * Insertions in the read are ignored.
	 * The vector start begins at the position closest to the first exon start regardless of strand.
	 *
	 * \param[in] cigar CIGAR vector
	 * \return vector of match status
	 */
	[[nodiscard]] std::vector<float> getReferenceMatchStatus(const std::vector<uint32_t> &cigar);

	/** \brief Extract exon coverage statistics for a read 
	 *
	 * \param[in] readAndExons read alignment with the corresponding exon group
	 * \return exon coverage object
	 */
	[[nodiscard]] ReadExonCoverage getExonCoverageStats(const std::pair<BAMrecord, ExonGroup> &readAndExons);

	/** \brief Convert `ReadExonCoverage` to string
	 *
	 * \param[in] readRecord individual read record
	 * \param[in] separator field separator
	 * \return `std::string` with the read record elements, without a new line at the end
	 */
	[[nodiscard]] std::string stringifyExonCoverage(const ReadExonCoverage &readRecord, char separator = '\t');

	/** \brief Produce a string from a range of read alignments
	 *
	 * \param[in] begin start iterator
	 * \param[in] end end iterator
	 * \return string with coverage information
	 */
	[[nodiscard]] std::string stringifyAlignmentRange(const bamGFFvector::const_iterator &begin, const bamGFFvector::const_iterator &end);
	/** \brief Produce a string of poorly aligned region statistics from an alignment range 
	 *
	 * Only saves information from reads that have poorly mapped regions, potentially multiple per read.
	 *
	 * \param[in] begin start iterator
	 * \param[in] end end iterator
	 * \param[in] windowParameters sliding window parameters
	 * \return string with coverage information
	 */
	[[nodiscard]] std::string stringifyUnmappedRegions(const bamGFFvector::const_iterator &begin, const bamGFFvector::const_iterator &end, const BinomialWindowParameters &windowParameters);
	/** \brief Produce a string of poorly aligned region statistics and corresponding FASTQ records from an alignment range 
	 *
	 * Only saves information from reads that have poorly mapped regions, potentially multiple per read.
	 *
	 * \param[in] begin start iterator
	 * \param[in] end end iterator
	 * \param[in] windowParameters sliding window parameters
	 * \return strings with coverage information (`.first`) and FASTQ (`.second`)
	 */
	[[nodiscard]] std::pair<std::string, std::string> getUnmappedRegionsAndFASTQ(const bamGFFvector::const_iterator &begin, const bamGFFvector::const_iterator &end, const BinomialWindowParameters &windowParameters);

	/** \brief Extract original read name and coordinates
	 *
	 * The remapped read names are original names, with `_`-separated start and end coordinates.
	 * Underscores in the original read name are allowed.
	 * Returns an empty object if the coordinates are absent or invalid:
	 * each must be a non-empty string of digits, and the start must be smaller than the end.
	 *
	 * \param[in] remappedReadName re-mapped read portion name
	 * \return original read name and segment coordinates
	 */
	[[nodiscard]] ReadPortion parseRemappedReadName(const std::string &remappedReadName);
	/** \brief Export a BAM record with a new CIGAR
	 *
	 * \param[in] oldBAMrecord BAM record to be modified
	 * \param[in] newName new record name
	 * \param[in] newReferenceStart new reference start position (can change if the first CIGAR field is modified)
	 * \param[in] newCIGAR new CIGAR vector
	 *
	 * \return new BAM record
	 */
	[[nodiscard]] std::unique_ptr<bam1_t, BAMrecordDeleter> exportModifiedBAMrecord(
		const std::unique_ptr<bam1_t, BAMrecordDeleter> &oldBAMrecord, const std::string &newName, const hts_pos_t &newReferenceStart, const std::vector<uint32_t> &newCIGAR);
	/** \brief Modify the BAM CIGAR string to erase alignment in a range 
	 *
	 * Substitute operations in a BAM record within the given range with non-matching operations:
	 * mismatch, soft clip, insertion to the reference, or reference skip.
	 * A range at either end of the read becomes a soft clip, with any adjacent deletions or reference skips removed;
	 * the alignment start is moved accordingly.
	 * In an internal range, insertions are grouped at the start, followed by mismatches,
	 * followed by all deletions and reference skips (including any immediately after the range) combined into a single reference skip,
	 * so that the reference positions of the alignment after the range are unchanged.
	 * Hard clips are kept at the ends of the new CIGAR, outside any soft clip that a range at a read end becomes.
	 *
	 * \param[in] modRange modification range
	 * \param[in] bamRecord BAM record to be modified
	 * \return BAM record with the CIGAR vector replaced
	 */
	[[nodiscard]] std::unique_ptr<bam1_t, BAMrecordDeleter> unmatchCIGARregion(const ReadPortion &modRange, const std::unique_ptr<bam1_t, BAMrecordDeleter> &bamRecord);
	/** \brief Add a re-mapped secondary alignment
	 *
	 * Add a read portion remap as a secondary alignment to a vector of BAM records.
	 * Only remaps that pass the aligned fraction threshold are added.
	 * The aligned fraction is the share of the remapped portion's bases in `M` or `=` CIGAR operations;
	 * bases in insertions, mismatches (`X`), and soft clips count against it.
	 * The remap is also skipped if the read range is empty or starts at or past the end of the original read.
	 * A read range that starts inside the read but extends past its end is truncated at the read end.
	 * The remap is then skipped if its query length differs from the (truncated) read range length.
	 * The remapped portion is flanked by soft clips covering the rest of the read.
	 * Because the read range is along the primary alignment and the remapped portion is in the original read orientation,
	 * the leading and trailing soft clips are swapped when the primary and the remap are on a different strand from the primary.
	 *
	 * \param[in] newRecordHeader header corresponding to the re-mapped record
	 * \param[in] newRecord remapped BAM record
	 * \param[in] remapInfo original name and read segment range
	 * \param[in] originalHeader header corresponding to the original record
	 * \param[in] remapAlignedFractionCutoff minimum aligned fraction of the remapped read portion
	 * \param[in,out] readMapVector vector of alignments of a read, first element is the primary alignment
	 */
	void addRemappedSecondaryAlignment(
			const std::unique_ptr<sam_hdr_t, BAMheaderDeleter> &newRecordHeader, const std::unique_ptr<bam1_t, BAMrecordDeleter> &newRecord, const ReadPortion &remapInfo,
			const std::unique_ptr<sam_hdr_t, BAMheaderDeleter> &originalHeader, const float &remapAlignedFractionCutoff, std::vector< std::unique_ptr<bam1_t, BAMrecordDeleter> > &readMapVector);

	/** \brief Open a BGZF file handle for appending
	 *
	 * Opens a handle to the BAM file for appending, deleting the original if it exists.
	 *
	 * \param[in] bamFileName BAM file name
	 */
	[[nodiscard]] std::unique_ptr<BGZF, BGZFhandleDeleter> openBGZFtoAppend(const std::string &bamFileName);

	/** \brief Append BAM records to a file
	 *
	 * Writes all alignments of each read in the order of `readNamesWithPositions`.
	 * Returns a vector with names of reads that failed to be written, one entry per failed alignment.
	 * The `bamRecords` variable typically contains data for a chromosome/reference.
	 *
	 * \param[in] outputBAMfile BAM file handle to append
	 * \param[in] readNamesWithPositions read name/position pair vector
	 * \param[in] bamRecords collection of BAM records indexed by read names
	 * \return  vector with names of reads that failed to be written
	 */
	[[nodiscard]] std::vector<std::string> appendBAMrecords(
		const std::unique_ptr<BGZF, BGZFhandleDeleter> &outputBAMfile,
		const std::vector< std::pair<std::string, hts_pos_t> > &readNamesWithPositions,
		const std::unordered_map< std::string, std::vector< std::unique_ptr<bam1_t, BAMrecordDeleter> > > &bamRecords);

	/** \brief Make per-thread alignment record/annotation vector ranges
	 *
	 * Constructs a vector of iterator pairs bracketing chunks of a vector to be processed in parallel.
	 * Chunks are contiguous, cover the whole vector, and differ in size by at most one, with larger chunks first.
	 * Chunks are empty if there are more threads than elements. A thread count of zero is treated as one.
	 *
	 * \param[in] targetVector the vector to be processed
	 * \param[in] threadCount number of threads
	 *
	 * \return vector of iterator pairs for each thread
	 */
	[[nodiscard]] std::vector< std::pair<bamGFFvector::const_iterator, bamGFFvector::const_iterator> > 
		makeThreadRanges(const bamGFFvector &targetVector, const size_t &threadCount);

	/** \brief Command line parser
	 *
	 * Maps flags to values. Flags assumed to be of the form `--flag-name value`.
	 *
	 * \param[in] argc size of the `argv` array
	 * \param[in] argv command line input array
	 * \return map of tags to values
	 */
	[[nodiscard]] std::unordered_map<std::string, std::string> parseCL(int &argc, char **argv);

	/** \brief Extract parameters from parsed command line interface flags
	 *
	 * Extracts needed variable values, indexed by `std::string` encoded variable names.
	 *
	 * \param[in] parsedCLI flag values parsed from the command line
	 * \param[out] intVariables indexed `int` variables for use by `main()`
	 * \param[out] floatVariables indexed `float` variables for use by `main()`
	 * \param[out] stringVariables indexed `std::string` variables for use by `main()`
	 */
	void extractCLinfo(const std::unordered_map<std::string, std::string> &parsedCLI,
			std::unordered_map<std::string, int> &intVariables,
			std::unordered_map<std::string, float> &floatVariables,
			std::unordered_map<std::string, std::string> &stringVariables);
}
