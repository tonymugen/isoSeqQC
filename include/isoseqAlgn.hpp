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

/// Read isoSeq alignments and compare to genome annotations
/** \file
 * \author Anthony J. Greenberg and Rebekah Rogers
 * \copyright Copyright (c) 2024 Anthony J. Greenberg and Rebekah Rogers
 * \version 0.2
 *
 * Interface definitions of classes that take `.bam` files with isoSeq alignments and identify potential fused transcripts.
 *
 */

#pragma once

#include <memory>
#include <utility>
#include <vector>
#include <array>
#include <set>
#include <unordered_map>
#include <string>
#include <filesystem>

#include "sam.h"
#include "bgzf.h"

namespace isaSpace {
	struct BamAndGffFiles;
	struct StatsAndFastqFiles;
	struct TokenAttibuteListPair;
	struct MappedReadInterval;
	struct MappedReadMatchStatus;
	struct BinomialWindowParameters;
	struct ReadExonCoverage;
	struct ReadPortion;
	struct BAMsecondary;
	struct BAMheaderDeleter;
	struct BAMrecordDeleter;
	struct BGZFhandleDeleter;
	class  BAMsafeReader;
	class  ExonGroup;
	class  ReadMatchWindowBIC;
	class  BAMrecord;
	class  BAMtoGenome;
	class  BAMfile;

	/** \brief BAM and GFF file name pair */
	struct BamAndGffFiles {
		/** \brief BAM file name */
		std::string bamFileName;
		/** \brief GFF file name */
		std::string gffFileName;
	};
	/** \brief Mismatch statistics and FASTQ file name pair */
	struct StatsAndFastqFiles {
		/** \brief Statistics file name */
		std::string statsFileName;
		/** \brief FASTQ file name */
		std::string fastqFileName;
	};
	/** \brief Token name and GFF attribute list pair */
	struct TokenAttibuteListPair {
		/** \brief GFF token name */
		std::string tokenName;
		/** \brief Attribute list */
		std::vector<std::string> attributeList;
	};
	/** \brief Delineates an interval in a mapped read 
	 *
	 * Provides a start and end of a read interval and corresponding
	 * positions on the reference.
	 */
	struct MappedReadInterval {
		/** \brief Base-0 start position on the read */
		hts_pos_t readStart{-1};
		/** \brief Base-0 end position on the read */
		hts_pos_t readEnd{-1};
		/** \brief Base-1 start position on the reference */
		hts_pos_t referenceStart{-1};
		/** \brief Base-1 end position on the reference */
		hts_pos_t referenceEnd{-1};
	};
	/** \brief Read match and map start */
	struct MappedReadMatchStatus {
		/** \brief Map start */
		hts_pos_t mapStart{-1};
        /** \brief Match status vector */
		std::vector<float> matchStatus;
	};
	/** \brief Binomial window parameters */
	struct BinomialWindowParameters {
		/** \brief Probability of success up to this window */
		float currentProbability{0.0F};
		/** \brief Probability of success to consider as an alternative 
		 *
		 * Test for a switch to this probability when assessing evidence for a change point 
		 * between mapped and unmapped regions of a read.
		 */
		float alternativeProbability{0.0F};
		/** \brief Minimum difference in BIC between windows with current and alternative probabilities */
		float bicDifferenceThreshold{0.0F};
		/** \brief Window size */
		std::vector< std::pair<float, hts_pos_t> >::difference_type windowSize{0};
	};
	/** \brief Exons covered by a read
	 *
	 * For a given alignment, stores information on exons covered by the read.
	 * All positions are 1-based, indexes are 0-based.
	 */
	struct ReadExonCoverage {
		/** \brief Chromosome name 
		 * 
		 * This can also be a linkage group or scaffold name,
		 * as listed in the GFF file in the `seqid` column.
		 */
		std::string chromosomeName;
		/** \brief Read name */
		std::string readName;
		/** \brief Alignment start
		 *
		 * Base-1 position of the read start from the primary alignment.
		 * Never larger than `alignmentEnd` regardless of strand.
		 */
		hts_pos_t alignmentStart{0};
		/** \brief Alignment end
		 *
		 * Base-1 position of the read end from the primary alignment.
		 * Never smaller than `alignmentStart` regardless of strand.
		 */
		hts_pos_t alignmentEnd{0};
		/** \brief Best alignment start
		 *
		 * Base-1 position of the earliest read start from the primary and all good secondary alignments.
		 * Never larger than `bestAlignmentEnd` regardless of strand.
		 */
		hts_pos_t bestAlignmentStart{0};
		/** \brief Best alignment end
		 *
		 * Base-1 position of the latest read end from the primary and all good secondary alignments.
		 * Never smaller than `bestAlignmentStart` regardless of strand.
		 */
		hts_pos_t bestAlignmentEnd{0};
		/** \brief Length of the soft clip at read start
		 *
		 * End of the CIGAR string if the read is reverse-complemented.
		 * Set to 0 if there is no soft clip.
		 */
		uint32_t firstSoftClipLength{0};
		/** \brief Number of secondary alignments */
		uint16_t nSecondaryAlignments{0};
		/** \brief Number of good secondary alignments 
		 *
		 * Secondary alignments that are on the same strand as
		 * the primary and overlap the same gene.
		 */
		uint16_t nGoodSecondaryAlignments{0};
		/** \brief Number of locally mapping reverse-complemented reads 
		 *
		 * Number of alignments on the opposite strand from the 
		 * primary that overlap the same gene as the primary.
		 */
		uint16_t nLocalReversedAlignments{0};
		/** \brief Number of exons */
		uint16_t nExons{0};
		/** \brief Gene name
		 *
		 * Set to `no_overlap` or `past_last_mRNA` if there is no
		 * gene in the GFF file that overlaps the alignment.
		 */
		std::string geneName;
		/** \brief Strand ID
		 *
		 * Must be `+` or `-`.
		 */
		char strand{'+'};
		/** \brief First exon length 
		 *
		 * Actual first exon, last in the sequence if the strand is negative.
		 */
		hts_pos_t firstExonLength{-1};
		/** \brief First exon start
		 *
		 * Base-1 position of the first exon start from the GFF file.
		 * End of the last exon if the strand negative.
		 */
		hts_pos_t firstExonStart{-1};
		/** \brief Last exon end
		 *
		 * Base-1 position of the last exon end from the GFF file.
		 * Start of the first exon if the strand negative.
		 */
		hts_pos_t lastExonEnd{-1};
		/** \brief Exon coverage scores
		 *
		 * Fraction of reference bases in each exon covered by a matching base
		 * in the read from the primary alignment.
		 */
		std::vector<float> exonCoverageScores;
		/** \brief Best exon coverage scores
		 *
		 * Fraction of reference bases in each exon covered by a matching base
		 * in the read from the best alignment for that exon among all alignments for the read.
		 */
		std::vector<float> bestExonCoverageScores;
	};
	/** \brief Read portion for re-mapping */
	struct ReadPortion {
		/** \brief Base-0 read start */
		size_t start{0};
		/** \brief Base-0 one past the read end */
		size_t end{0};
		/** \brief Original read name */
		std::string originalName;
	};
	/** \brief BAM secondary alignment
	 *
	 * Only secondary alignments on the same reference.
	 */
	struct BAMsecondary {
		/** \brief Base-1 map start position on the reference */
		hts_pos_t mapStart{-1};
		/** \brief Base-1 map end position on the reference */
		hts_pos_t mapEnd{-1};
		/** \brief Is it the same strand as the primary? */
		bool sameStrandAsPrimary{false};
		/** \brief CIGAR string */
		std::vector<uint32_t> cigar;
	};
	/** \brief BAM header pointer deleter */
	struct BAMheaderDeleter {
		/** \brief Functor operator
		 *
		 * \param[in] header pointer to the header
		 */
		void operator()(sam_hdr_t *header) const { sam_hdr_destroy(header); }
	};
	/** \brief BAM record pointer deleter */
	struct BAMrecordDeleter {
		/** \brief Functor operator
		 *
		 * \param[in] bamRecord pointer to a BAM record
		 */
		void operator()(bam1_t *bamRecord) const { bam_destroy1(bamRecord); }
	};
	/** \brief BGZF handle pointer deleter */
	struct BGZFhandleDeleter {
		/** \brief Functor operator
		 *
		 * \param[in] bgzfHandle pointer to a BGZF handle
		 */
		void operator()(BGZF *bgzfHandle) const { bgzf_close(bgzfHandle); }
	};

	/** \brief BAM file safe reader
	 *
	 * Temporarily sets read-only on the BAM file while reading from it.
	 * This is to guarantee that no bug in the code can delete a user's data.
	 * Restores permissions after closing.
	 */
	class BAMsafeReader {
	public:
		/** \brief Default constructor */
		BAMsafeReader() = default;
		/** \brief Constructor with file name
		 *
		 * \param[in] bamFileName BAM file name
		 */
		BAMsafeReader(const std::string &bamFileName);
		/** \brief Copy constructor
		 *
		 * \param[in] toCopy object to copy
		 */
		BAMsafeReader(const BAMsafeReader &toCopy) = delete;
		/** \brief Copy assignment operator
		 *
		 * \param[in] toCopy object to copy
		 * \return `BAMsafeReader` object
		 */
		BAMsafeReader& operator=(const BAMsafeReader &toCopy) = delete;
		/** \brief Move constructor
		 *
		 * \param[in] toMove object to move
		 */
		BAMsafeReader(BAMsafeReader &&toMove) noexcept {
			*this = std::move(toMove);
		};
		/** \brief Move assignment operator
		 *
		 * \param[in] toMove object to move
		 * \return `BAMsafeReader` object
		 */
		BAMsafeReader& operator=(BAMsafeReader &&toMove) noexcept;
		/** \brief Destructor */
		~BAMsafeReader();

		/** \brief Get BAM header 
		 *
		 * Returns a pointer to a copy of the stored BAM header.
		 *
		 * \return pointer to a copy of the header
		 */
		[[nodiscard]] std::unique_ptr<sam_hdr_t, BAMheaderDeleter> getHeaderCopy() const;
		/** \brief Get the next BAM record 
		 *
		 * Returns a pointer to the next BAM record in the file and number of bytes read.
		 * The byte count can also be used to test for read success.
		 *
		 * \return BAM header pointer and byte count
		 */
		[[nodiscard]] std::pair<std::unique_ptr<bam1_t, BAMrecordDeleter>, int32_t> getNextRecord();
	private:
		/** \brief Release the file
		 *
		 * Restores the original file permissions, closes the file handle, and clears the stored header and file name.
		 * Safe to call on an object with no open file.
		 */
		void releaseFile_() noexcept;
		/** \brief BAM file handle */
		BGZF *fileHandle_{nullptr};
		/** \brief BAM header */
		std::unique_ptr<sam_hdr_t, BAMheaderDeleter> headerUPointer_{nullptr};
		/** \brief BAM file name */
		std::string fileName_;
		/** \brief Original BAM file permissions */
		std::filesystem::perms initialPermissions_{std::filesystem::perms::none};
	};
	/** \brief Group of exons from the same gene
	 *
	 * Gathers exons belonging to all transcripts of a gene.
	 */
	class ExonGroup {
	public:
		/** \brief Default constructor */
		ExonGroup() = default;
		/** \brief Constructor with lines from a GFF file 
		 *
		 * The exon set is ordered by the exon starts.
		 * The first exon can be the first or the last, depending on the strand.
		 * The strand is assumed positive, unless explicitly specified as negative by passing the `-` character.
		 *
		 * \param[in] geneName gene name
		 * \param[in] strand mRNA strand
		 * \param[in] exonSet set of exons from the same gene
		 */
		ExonGroup(std::string geneName, const char strand, std::set< std::pair<hts_pos_t, hts_pos_t> > &exonSet);
		/** \brief Constructor with exon lines from a GFF file
		 *
		 * Uses lines exon from a GFF file that belong to the same gene.
		 * Lines with fewer than nine fields, with start or end positions that are not positive integers,
		 * or with the start after the end are skipped. Duplicate exons are kept once.
		 *
		 * \param[in] geneName gene name
		 * \param[in] strand mRNA strand
		 * \param[in] exonLinesFomGFF GFF file exon lines
		 */
		ExonGroup(std::string geneName, const char strand, const std::vector<std::string> &exonLinesFomGFF);
		/** \brief Copy constructor
		 *
		 * \param[in] toCopy object to copy
		 */
		ExonGroup(const ExonGroup &toCopy) = default;
		/** \brief Copy assignment operator
		 *
		 * \param[in] toCopy object to copy
		 * \return `ExonGroup` object
		 */
		ExonGroup& operator=(const ExonGroup &toCopy) = default;
		/** \brief Move constructor
		 *
		 * \param[in] toMove object to move
		 */
		ExonGroup(ExonGroup &&toMove) noexcept = default;
		/** \brief Move assignment operator
		 *
		 * \param[in] toMove object to move
		 * \return `ExonGroup` object
		 */
		ExonGroup& operator=(ExonGroup &&toMove) noexcept = default;
		/** \brief Destructor */
		~ExonGroup() = default;

		/** \brief Is the object empty?
		 *
		 * \return true is the object has no exons
		 */
		[[nodiscard]] bool empty() const noexcept { return exonRanges_.empty(); };
		/** \brief Report the gene name 
		 *
		 * \return gene name
		 */
		[[nodiscard]] std::string geneName() const { return geneName_; };
		/** \brief Number of exons in the gene 
		 *
		 * \return number of exons
		 */
		[[nodiscard]] size_t nExons() const noexcept { return exonRanges_.size(); };
		/** \brief Strand ID
		 *
		 * \return strand ID (`+` or `-`)
		 */
		[[nodiscard]] char strand() const noexcept { return isNegativeStrand_ ? '-' : '+'; };
		/** \brief Range covered by a given exon
		 *
		 * \param[in] idx exon index
		 * \return the exon start and end nucleotide position pair
		 */
		[[nodiscard]] std::pair<hts_pos_t, hts_pos_t> at(const size_t &idx) const {return exonRanges_.at(idx);};
		/** \brief Gene span 
		 *
		 * Returns the position span of the gene.
		 * First element of the pair is always smaller than the last
		 * regardless of the strand.
		 *
		 * \return first and last nucleotide position (1-based) of the gene
		 */
		[[nodiscard]] std::pair<hts_pos_t, hts_pos_t> geneSpan() const noexcept;
		/** \brief First exon span 
		 *
		 * Returns the position of the first exon, depends on the strand.
		 * First position is always smaller than the second regardless of strand,
		 * in keeping with the GFF3 specification.
		 *
		 * \return first exon nucleotide position pair (1-based)
		 */
		[[nodiscard]] std::pair<hts_pos_t, hts_pos_t> firstExonSpan() const noexcept;
		/** \brief First exon length
		 *
		 * \return first exon length
		 */
		[[nodiscard]] hts_pos_t firstExonLength() const noexcept;
		/** \brief Index of the first exon after a given position
		 * 
		 * 0-based index of the first exon found entirely after the given position.
		 * Equal to the index of the last exon if the position is after the last exon.
		 *
		 * \param[in] position genome position to test
		 * \return index of the first exon after the given position
		 */
		[[nodiscard]] uint32_t firstExonAfter(const hts_pos_t &position) const noexcept;
		/** \brief Index of the first exon overlapping a given position
		 * 
		 * 0-based index of the first exon found at least partially after the given position.
		 * Equal to the index of the last exon if the position is after the last exon.
		 *
		 * \param[in] position genome position to test
		 * \return index of the first exon overlapping the given position
		 */
		[[nodiscard]] uint32_t firstOverlappingExon(const hts_pos_t &position) const noexcept;
		/** \brief Index of the last exon before a given position
		 * 
		 * 0-based index of the last exon found entirely before the given position.
		 * Equal to the index of the last exon if the position is after the last exon.
		 *
		 * \param[in] position genome position to test
		 * \return index of the last exon before the given position
		 */
		[[nodiscard]] uint32_t lastExonBefore(const hts_pos_t &position) const noexcept;
		/** \brief Index of the last exon overlapping a given position
		 * 
		 * 0-based index of the last exon found at least before after the given position.
		 * Equal to the index of the last exon if the position is after the last exon.
		 *
		 * \param[in] position genome position to test
		 * \return index of the last exon overlapping the given position
		 */
		[[nodiscard]] uint32_t lastOverlappingExon(const hts_pos_t &position) const noexcept;
		/** \brief First intron span
		 *
		 * Smaller value first regardless of strand, but the intron is always the first in the gene,
		 * last in the sequence if the strand is negative.
		 * If there is only one exon, the start and end are reported as `-1`.
		 *
		 * \return first intron start and end positions
		 */
		[[nodiscard]] std::pair<hts_pos_t, hts_pos_t> getFirstIntronSpan() const;
		/** \brief Get read coverage quality per exon 
		 *
		 * Use CIGAR information to extract alignment quality for each exon.
		 * Quality is the fraction of reference nucleotides covered by aligned read bases.
		 *
		 * \param[in] alignment BAM alignment record
		 * \return vector of alignment qualities, one per exon
		 *
		 */
		[[nodiscard]] std::vector<float> getExonCoverageQuality(const BAMrecord &alignment) const;
		/** \brief Get best read coverage quality per exon 
		 *
		 * Use CIGAR information, adding local secondary alignments, to extract alignment quality for each exon.
		 * Quality is the fraction of reference nucleotides covered by aligned read bases.
		 *
		 * \param[in] alignment BAM alignment record
		 * \return vector best alignment qualities, one per exon
		 *
		 */
		[[nodiscard]] std::vector<float> getBestExonCoverageQuality(const BAMrecord &alignment) const;
	private:
		/** \brief Index of the strand ID field */
		static const size_t strandIDidx_;
		/** \brief GFF delimiter character */
		static const char   gffDelimiter_;
		/** \brief Index of exon start field */
		static const size_t spanStart_;
		/** \brief Index of exon end field */
		static const size_t spanEnd_;
		/** \brief Gene name */
		std::string geneName_;
		/** \brief Is the mRNA on the negative strand? */
		bool isNegativeStrand_{false};
		/** \brief Start and end positions of each exon in order
		 *
		 * `hts_pos_t` is `int64_t`
		 */
		std::vector< std::pair<hts_pos_t, hts_pos_t> > exonRanges_;
	};

	/** \brief Binomial BIC for a read window
	 *
	 * Estimates of the Bayesian information criterion for a window of the read-centric match status vector.
	 * The BIC compares the model with the same success probability as the previous window to a change.
	 * The success probabilities reflect identity between unrelated or matching sequences.
	 */
	class ReadMatchWindowBIC {
	public:
		/** \brief Default constructor */
		ReadMatchWindowBIC() = default;
		/** \brief Constructor with a read match vector window 
		 *
		 * \param[in] windowBegin start of a read match status vector
		 * \param[in] windowParameters binomial probability parameters of the window
		 */
		ReadMatchWindowBIC(const std::vector< std::pair<float, hts_pos_t> >::const_iterator &windowBegin, const BinomialWindowParameters &windowParameters) :
			leftProbability_{windowParameters.currentProbability},
			rightProbability_{windowParameters.alternativeProbability},
			kSuccesses_{calculateKsuccesses_(windowBegin, windowParameters)},
			nTrials_{static_cast<float>(windowParameters.windowSize)} {};
		/** \brief Copy constructor
		 *
		 * \param[in] toCopy object to copy
		 */
		ReadMatchWindowBIC(const ReadMatchWindowBIC &toCopy) = default;
		/** \brief Copy assignment operator
		 *
		 * \param[in] toCopy object to copy
		 * \return `ReadMatchWindowBIC` object
		 */
		ReadMatchWindowBIC& operator=(const ReadMatchWindowBIC &toCopy) = default;
		/** \brief Move constructor
		 *
		 * \param[in] toMove object to move
		 */
		ReadMatchWindowBIC(ReadMatchWindowBIC &&toMove) noexcept = default;
		/** \brief Move assignment operator
		 *
		 * \param[in] toMove object to move
		 * \return `ReadMatchWindowBIC` object
		 */
		ReadMatchWindowBIC& operator=(ReadMatchWindowBIC &&toMove) noexcept = default;
		/** \brief Destructor */
		~ReadMatchWindowBIC() = default;

		/** \brief Get BIC difference 
		 *
		 * Reports the BIC difference between the model with the same mapping quality
		 * as the previous window and a model with a switch to a different quality.
		 *
		 * \return evidence for a switch in mapping quality
		 */
	 	[[nodiscard]] float getBICdifference() const noexcept;
	private:
		/** \brief Success probability for the previous window */
		float leftProbability_{0.0F};
		/** \brief Potential success probability for the current window 
		 *
		 * If the `leftProbability_` corresponds to an unmapped region,
		 * takes the value of the mapped region probability and vice versa.
		 */
		float rightProbability_{0.0F};
		/** \brief Read to reference match count */
		float kSuccesses_{0.0F};
		/** \brief Window size */
		float nTrials_{0.0F};

		/** \brief Initializer for `kSuccesses_`
		 *
		 * \param[in] windowBegin start of a read match status vector
		 * \param[in] windowParameters binomial probability parameters of the window
		 */
		[[nodiscard]] static float calculateKsuccesses_(const std::vector< std::pair<float, hts_pos_t> >::const_iterator &windowBegin, const BinomialWindowParameters &windowParameters);
	};

	/** \brief Summary of a BAM record set
	 *
	 * Stores relevant information from BAM format alignment records.
	 */
	class BAMrecord {
	public:
		/** \brief Default constructor */
		BAMrecord() = default;
		/** \brief Constructor with data 
		 *
		 * Constructs an object from an HTSLIB alignment record and the corresponding header.
		 *
		 * \param[in] alignmentRecord pointer to a read alignment record
		 * \param[in] samHeader pointer to the corresponding BAM/SAM header
		 */
		BAMrecord(const bam1_t *alignmentRecord, const sam_hdr_t *samHeader);
		/** \brief Copy constructor
		 *
		 * \param[in] toCopy object to copy
		 */
		BAMrecord(const BAMrecord &toCopy) = default;
		/** \brief Copy assignment operator
		 *
		 * \param[in] toCopy object to copy
		 * \return `BAMrecord` object
		 */
		BAMrecord& operator=(const BAMrecord &toCopy) = default;
		/** \brief Move constructor
		 *
		 * \param[in] toMove object to move
		 */
		BAMrecord(BAMrecord &&toMove) noexcept = default;
		/** \brief Move assignment operator
		 *
		 * \param[in] toMove object to move
		 * \return `BAMrecord` object
		 */
		BAMrecord& operator=(BAMrecord &&toMove) noexcept = default;
		/** \brief Destructor */
		~BAMrecord() = default;

		/** \brief Add a secondary alignment record
		 *
		 * Adds information from a secondary alignment record if it is a local secondary alignment.
		 * Otherwise, only increments the total number of secondary alignments.
		 *
		 * \param[in] alignmentRecord pointer to a read alignment record
		 * \param[in] samHeader pointer to the corresponding BAM/SAM header
		 * \param[in] localWindow window size for a secondary alignment to be considered local
		 */
		void addSecondaryAlignment(const bam1_t *alignmentRecord, const sam_hdr_t *samHeader, const hts_pos_t localWindow = 500'000);
		/** \brief Output read name
		 *
		 * \return read name
		 */
		[[nodiscard]] std::string getReadName() const {return readName_; };
		/** \brief Map start position
		 *
		 * Position of the first mapped nucleotide.
		 *
		 * \return 1-based read map start position
		 */
		[[nodiscard]] hts_pos_t getMapStart() const noexcept { return mapStart_; };
		/** \brief Map end position
		 *
		 * Position of the first past the mapped region of the reference.
		 *
		 * \return 1-based read map end position
		 */
		[[nodiscard]] hts_pos_t getMapEnd() const noexcept { return mapEnd_; };
		/** \brief mRNA start position
		 *
		 * Position of the first mRNA read nucleotide, taking into account possible reverse-complement.
		 *
		 * \return 1-based read mRNA start position
		 */
		[[nodiscard]] hts_pos_t getmRNAstart() const noexcept {
			return isRev_ ? mapEnd_ : mapStart_;
		};
		/** \brief Is the read reverse-complemented?
		 *
		 * \return `true` if the read is reverse-complemented
		 */
		[[nodiscard]] bool isRevComp() const noexcept { return isRev_; };
		/** \brief Is the read mapped? 
		 *
		 * \return `true` if the read is mapped
		 */
		[[nodiscard]] bool isMapped() const noexcept { return isMapped_; };
		/** \brief Are there any secondary alignments?
		 *
		 * \return `true` if there are any secondary alignments
		 */
		[[nodiscard]] bool hasSecondaryAlignments() const noexcept { return secondaryAlignmentCount_ > 0; };
		/** \brief Are there any local secondary alignments?
		 *
		 * \return `true` if there are any secondary alignments overlapping the primary
		 */
		[[nodiscard]] bool hasLocalSecondaryAlignments() const noexcept { return !localSecondaryAlignments_.empty(); };
		/** \brief Count of all secondary alignments regardless of position
		 * 
		 * \return Secondary alignment count
		 */
		[[nodiscard]] uint16_t secondaryAlignmentCount() const noexcept { return secondaryAlignmentCount_; };
		/** \brief Count of secondary alignments overlapping the primary
		 *
		 * \return Local secondary alignment count
		 */
		[[nodiscard]] uint16_t localSecondaryAlignmentCount() const noexcept { return static_cast<uint16_t>( localSecondaryAlignments_.size() ); };
		/** \brief Count of reversed secondary alignments overlapping the primary
		 * 
		 * \return Local reversed secondary alignment count
		 */
		[[nodiscard]] uint16_t localReversedSecondaryAlignmentCount() const noexcept;
		/** \brief Read length 
		 *
		 * \return read length in bases
		 */
		[[nodiscard]] hts_pos_t getReadLength() const noexcept { return static_cast<hts_pos_t>( sequenceAndQuality_.size() ); };
		/** \brief CIGAR vector 
		 *
		 * Orientation independent of strand
		 *
		 * \return CIGAR vector
		 */
		[[nodiscard]] std::vector<uint32_t> getCIGARvector() const { return cigar_; };
		/** \brief CIGAR string 
		 *
		 * Reversed if the read is reverse-complemented.
		 *
		 * \return CIGAR string
		 */
		[[nodiscard]] std::string getCIGARstring() const;
		/** \brief Get the first cigar element with strand reversal
		 *
		 * \return first CIGAR vector element or 0 if none
		 */
		[[nodiscard]] uint32_t getFirstCIGAR() const noexcept;
		/** \brief Get reference name 
		 *
		 * Reference sequence (e.g., chromosome) name. If absent, returns `*` like samtools.
		 *
		 * \return reference name
		 */ 
		[[nodiscard]] std::string getReferenceName() const {return referenceName_; };
		/** \brief Best reference-centric match status
		 *
		 * For each position, best match among all primary and secondary alignments.
		 *
		 * \return match status with map start
		 */
		[[nodiscard]] MappedReadMatchStatus getBestReferenceMatchStatus() const;
		/** \brief Reference match status along the read 
		 *
		 * Parses CIGAR to track reference alignment/misalignment (1.0 for match, 0.0 for mismatch) status along the read,
		 * relating each read position to the corresponding reference base-1 nucleotide position.
		 * The vector start begins at the position closest to the first exon start regardless of strand.
		 *
		 * \return vector of match status/reference position pairs
		 */
		[[nodiscard]] std::vector< std::pair<float, hts_pos_t> > getReadCentricMatchStatus() const;
		/** \brief Identify unmapped portions of the read 
		 *
		 * Returns a vector of poorly mapped portions of the read. Vector is empty if the read is mapped.
		 *
		 * \param[in] windowParameters window parameters: size and the mapped/unmapped region binomial probabilities 
		 *
		 * \return vector of poorly mapped region coordinates
		 */
		[[nodiscard]] std::vector<MappedReadInterval> getPoorlyMappedRegions(const BinomialWindowParameters &windowParameters) const;
		/** \brief Get a segment of the sequence and the ASCII quality score
		 *
		 * Returns sequence and printable ASCII quality scores separated by a newline, with a newline at the end.
		 * Negative strand alignments are reverse-complemented to export the original strand.
		 * The interval is truncated at the read end. Intervals with negative or inverted boundaries
		 * (including the default-constructed interval) and those starting past the read end give an empty segment.
		 *
		 * \param[in] segmentBoundaries read interval to retrieve
		 * \return sequence and quality
		 */
		[[nodiscard]] std::string getSequenceAndQuality(const MappedReadInterval &segmentBoundaries) const;
	private:
		/** \brief Mask isolating the sequence byte */
		static const uint16_t sequenceMask_;
		/** \brief Size of shift to get the quality byte */
		static const uint16_t qualityShift_;
		/** \brief Mask to test for secondary alignment */
		static const uint16_t suppSecondaryAlgn_;
		/** \brief Query (read) consumption status array 
		 *
		 * Can be indexed into using the CIGAR operation bit field. 
		 */
		static const std::array<hts_pos_t, 10> queryConsumption_;
		/** \brief Reference consumption status array 
		 *
		 * Can be indexed into using the CIGAR operation bit field. 
		 */
		static const std::array<hts_pos_t, 10> referenceConsumption_;
		/** \brief Map of internal sequence to characters for export */
		static const std::array<char, 16> seqNT16str_;
		/** \brief Map of internal sequence complement to characters for export */
		static const std::array<char, 16> complSeqNT16str_;
		/** \brief Sequence match status array 
		 *
		 * Can be indexed into using the CIGAR operation bit field. 
		 */
		static const std::array<float, 10> sequenceMatch_;
		/** \brief Is the read mapped? */
		bool isMapped_{false};
		/** \brief Is the read reverse-complemented? */
		bool isRev_{false};
		/** \brief Total secondary alignment count */
		uint16_t secondaryAlignmentCount_{0};
		/** \brief Map start 
		 *
		 * Base-1 position on the reference where the read alignment starts.
		 * As in the BAM record, always precedes map end regardless of strand.
		 */
		hts_pos_t mapStart_{0};
		/** \brief Map end 
		 *
		 * Base-1 position on the reference where the read alignment ends.
		 * As in the BAM record, always after the map start regardless of strand.
		 */
		hts_pos_t mapEnd_{0};
		/** \brief Read name */
		std::string readName_;
		/** \brief Reference name */
		std::string referenceName_;
		/** \brief CIGAR vector */
		std::vector<uint32_t> cigar_;
		/** \brief Sequence and its quality
		 *
		 * Lower byte is the sequence in BAM format,
		 * higher byte the BAM (no +33 adjustment) quality score.
		 */
		std::vector<uint16_t> sequenceAndQuality_;
		/** \brief Secondary alignments overlapping the primary */
		std::vector<BAMsecondary> localSecondaryAlignments_;
	};

	/** \brief Relate BAM alignments to exons
	 *
	 * Relates each BAM alignment to a gene and check which exons are covered by the read.
	 *
	 */
	class BAMtoGenome {
	public:
		/** \brief Default constructor */
		BAMtoGenome() = default;
		/** \brief Constructor intersecting iso-Seq alignments and exons
		 *
		 * Uses exon positions from the provided GFF file to find iso-Seq alignments from the
		 * provided BAM file that may have mis-mapped first exons.
		 *
		 * \param[in] bamGFFfilePairNames BAM and GFF file name pair
		 *
		 */
		BAMtoGenome(const BamAndGffFiles &bamGFFfilePairNames);
		/** \brief Copy constructor
		 *
		 * \param[in] toCopy object to copy
		 */
		BAMtoGenome(const BAMtoGenome &toCopy) = default;
		/** \brief Copy assignment operator
		 *
		 * \param[in] toCopy object to copy
		 * \return `BAMtoGenome` object
		 */
		BAMtoGenome& operator=(const BAMtoGenome &toCopy) = default;
		/** \brief Move constructor
		 *
		 * \param[in] toMove object to move
		 */
		BAMtoGenome(BAMtoGenome &&toMove) noexcept = default;
		/** \brief Move assignment operator
		 *
		 * \param[in] toMove object to move
		 * \return `BAMtoGenome` object
		 */
		BAMtoGenome& operator=(BAMtoGenome &&toMove) noexcept = default;
		/** \brief Destructor */
		~BAMtoGenome() = default;

		/** \brief Number of chromosomes/scaffolds/linkage groups
		 *
		 * Counts the number of unique GFF `seqid` elements.
		 * These are typically chromosomes, scaffolds, or linkage groups.
		 *
		 * \return number of chromosomes
		 */
		[[nodiscard]] size_t nChromosomes() const noexcept;
		/** \brief Number of exon sets (genes with exons)
		 *
		 * \return number of exon sets
		 */
		[[nodiscard]] size_t nExonSets() const noexcept;
		/** \brief Save read coverage to file
		 *
		 * Saves the read coverage statistics to a file.
		 * If a file with the same name exists it is overwritten.
		 *
		 * \param[in] outFileName output file name
		 * \param[in] nThreads number of concurrent threads
		 */
		void saveReadCoverageStats(const std::string &outFileName, const size_t &nThreads) const;
		/** \brief Save unmapped read statistics to file
		 *
		 * Only considers reads that are at least partially well mapped,
		 * but have some interval(s) with low alignment quality.
		 * If a file with the same name exists it is overwritten.
		 *
		 * \param[in] outFileName output file name
		 * \param[in] windowParameters sliding window parameters
		 * \param[in] nThreads number of concurrent threads
		 */
		void saveUnmappedRegions(const std::string &outFileName, const BinomialWindowParameters &windowParameters, const size_t &nThreads) const;
		/** \brief Save unmapped statistics and read portions to files
		 *
		 * Only considers reads that are at least partially well mapped,
		 * but have some interval(s) with low alignment quality.
		 * Save unmapped portions to a FASTQ file.
		 * If files with the same names exist they are overwritten.
		 *
		 * \param[in] outFilePair output file name
		 * \param[in] windowParameters sliding window parameters
		 * \param[in] nThreads number of concurrent threads
		 */
		void saveUnmappedRegions(const StatsAndFastqFiles &outFilePair, const BinomialWindowParameters &windowParameters, const size_t &nThreads) const;
	private:
		/** \brief Flag testing the two possible secondary alignment markers */
		static const uint16_t suppSecondaryAlgn_;

		/** \brief Vector of BAM records and corresponding annotated genes
		 *
		 * If there is no annotated gene, the `ExonGroup` object is empty.
		 */
		std::vector< std::pair<BAMrecord, ExonGroup> > readsAndExons_;

		/** \brief Find the gene overlapping the read
		 *
		 * Finds the collection of exons belonging to a gene that is covered by the current isoSeq read.
		 * Updates the GFF iterator to the search start.
		 *
		 * \param[in] chromosomeExonGroups exon groups on a given chromosome and strand
		 * \param[in] exonGroupSearchStart the iterator to start the search
		 * \param[in,out] alignmentRecord aligned read to find an overlapping gene for; consumed during execution
		 * \return iterator to the new search start position
		 */
		[[nodiscard]] std::vector<ExonGroup>::const_iterator findOverlappingGene_(const std::vector<ExonGroup> &chromosomeExonGroups,
				const std::vector<ExonGroup>::const_iterator &exonGroupSearchStart, BAMrecord &alignedRead);
		/** \brief Process a primary alignment 
		 *
		 * \param[in] referenceName reference sequence name
		 * \param[in] alignmentRecord current alignment record
		 * \param[in,out] latestExonGroupIts iterators to the latest exon groups for each reference and strand
		 */
		void processPrimaryAlignment_(const std::string &referenceName, const BAMrecord &alignmentRecord, std::unordered_map<std::string, std::vector<ExonGroup>::const_iterator> &latestExonGroupIts);
		/** \brief Process a secondary alignment 
		 *
		 * \param[in] referenceName reference sequence name
		 * \param[in] alignmentRecord current alignment record
		 * \param[in] latestExonGroupIts iterators to the latest exon groups for each reference and strand
		 */
		void processSecondaryAlignment_(const std::string &referenceName, const BAMrecord &alignmentRecord, const std::unordered_map<std::string, std::vector<ExonGroup>::const_iterator> &latestExonGroupIts);
	};

	/** \brief Records from a BAM file
	 *
	 * Primary records from a BAM file, including the header.
	 * Used to add realignments as secondary records.
	 */
	class BAMfile {
	public:
		/** \brief Default constructor */
		BAMfile() = default;
		/** \brief Constructor with BAM file name 
		 *
		 * \param[in] BAMfileName name of the input BAM file
		 */
		BAMfile(const std::string &BAMfileName);
		/** \brief Copy constructor
		 *
		 * \param[in] toCopy object to copy
		 */
		BAMfile(const BAMfile &toCopy) = delete;
		/** \brief Copy assignment operator
		 *
		 * \param[in] toCopy object to copy
		 * \return `BAMfile` object
		 */
		BAMfile& operator=(const BAMfile &toCopy) = delete;
		/** \brief Move constructor
		 *
		 * \param[in] toMove object to move
		 */
		BAMfile(BAMfile &&toMove) noexcept = default;
		/** \brief Move assignment operator
		 *
		 * \param[in] toMove object to move
		 * \return `BAMfile` object
		 */
		BAMfile& operator=(BAMfile &&toMove) noexcept = default;
		/** \brief Destructor */
		~BAMfile() = default;

		/** \brief Get the number of primary alignments
		 *
		 * \return number of primary alignments
		 */
		[[nodiscard]] size_t getPrimaryAlignmentCount() const noexcept;
		/** \brief Add re-mapped read regions
		 *
		 * Add re-mapped read regions as secondary alignments,
		 * fixing CIGAR strings for the primaries.
		 *
		 * \param[in] remapBAMfileName name of the BAM file with re-mapped read portions
		 * \param[in] remapAlignedFractionCutoff minimum aligned fraction of each remapped read portion
		 */
		void addRemaps(const std::string &remapBAMfileName, const float &remapAlignedFractionCutoff);
		/** \brief Save the reads with re-alignments to a BAM file
		 *
		 * \param[in] outputBAMfileName output BAM file name
		 * \return names of reads that failed to be written
		 */
		[[nodiscard]] std::vector<std::string> saveRemappedBAM(const std::string &outputBAMfileName) const;
		/** \brief Sort and save the reads with re-alignments to a BAM file
		 *
		 * References saved in the order of the original BAM file.
		 * Reads sorted by start position (which is the gene end if mapped to the negative strand).
		 *
		 * \param[in] outputBAMfileName output BAM file name
		 * \return names of reads that failed to be written
		 */
		[[nodiscard]] std::vector<std::string> saveSortedRemappedBAM(const std::string &outputBAMfileName) const;
	private:
		/** \brief Flag testing the two possible secondary alignment markers */
		static const uint16_t secondaryOrUnmappedAlgn_;
		/** \brief BAM records indexed by name, separated by reference/chromosome
		 *
		 * The outer map indexes references by name. Each reference is a map of read names to a vector of BAM alignments (primary and secondary).
		 */
		std::unordered_map<
			std::string,
			std::unordered_map<
				std::string,
				std::vector< std::unique_ptr<bam1_t, BAMrecordDeleter> >
			>
		> bamRecords_;
		/** \brief BAM file header */
		std::unique_ptr<sam_hdr_t, BAMheaderDeleter> bamFileHeader_;
	};
}
