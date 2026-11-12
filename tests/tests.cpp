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

#include <cstddef>
#include <memory>
#include <iterator>
#include <algorithm>
#include <numeric>
#include <utility>
#include <set>
#include <unordered_set>
#include <array>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <unordered_map>
#include <filesystem>

#include "sam.h"

#include "isoseqAlgn.hpp"
#include "helperFunctions.hpp"

#include "catch2/catch_test_macros.hpp"
//#include "catch2/matchers/catch_matchers.hpp"
#include "catch2/matchers/catch_matchers_string.hpp"
#include "catch2/catch_approx.hpp"
#include "catch2/benchmark/catch_benchmark.hpp"

namespace {
	// Build a mapped BAM record with the provided CIGAR.
	// Sequence and quality lengths match the CIGAR query length.
	std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> makeCIGARtestRecord(const std::vector<uint32_t> &cigar, const hts_pos_t &position) {
		const std::string nucleotides("ACGT");
		const std::string readName("cigarTestRead");
		constexpr uint16_t flag{0};
		constexpr int32_t  tid{1};
		constexpr uint8_t  mapq{60};
		constexpr size_t   maxQuality{40};
		const auto queryLength = static_cast<size_t>( bam_cigar2qlen( static_cast<int32_t>( cigar.size() ), cigar.data() ) );
		std::string sequence;
		std::string quality;
		for (size_t iPos = 0; iPos < queryLength; ++iPos) {
			sequence.push_back( nucleotides.at( iPos % nucleotides.size() ) );
			quality.push_back( static_cast<char>(iPos % maxQuality) ); // raw (not +33) Phred values
		}
		isaSpace::BAMrecordDeleter localDeleter;
		std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> record(bam_init1(), localDeleter);
		const int setResult = bam_set1(
			record.get(),
			readName.size(), readName.c_str(),
			flag, tid, position, mapq,
			cigar.size(), cigar.data(),
			-1, -1, 0,
			sequence.size(), sequence.c_str(), quality.c_str(),
			0
		);
		REQUIRE(setResult >= 0);
		return record;
	}

	// Summarize parsed GFF exon groups as sorted "reference|gene|strand|exon count|span start-span end" strings
	std::vector<std::string> summarizeGFF(const std::unordered_map< std::string, std::vector<isaSpace::ExonGroup> > &parsedGFF) {
		std::vector<std::string> summary;
		for (const auto &eachReference : parsedGFF) {
			for (const auto &eachGroup : eachReference.second) {
				const auto span{eachGroup.geneSpan()};
				summary.push_back(
					eachReference.first + "|" + eachGroup.geneName() + "|" + eachGroup.strand() + "|" +
					std::to_string( eachGroup.nExons() ) + "|" + std::to_string(span.first) + "-" + std::to_string(span.second)
				);
			}
		}
		std::sort( summary.begin(), summary.end() );
		return summary;
	}

	// Make a GFF line with placeholder source, score, and phase fields
	std::string makeGFFline(const std::string &chromosome, const std::string &type, const std::string &start, const std::string &end,
			const std::string &strand, const std::string &attributes) {
		return chromosome + "\tsrc\t" + type + "\t" + start + "\t" + end + "\t.\t" + strand + "\t.\t" + attributes + "\n";
	}

	// Summary of a BAM record for comparing saved output
	struct SavedBAMrecord {
		std::string name;
		uint16_t flag{0};
		int32_t tid{-1};
		hts_pos_t position{-1};
		std::string cigar;
		hts_pos_t queryLength{0};
	};

	// Read all records of a BAM file and the number of references in its header
	std::pair<std::vector<SavedBAMrecord>, int32_t> readSavedBAM(const std::string &bamFileName) {
		isaSpace::BAMsafeReader savedBAM(bamFileName);
		const auto savedHeader{savedBAM.getHeaderCopy()};
		std::vector<SavedBAMrecord> records;
		while (true) {
			auto savedRecord{savedBAM.getNextRecord()};
			if (savedRecord.second < 0) {
				REQUIRE(savedRecord.second == -1); // end of file, not a read error
				break;
			}
			SavedBAMrecord summary;
			summary.name        = bam_get_qname( savedRecord.first.get() ); // NOLINT
			summary.flag        = savedRecord.first->core.flag;
			summary.tid         = savedRecord.first->core.tid;
			summary.position    = savedRecord.first->core.pos;
			std::string cigarString;
			const auto *const cigarPtr = bam_get_cigar( savedRecord.first.get() ); // NOLINT
			for (uint32_t iCIGAR = 0; iCIGAR < savedRecord.first->core.n_cigar; ++iCIGAR) {
				cigarString += std::to_string( bam_cigar_oplen(cigarPtr[iCIGAR]) ) + bam_cigar_opchr(cigarPtr[iCIGAR]); // NOLINT
			}
			summary.cigar       = cigarString;
			summary.queryLength = bam_cigar2qlen(static_cast<int32_t>(savedRecord.first->core.n_cigar), cigarPtr);
			records.push_back(summary);
		}
		return {records, sam_hdr_nref( savedHeader.get() )};
	}

	// Copy the CIGAR of a BAM record into a vector
	std::vector<uint32_t> getRecordCIGAR(const std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> &record) {
		const auto *const cigarPtr = bam_get_cigar( record.get() ); // NOLINT
		return {cigarPtr, cigarPtr + record->core.n_cigar}; // NOLINT
	}

	// Convert a CIGAR vector to the SAM text representation (e.g., "10S90M")
	std::string cigarToString(const std::vector<uint32_t> &cigar) {
		std::string result;
		for (const auto &eachField : cigar) {
			result += std::to_string( bam_cigar_oplen(eachField) ) + bam_cigar_opchr(eachField); // NOLINT
		}
		return result;
	}

	// Test if any CIGAR field has zero length (e.g., "0X" or "0I")
	bool hasZeroLengthCIGARfield(const std::vector<uint32_t> &cigar) {
		return std::any_of(
			cigar.cbegin(),
			cigar.cend(),
			[](uint32_t eachField){ return bam_cigar_oplen(eachField) == 0; }
		);
	}

	// Unpack the BAM record sequence into a string
	std::string getRecordSequence(const std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> &record) {
		const auto *const seqPtr = bam_get_seq( record.get() );
		std::string sequence;
		for (int32_t iSeq = 0; iSeq < record->core.l_qseq; ++iSeq) {
			sequence.push_back( seq_nt16_str[bam_seqi(seqPtr, iSeq)] ); // NOLINT
		}
		return sequence;
	}

	// Copy the raw BAM record quality values into a string
	std::string getRecordQuality(const std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> &record) {
		const auto *const qualPtr = bam_get_qual( record.get() );
		return {qualPtr, qualPtr + record->core.l_qseq}; // NOLINT
	}
}

TEST_CASE("Safe BAM reading works") {
	// good BAM input file
	constexpr int32_t oneRecordNREF{54};
	constexpr int32_t oneRecordSize{5317};
	const std::string goodBAM("../tests/oneRecord.bam");
	isaSpace::BAMsafeReader goodOneRecordBAM(goodBAM);
	const auto oneRecordHeader{goodOneRecordBAM.getHeaderCopy()};
	REQUIRE(sam_hdr_nref( oneRecordHeader.get() ) == oneRecordNREF);
	const auto oneRecord{goodOneRecordBAM.getNextRecord()};
	REQUIRE(oneRecord.first != nullptr);
	REQUIRE(oneRecord.second == oneRecordSize);
	const auto oneRecordLast{goodOneRecordBAM.getNextRecord()};
	REQUIRE(oneRecordLast.second == -1);

	// invalid BAM files
	const std::string doesNotExistBAMname("../tests/doesNotExist.bam");
	const std::string randomNoiseBAMname("../tests/randomNoise.bam"); // completely random noise, no magic bytes, no valid EOF sequence
	REQUIRE_THROWS_WITH(
		isaSpace::BAMsafeReader(doesNotExistBAMname),
		Catch::Matchers::StartsWith("ERROR: BAM file ../tests/doesNotExist.bam does not exist")
	);
	REQUIRE_THROWS_WITH(
		isaSpace::BAMsafeReader(randomNoiseBAMname),
		Catch::Matchers::StartsWith("ERROR: no EOF marker in the BAM file")
	);

	// Move constructor transfers the file handle: the moved-into object reads the correct header and record
	{
		isaSpace::BAMsafeReader moveCtorSource(goodBAM);
		isaSpace::BAMsafeReader moveCtorDest( std::move(moveCtorSource) );
		const auto movedHeader{ moveCtorDest.getHeaderCopy() };
		REQUIRE(sam_hdr_nref( movedHeader.get() ) == oneRecordNREF);
		const auto movedRecord{ moveCtorDest.getNextRecord() };
		REQUIRE(movedRecord.first != nullptr);
		REQUIRE(movedRecord.second == oneRecordSize);
		const auto movedRecordLast{ moveCtorDest.getNextRecord() };
		REQUIRE(movedRecordLast.second == -1);
	}

	// Move assignment transfers the file handle: the assigned-to object reads the correct header and record
	{
		isaSpace::BAMsafeReader moveAssignSource(goodBAM);
		isaSpace::BAMsafeReader moveAssignDest;
		moveAssignDest = std::move(moveAssignSource);
		const auto assignedHeader{ moveAssignDest.getHeaderCopy() };
		REQUIRE(sam_hdr_nref( assignedHeader.get() ) == oneRecordNREF);
		const auto assignedRecord{ moveAssignDest.getNextRecord() };
		REQUIRE(assignedRecord.first != nullptr);
		REQUIRE(assignedRecord.second == oneRecordSize);
		const auto assignedRecordLast{ moveAssignDest.getNextRecord() };
		REQUIRE(assignedRecordLast.second == -1);
	}

	// Move assignment into a reader that already has a file open releases that file:
	// its write permission is restored at once and its handle is closed (the leak sanitizer reports a leak otherwise)
	{
		const std::string firstTempBAM("../tests/moveAssignFirst_temp.bam");
		const std::string secondTempBAM("../tests/moveAssignSecond_temp.bam");
		for (const auto &eachTemp : {firstTempBAM, secondTempBAM}) {
			const auto throwAway{std::filesystem::remove(eachTemp)};
			std::filesystem::copy_file(goodBAM, eachTemp);
			// the copy inherits the source permissions, which may be read-only
			std::filesystem::permissions(eachTemp, std::filesystem::perms::owner_write, std::filesystem::perm_options::add);
		}
		const auto isOwnerWritable = [](const std::string &fileName) {
			return ( std::filesystem::status(fileName).permissions() & std::filesystem::perms::owner_write ) != std::filesystem::perms::none;
		};
		{
			isaSpace::BAMsafeReader firstReader(firstTempBAM);
			isaSpace::BAMsafeReader secondReader(secondTempBAM);
			REQUIRE_FALSE( isOwnerWritable(firstTempBAM) );
			REQUIRE_FALSE( isOwnerWritable(secondTempBAM) );
			firstReader = std::move(secondReader);
			// the first file is released immediately
			REQUIRE( isOwnerWritable(firstTempBAM) );
			// the second file is still being read, now through firstReader
			REQUIRE_FALSE( isOwnerWritable(secondTempBAM) );
			const auto movedInRecord{ firstReader.getNextRecord() };
			REQUIRE(movedInRecord.second == oneRecordSize);
		}
		// both files are writable again once the readers are destroyed
		REQUIRE( isOwnerWritable(firstTempBAM) );
		REQUIRE( isOwnerWritable(secondTempBAM) );
		const auto throwAwayFirst{std::filesystem::remove(firstTempBAM)};
		const auto throwAwaySecond{std::filesystem::remove(secondTempBAM)};
	}
}

TEST_CASE("Helper functions work") {
	SECTION("Extract attribute name") {
		constexpr size_t nAttr{4};
		std::array<std::string, nAttr> attributeArr{
			"ID=rna-XM_043206943.1",
			"Parent=gene-LOC6\\",
			"526243",
			"Dbxref=GeneID:6526243,Genbank:XM_043206943.1",
		};
		isaSpace::TokenAttibuteListPair testTokAttr;
		std::copy(
			attributeArr.cbegin(),
			attributeArr.cend(),
			std::back_inserter(testTokAttr.attributeList)
		);
		testTokAttr.tokenName = "Parent=";
		const std::string parentResult{isaSpace::extractAttributeName(testTokAttr)};
		REQUIRE(parentResult == "gene-LOC6\\;526243");
		testTokAttr.tokenName = "Random=";
		const std::string absentAttrResult{isaSpace::extractAttributeName(testTokAttr)};
		REQUIRE( absentAttrResult.empty() );
	}

	SECTION("Test range overlap") {
		constexpr hts_pos_t earlyES{30};
		constexpr hts_pos_t midES{90};
		constexpr hts_pos_t lateES{245};
		constexpr hts_pos_t earlyEE{45};
		constexpr hts_pos_t midEE{110};
		constexpr hts_pos_t lateEE{345};

		constexpr std::pair<hts_pos_t, hts_pos_t> first1(earlyES, lateES);
		constexpr std::pair<hts_pos_t, hts_pos_t> second1(earlyEE, lateEE);
		REQUIRE( isaSpace::rangesOverlap(first1, second1) );
		constexpr std::pair<hts_pos_t, hts_pos_t> first2(earlyES, midES);
		constexpr std::pair<hts_pos_t, hts_pos_t> second2(midEE, lateEE);
		REQUIRE( !isaSpace::rangesOverlap(first2, second2) );
		constexpr std::pair<hts_pos_t, hts_pos_t> second3(earlyEE, midEE);
		REQUIRE( isaSpace::rangesOverlap(first1, second3) );
		constexpr std::pair<hts_pos_t, hts_pos_t> first3(midES, lateES);
		REQUIRE( isaSpace::rangesOverlap(first3, second1) );
		constexpr std::pair<hts_pos_t, hts_pos_t> firstRev(lateES, earlyES);
		constexpr std::pair<hts_pos_t, hts_pos_t> secondRev(lateEE, earlyEE);
		REQUIRE( isaSpace::rangesOverlap(firstRev, secondRev) );

		// boundary cases; ranges are closed, so a shared end point is an overlap
		struct OverlapCase {
			std::string description;
			std::pair<hts_pos_t, hts_pos_t> range1;
			std::pair<hts_pos_t, hts_pos_t> range2;
			bool overlap;
		};
		const std::vector<OverlapCase> overlapCases{
			{"ranges touching at one end point",           {10, 20}, {20, 30}, true},
			{"ranges touching at the other end point",     {20, 30}, {10, 20}, true},
			{"adjacent ranges that do not touch",          {10, 20}, {21, 30}, false},
			{"adjacent ranges in the other order",         {21, 30}, {10, 20}, false},
			{"one range nested in the other",              {10, 50}, {20, 30}, true},
			{"nested range listed first",                  {20, 30}, {10, 50}, true},
			{"identical ranges",                           {10, 20}, {10, 20}, true},
			{"single position inside a range",             {15, 15}, {10, 20}, true},
			{"single position at a range end",             {20, 20}, {10, 20}, true},
			{"single position just outside a range",       {21, 21}, {10, 20}, false},
			{"identical single positions",                 {15, 15}, {15, 15}, true},
			{"different single positions",                 {15, 15}, {16, 16}, false},
			{"reversed range touching a forward range",    {30, 20}, {10, 20}, true},
			{"reversed range not touching a forward range", {30, 21}, {10, 20}, false},
		};
		for (const auto &eachCase : overlapCases) {
			INFO(eachCase.description);
			REQUIRE(isaSpace::rangesOverlap(eachCase.range1, eachCase.range2) == eachCase.overlap);
		}

		// Test two consecutive escaped semicolons
		constexpr size_t nAttr2{4};
		std::array<std::string, nAttr2> doubleEscapeArr{
			"ID=rna-XM_043206943.1",
			"Name=geneA\\",
			"continuation\\",
			"end",
		};
		isaSpace::TokenAttibuteListPair doubleEscapeTokAttr;
		std::copy(
			doubleEscapeArr.cbegin(),
			doubleEscapeArr.cend(),
			std::back_inserter(doubleEscapeTokAttr.attributeList)
		);
		doubleEscapeTokAttr.tokenName = "Name=";
		const std::string doubleEscapeResult{isaSpace::extractAttributeName(doubleEscapeTokAttr)};
		REQUIRE(doubleEscapeResult == "geneA\\;continuation\\;end");
	}

	SECTION("Peak and valley functions") {
		// Peaks function
		// one peak
        const std::vector<float> values1 = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 4.0F, 3.0F, 2.0F, 1.0F};
        constexpr float threshold1{3.0F};
		constexpr float correctPeakValue1{5.0F};
        std::vector<std::vector<float>::const_iterator> peaks1{isaSpace::getPeaks(values1, threshold1)};
        REQUIRE(peaks1.size()   == 2);
        REQUIRE(*peaks1.front() == correctPeakValue1);
		REQUIRE( peaks1.back()  == values1.cend() );

		// multiple peaks
        const std::vector<float> values2 = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 4.0F, 3.0F, 6.0F, 7.0F, 6.0F, 5.0F, 4.0F, 3.0F, 2.0F, 1.0F};
        constexpr float threshold2{4.0F};
		constexpr std::array<float, 2> correctPeakValues2{5.0F, 7.0F};
        std::vector<std::vector<float>::const_iterator> peaks2 = isaSpace::getPeaks(values2, threshold2);
        REQUIRE(peaks2.size()  == correctPeakValues2.size() + 1);
        REQUIRE( *peaks2.at(0) == correctPeakValues2.at(0) );
        REQUIRE( *peaks2.at(1) == correctPeakValues2.at(1) );
		REQUIRE( peaks2.back() == values2.cend() );

		// no peaks above the threshold
		constexpr float highThreshold{10.0F};
        std::vector<std::vector<float>::const_iterator> peaks3{isaSpace::getPeaks(values1, highThreshold)};
		REQUIRE(peaks3.size() == 1);
		REQUIRE( peaks3.back() == values1.cend() );

		// empty input vector
		const std::vector<float> emptyValues;
        std::vector<std::vector<float>::const_iterator> peaks4{isaSpace::getPeaks(emptyValues, threshold1)};
		REQUIRE( peaks4.empty() );

		// Valleys function
		// one peak
        const std::vector<float> vValues1 = {-1.0F, -2.0F, -3.0F, -4.0F, -5.0F, -4.0F, -3.0F, -2.0F, -1.0F};
        constexpr float vThreshold1{-3.0F};
		constexpr float correctValleyValue1{-5.0F};
        std::vector<std::vector<float>::const_iterator> valleys1{isaSpace::getValleys(vValues1, vThreshold1)};
        REQUIRE(valleys1.size()   == 2);
        REQUIRE(*valleys1.front() == correctValleyValue1);
        REQUIRE( valleys1.back()  == vValues1.cend() );

		// multiple peaks
        const std::vector<float> vValues2 = {-1.0F, -2.0F, -3.0F, -4.0F, -5.0F, -4.0F, -3.0F, -6.0F, -7.0F, -6.0F, -5.0F, -4.0F, -3.0F, -2.0F, -1.0F};
        constexpr float vThreshold2{-4.0F};
		constexpr std::array<float, 2> correctValleyValues2{-5.0F, -7.0F};
        std::vector<std::vector<float>::const_iterator> valleys2 = isaSpace::getValleys(vValues2, vThreshold2);
        REQUIRE(valleys2.size()  == correctValleyValues2.size() + 1);
        REQUIRE( *valleys2.at(0) == correctValleyValues2.at(0) );
        REQUIRE( *valleys2.at(1) == correctValleyValues2.at(1) );
        REQUIRE( valleys2.back()  == vValues2.cend() );

		// no peaks above the threshold
		constexpr float lowThreshold{-10.0F};
        std::vector<std::vector<float>::const_iterator> valleys3{isaSpace::getValleys(vValues1, lowThreshold)};
		REQUIRE(valleys3.size() == 1);
		REQUIRE( valleys3.back() == vValues1.cend() );

		// empty input vector
        std::vector<std::vector<float>::const_iterator> valleys4{isaSpace::getValleys(emptyValues, vThreshold1)};
		REQUIRE( valleys4.empty() );

		// boundary cases; every non-empty result must end with the end iterator, which getPoorlyMappedRegions relies on
		struct PeakCase {
			std::string description;
			std::vector<float> values;
			float threshold;
			std::vector<size_t> peakIndexes;     // indexes of the expected peaks, without the end sentinel
			std::vector<size_t> valleyIndexes;   // indexes of the expected valleys of the negated values
		};
		const std::vector<PeakCase> peakCases{
			{"series ending inside a peak",           {1.0F, 2.0F, 5.0F, 6.0F},             3.0F, {3},    {3}},
			{"series starting inside a peak",         {6.0F, 5.0F, 2.0F, 1.0F},             3.0F, {0},    {0}},
			{"all values above the threshold",        {4.0F, 6.0F, 5.0F},                   3.0F, {1},    {1}},
			{"single value above the threshold",      {5.0F},                               3.0F, {0},    {0}},
			{"single value below the threshold",      {1.0F},                               3.0F, {},     {}},
			{"value equal to the threshold is a peak", {1.0F, 3.0F, 1.0F},                  3.0F, {1},    {1}},
			{"plateau returns its first element",     {1.0F, 5.0F, 5.0F, 1.0F},             3.0F, {1},    {1}},
			{"two peaks, the last at the end",        {5.0F, 1.0F, 1.0F, 6.0F},             3.0F, {0, 3}, {0, 3}},
		};
		for (const auto &eachCase : peakCases) {
			INFO(eachCase.description);
			const auto casePeaks{isaSpace::getPeaks(eachCase.values, eachCase.threshold)};
			REQUIRE(casePeaks.size() == eachCase.peakIndexes.size() + 1);
			REQUIRE( casePeaks.back() == eachCase.values.cend() );
			for (size_t iPeak = 0; iPeak < eachCase.peakIndexes.size(); ++iPeak) {
				REQUIRE(std::distance( eachCase.values.cbegin(), casePeaks.at(iPeak) ) == static_cast<std::ptrdiff_t>( eachCase.peakIndexes.at(iPeak) ));
			}

			std::vector<float> negatedValues;
			std::transform( eachCase.values.cbegin(), eachCase.values.cend(), std::back_inserter(negatedValues), [](float eachValue){ return -eachValue; } );
			const auto caseValleys{isaSpace::getValleys(negatedValues, -eachCase.threshold)};
			REQUIRE(caseValleys.size() == eachCase.valleyIndexes.size() + 1);
			REQUIRE( caseValleys.back() == negatedValues.cend() );
			for (size_t iValley = 0; iValley < eachCase.valleyIndexes.size(); ++iValley) {
				REQUIRE(std::distance( negatedValues.cbegin(), caseValleys.at(iValley) ) == static_cast<std::ptrdiff_t>( eachCase.valleyIndexes.at(iValley) ));
			}
		}
	}

	/*
	 * Reference match status function tests are in the BAM record section
	 */

	SECTION("Exon coverage and stringify functions") {
		// Exon coverage
		const std::pair<isaSpace::BAMrecord, isaSpace::ExonGroup> emptyPair;
		const auto emptyExonCoverage{isaSpace::getExonCoverageStats(emptyPair)};
		REQUIRE( emptyExonCoverage.geneName == "no_overlap" );
		REQUIRE( emptyExonCoverage.chromosomeName == "not_mapped" );
		REQUIRE( emptyExonCoverage.readName.empty() );
		REQUIRE( emptyExonCoverage.exonCoverageScores.empty() );
		REQUIRE( emptyExonCoverage.bestExonCoverageScores.empty() );
		REQUIRE(emptyExonCoverage.strand == '+');

		// Single stringify function
		const std::string correctStatsLine(
			"m54312U_201215_225530/460252/ccs	NC_052529.2	+	2983523	2988359	2983523	2988359	0	2	2	0	"
			"gene-LOC6532627	4	101	2980697	2988366	{0.000000,0.930000,1.000000,0.500000}	{0.500000,0.930000,1.000000,0.500000}"
		);
		isaSpace::ReadExonCoverage coverageStats;
		coverageStats.readName                 = "m54312U_201215_225530/460252/ccs";
		coverageStats.chromosomeName           = "NC_052529.2";
		coverageStats.strand                   = '+';
		coverageStats.alignmentStart           = 2983523; // NOLINT
		coverageStats.alignmentEnd             = 2988359; // NOLINT
		coverageStats.bestAlignmentStart       = 2983523; // NOLINT
		coverageStats.bestAlignmentEnd         = 2988359; // NOLINT
		coverageStats.firstSoftClipLength      = 0;
		coverageStats.nSecondaryAlignments     = 2;
		coverageStats.nGoodSecondaryAlignments = 2;
		coverageStats.nLocalReversedAlignments = 0;
		coverageStats.geneName                 = "gene-LOC6532627";
		coverageStats.nExons                   = 4;       // NOLINT
		coverageStats.firstExonLength          = 101;     // NOLINT
		coverageStats.firstExonStart           = 2980697; // NOLINT
		coverageStats.lastExonEnd              = 2988366; // NOLINT
		coverageStats.exonCoverageScores       = std::vector<float>{0.0, 0.93, 1.0, 0.5}; // NOLINT
		coverageStats.bestExonCoverageScores   = std::vector<float>{0.5, 0.93, 1.0, 0.5}; // NOLINT
		REQUIRE(isaSpace::stringifyExonCoverage(coverageStats) == correctStatsLine);

		// thread ranges function
		constexpr size_t nThreads{4};
		const isaSpace::bamGFFvector testRECvec(11);
		const auto threadRanges{isaSpace::makeThreadRanges(testRECvec, nThreads)};
		REQUIRE(threadRanges.size() == nThreads);
		REQUIRE(
			std::all_of(
				threadRanges.cbegin(),
				threadRanges.cend(),
				[](const std::pair<isaSpace::bamGFFvector::const_iterator, isaSpace::bamGFFvector::const_iterator> &currPair) {
					return std::distance(currPair.first, currPair.second) >= 0;
				}
			)
		);
		REQUIRE(
			std::all_of(
				threadRanges.cbegin(),
				threadRanges.cend(),
				[&testRECvec, &nThreads](const std::pair<isaSpace::bamGFFvector::const_iterator, isaSpace::bamGFFvector::const_iterator> &currPair) {
					return std::distance(currPair.first, currPair.second) >= testRECvec.size() / nThreads;
				}
			)
		);
		REQUIRE(
			std::distance(threadRanges.front().first, threadRanges.front().second) >
			std::distance(threadRanges.back().first, threadRanges.back().second)
		);
		REQUIRE( threadRanges.front().first == testRECvec.cbegin() );
		REQUIRE( threadRanges.back().second == testRECvec.cend() );

		// thread range boundary cases: chunks must be contiguous, cover the whole vector, and differ in size by at most one
		struct ThreadRangeCase {
			std::string description;
			size_t nElements;
			size_t threadCount;
			std::vector<std::ptrdiff_t> chunkSizes;
		};
		const std::vector<ThreadRangeCase> threadRangeCases{
			{"one thread",                        5, 1, {5}},
			{"as many threads as elements",       3, 3, {1, 1, 1}},
			{"more threads than elements",        2, 4, {1, 1, 0, 0}},
			{"empty vector",                      0, 3, {0, 0, 0}},
			{"evenly divisible",                  6, 3, {2, 2, 2}},
			{"zero threads treated as one",       4, 0, {4}},
		};
		for (const auto &eachCase : threadRangeCases) {
			INFO(eachCase.description);
			const isaSpace::bamGFFvector caseVector(eachCase.nElements);
			const auto caseRanges{isaSpace::makeThreadRanges(caseVector, eachCase.threadCount)};
			REQUIRE(caseRanges.size() == eachCase.chunkSizes.size());
			auto expectedBeginIt = caseVector.cbegin();
			for (size_t iChunk = 0; iChunk < caseRanges.size(); ++iChunk) {
				REQUIRE(caseRanges.at(iChunk).first == expectedBeginIt);
				REQUIRE(std::distance(caseRanges.at(iChunk).first, caseRanges.at(iChunk).second) == eachCase.chunkSizes.at(iChunk));
				expectedBeginIt = caseRanges.at(iChunk).second;
			}
			REQUIRE( expectedBeginIt == caseVector.cend() );
		}

		// Range stringify function
		const std::vector< std::pair<isaSpace::BAMrecord, isaSpace::ExonGroup> > emptyPairVector{emptyPair, emptyPair};
		const auto emptyMultipleRecords{isaSpace::stringifyAlignmentRange( emptyPairVector.cbegin(), emptyPairVector.cend() )};
		REQUIRE(
			std::count_if(
				emptyMultipleRecords.cbegin(),
				emptyMultipleRecords.cend(),
				[](char eachChar) {
					return eachChar == '\n';
				}
			) == emptyPairVector.size()
		);
	}

	SECTION("GFF parsing") {
		const std::string gffLine(
			"NC_052526.2	Gnomon	exon	50812	50970	.	+	.	"
			"ID=exon-XM_043206943.1-1;Parent=rna-XM_043206943.1;Dbxref=GeneID:6526243,Genbank:XM_043206943.1;experiment=COORDINATES: "
			"polyA evidence [ECO:0006239];gbkey=mRNA;gene=LOC6526243;product=active breakpoint cluster region-related protein%2C transcript variant X1;transcript_id=XM_043206943.1"
		);
		const std::array<std::string, isaSpace::nGFFfields> goodGFFfields{isaSpace::parseGFFline(gffLine)};
		REQUIRE(goodGFFfields.at(0) == "NC_052526.2");
		REQUIRE(goodGFFfields.at(1) == "Gnomon");
		REQUIRE(goodGFFfields.at(2) == "exon");
		REQUIRE(goodGFFfields.at(3) == "50812");
		REQUIRE(goodGFFfields.at(4) == "50970");
		REQUIRE(goodGFFfields.at(6) == "+");

		const std::string badGFFline(
			"NC_052526.2	exon	50812	50970	.	+	.	"
			"ID=exon-XM_043206943.1-1;Parent=rna-XM_043206943.1;Dbxref=GeneID:6526243,Genbank:XM_043206943.1;experiment=COORDINATES: "
			"polyA evidence [ECO:0006239];gbkey=mRNA;gene=LOC6526243;product=active breakpoint cluster region-related protein%2C transcript variant X1;transcript_id=XM_043206943.1"
		);
		const std::array<std::string, isaSpace::nGFFfields> badGFFfields{isaSpace::parseGFFline(badGFFline)};
		REQUIRE(badGFFfields.at(0) == "FAIL");

		constexpr size_t nReferences{3};
		const std::string goodGFFname("../tests/goodGFF.gff");
		const auto parsedGFF{isaSpace::parseGFF(goodGFFname)};
		REQUIRE(parsedGFF.size() == nReferences);
		REQUIRE(
			std::count_if(
				parsedGFF.cbegin(),
				parsedGFF.cend(),
				[](const std::pair<std::string, std::vector<isaSpace::ExonGroup> > &eachReference){
					return eachReference.second.size() == 1;
				}
			) == 2
		);
		REQUIRE(
			std::count_if(
				parsedGFF.cbegin(),
				parsedGFF.cend(),
				[](const std::pair<std::string, std::vector<isaSpace::ExonGroup> > &eachReference){
					return eachReference.second.size() == 2;
				}
			) == 1
		);

		// GFF line field handling
		REQUIRE(isaSpace::parseGFFline("").at(0) == "FAIL");
		// GFF marks an empty column with '.'; a trailing tab with nothing after it counts as a missing field
		const auto dotAttributeFields{isaSpace::parseGFFline("chr1\tsrc\texon\t100\t200\t.\t+\t.\t.")};
		REQUIRE(dotAttributeFields.at(0) == "chr1");
		REQUIRE(dotAttributeFields.back() == ".");
		REQUIRE(isaSpace::parseGFFline("chr1\tsrc\texon\t100\t200\t.\t+\t.\t").at(0) == "FAIL");
		// fields past the ninth are ignored
		const auto extraFieldFields{isaSpace::parseGFFline("chr1\tsrc\texon\t100\t200\t.\t+\t.\tParent=t1\textra")};
		REQUIRE(extraFieldFields.at(0) == "chr1");
		REQUIRE(extraFieldFields.back() == "Parent=t1");

		// the messy file has a short line and mRNAs without a Parent attribute among the same genes as the good file;
		//   exons of a minus-strand mRNA without a Parent must not join the following plus-strand gene
		const std::string messyGFFname("../tests/messyGFF.gff");
		REQUIRE( summarizeGFF( isaSpace::parseGFF(messyGFFname) ) == summarizeGFF(parsedGFF) );

		// edge cases written to a temporary file
		struct GFFcase {
			std::string description;
			std::string gffContent;
			std::vector<std::string> correctSummary;
		};
		const std::string mRNAa{makeGFFline("chr1", "mRNA", "100", "600", "+", "ID=t1;Parent=geneA")};
		const std::string exonA{makeGFFline("chr1", "exon", "100", "200", "+", "Parent=t1")};
		const std::string correctA{"chr1+|geneA|+|1|100-200"};
		const std::vector<GFFcase> gffCases{
			{
				"exons before the first mRNA are dropped",
				makeGFFline("chr1", "exon", "10", "20", "+", "Parent=orphan") + mRNAa + exonA,
				{correctA},
			},
			{
				"exons of an mRNA without a Parent are dropped",
				mRNAa + exonA +
					makeGFFline("chr1", "mRNA", "1000", "1500", "+", "ID=t2") + makeGFFline("chr1", "exon", "1000", "1100", "+", "Parent=t2") +
					makeGFFline("chr1", "mRNA", "2000", "2500", "+", "ID=t3;Parent=geneC") + makeGFFline("chr1", "exon", "2000", "2100", "+", "Parent=t3"),
				{correctA, "chr1+|geneC|+|1|2000-2100"},
			},
			{
				"a gene without exons followed by another gene is skipped",
				mRNAa + exonA +
					makeGFFline("chr1", "mRNA", "1000", "1500", "-", "ID=t2;Parent=geneB") +
					makeGFFline("chr1", "mRNA", "2000", "2500", "+", "ID=t3;Parent=geneC") + makeGFFline("chr1", "exon", "2000", "2100", "+", "Parent=t3"),
				{correctA, "chr1+|geneC|+|1|2000-2100"},
			},
			{
				"a gene without exons at the end of the file is skipped",
				mRNAa + exonA + makeGFFline("chr1", "mRNA", "1000", "1500", "-", "ID=t2;Parent=geneB"),
				{correctA},
			},
			{
				"transcripts of the same gene are merged and duplicate exons kept once",
				mRNAa + exonA + makeGFFline("chr1", "exon", "300", "400", "+", "Parent=t1") +
					makeGFFline("chr1", "mRNA", "100", "600", "+", "ID=t2;Parent=geneA") +
					makeGFFline("chr1", "exon", "100", "200", "+", "Parent=t2") + makeGFFline("chr1", "exon", "500", "600", "+", "Parent=t2"),
				{"chr1+|geneA|+|3|100-600"},
			},
			{
				"comment, empty, and short lines are skipped",
				"# comment\n\n" + mRNAa + "chr1\tsrc\texon\t300\t400\t.\t+\t.\n" + exonA,
				{correctA},
			},
			{
				"exons with invalid coordinates are skipped",
				mRNAa +
					makeGFFline("chr1", "exon", "abc", "500", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "300", "400x", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "+300", "400", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", " 300", "400", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "", "400", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "0", "400", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "-300", "400", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "400", "300", "+", "Parent=t1") +
					makeGFFline("chr1", "exon", "300", "99999999999999999999999", "+", "Parent=t1") +
					exonA,
				{correctA},
			},
			{
				"a strand other than '-' is treated as '+'",
				makeGFFline("chr1", "mRNA", "100", "600", ".", "ID=t1;Parent=geneA") + makeGFFline("chr1", "exon", "100", "200", ".", "Parent=t1"),
				{correctA},
			},
			{
				"genes are separated by chromosome and strand",
				mRNAa + exonA +
					makeGFFline("chr2", "mRNA", "100", "600", "-", "ID=t2;Parent=geneB") + makeGFFline("chr2", "exon", "300", "400", "-", "Parent=t2"),
				{correctA, "chr2-|geneB|-|1|300-400"},
			},
			{
				"exons on a different chromosome from their mRNA are skipped",
				mRNAa + makeGFFline("chr2", "exon", "300", "400", "+", "Parent=t1") + exonA,
				{correctA},
			},
			{
				"a gene with all exons on a different chromosome is skipped",
				mRNAa + makeGFFline("chr2", "exon", "100", "200", "+", "Parent=t1") +
					makeGFFline("chr1", "mRNA", "2000", "2500", "+", "ID=t3;Parent=geneC") + makeGFFline("chr1", "exon", "2000", "2100", "+", "Parent=t3"),
				{"chr1+|geneC|+|1|2000-2100"},
			},
			{
				"a file without mRNA lines gives no genes",
				exonA + makeGFFline("chr1", "gene", "100", "600", "+", "ID=geneA"),
				{},
			},
		};
		const std::string edgeCaseGFFname("../tests/gffEdgeCasesTemp.gff");
		for (const auto &eachCase : gffCases) {
			INFO(eachCase.description);
			{
				std::fstream edgeCaseGFF(edgeCaseGFFname, std::ios::out | std::ios::trunc);
				edgeCaseGFF << eachCase.gffContent;
			}
			REQUIRE( summarizeGFF( isaSpace::parseGFF(edgeCaseGFFname) ) == eachCase.correctSummary );
		}
		std::filesystem::remove(edgeCaseGFFname);
	}

	SECTION("Re-alignment parsing") {
		// re-aligned read name parsing
		const std::string goodSubreadName("test_567_1234");
		const isaSpace::ReadPortion goodRP{isaSpace::parseRemappedReadName(goodSubreadName)};

		REQUIRE(goodRP.originalName == "test");
		REQUIRE(goodRP.start        == 567);
		REQUIRE(goodRP.end          == 1234);

		const std::string goodSubreadNameUS("test_test_567_1234");
		const isaSpace::ReadPortion goodRPUS{isaSpace::parseRemappedReadName(goodSubreadNameUS)};

		REQUIRE(goodRPUS.originalName == "test_test");
		REQUIRE(goodRPUS.start        == 567);
		REQUIRE(goodRPUS.end          == 1234);

		// numeric fields inside the original name are kept in the name
		const isaSpace::ReadPortion numericNameRP{isaSpace::parseRemappedReadName("movie_123_ccs_0_100")};
		REQUIRE(numericNameRP.originalName == "movie_123_ccs");
		REQUIRE(numericNameRP.start        == 0);
		REQUIRE(numericNameRP.end          == 100);

		// invalid coordinates give an empty object
		const std::vector<std::string> invalidCoordinateNames{
			"test_1234_567",                    // start after end
			"test_5_5",                         // empty portion
			"test_-5_10",                       // negative start
			"test_5_-10",                       // negative end (std::stoul wraps it to a huge number)
			"test_+5_10",                       // explicit sign
			"test_ 5_10",                       // leading white space
			"test_5x_10",                       // partly numeric start
			"test_5_10x",                       // partly numeric end
			"test__10",                         // empty start
			"test_5_",                          // empty end
			"_5_10",                            // no original name
			"test_5_99999999999999999999999",   // out of range
		};
		for (const auto &eachName : invalidCoordinateNames) {
			INFO(eachName);
			const isaSpace::ReadPortion invalidRP{isaSpace::parseRemappedReadName(eachName)};
			REQUIRE( invalidRP.originalName.empty() );
			REQUIRE(invalidRP.start == 0);
			REQUIRE(invalidRP.end   == 0);
		}

		const std::string badSubreadName("test");
		const isaSpace::ReadPortion badRP{isaSpace::parseRemappedReadName(badSubreadName)};

		REQUIRE( badRP.originalName.empty() );
		REQUIRE(badRP.start == 0);
		REQUIRE(badRP.end   == 0);

		const std::string badSubreadNameUS("test_test");
		const isaSpace::ReadPortion badRPUS{isaSpace::parseRemappedReadName(badSubreadNameUS)};

		REQUIRE( badRPUS.originalName.empty() );
		REQUIRE(badRPUS.start == 0);
		REQUIRE(badRPUS.end   == 0);

		const std::string emptySubreadName;
		const isaSpace::ReadPortion emptyRP{isaSpace::parseRemappedReadName(emptySubreadName)};

		REQUIRE( emptyRP.originalName.empty() );
		REQUIRE(emptyRP.start == 0);
		REQUIRE(emptyRP.end   == 0);

		// add remapped reads as secondary alignments
		constexpr float readMatchCutoff{0.95F};
		constexpr uint32_t nSkip{2};
		const std::string originalAlgnBAMname("../tests/remappedOriginals.bam");
		isaSpace::BAMsafeReader originalAlgnBAMfile(originalAlgnBAMname);
		const auto originalHeadPtr{originalAlgnBAMfile.getHeaderCopy()};
		auto originalBAMrecord1{originalAlgnBAMfile.getNextRecord()};
		std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > originalVector1;
		originalVector1.emplace_back( std::move(originalBAMrecord1.first) );

		isaSpace::ReadPortion remappedParams;
		remappedParams.originalName = "m54312U_201212_032953/4064952/ccs";
		remappedParams.start        = 1576; // NOLINT
		remappedParams.end          = 2407; // NOLINT

		const std::string remappedBAMname("../tests/remappedPortions.bam");
		isaSpace::BAMsafeReader remappedBAMfile(remappedBAMname);
		const auto remappedHeadPtr{remappedBAMfile.getHeaderCopy()};
		const auto remappedBAMrecord1{remappedBAMfile.getNextRecord()};
		isaSpace::addRemappedSecondaryAlignment(remappedHeadPtr, remappedBAMrecord1.first, remappedParams, originalHeadPtr, readMatchCutoff, originalVector1);
		REQUIRE(originalVector1.size() == 2);
		const auto firstCIGAR = *bam_get_cigar( originalVector1.back().get() ) ; // NOLINT
		REQUIRE(bam_cigar_op(firstCIGAR) == BAM_CSOFT_CLIP);

		// skip records not relevant for this set of tests
		for (uint32_t iSkip = 0; iSkip < nSkip; ++iSkip) {
			const auto discardRecord{originalAlgnBAMfile.getNextRecord()};
		}

		// remapped region at the start of the original read
		auto originalBAMrecord2{originalAlgnBAMfile.getNextRecord()};
		std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > originalVector2;
		originalVector2.emplace_back( std::move(originalBAMrecord2.first) );

		remappedParams.originalName = "m54312U_201212_032953/919963/ccs";
		remappedParams.start        = 0;   // NOLINT
		remappedParams.end          = 314; // NOLINT

		const auto remappedBAMrecord2{remappedBAMfile.getNextRecord()};
		isaSpace::addRemappedSecondaryAlignment(remappedHeadPtr, remappedBAMrecord2.first, remappedParams, originalHeadPtr, readMatchCutoff, originalVector2);
		REQUIRE(originalVector2.size() == 2);
		auto lastCIGAR = *(bam_get_cigar( originalVector2.back().get() ) + originalVector2.back()->core.n_cigar - 1); // NOLINT
		REQUIRE(bam_cigar_op(lastCIGAR) == BAM_CSOFT_CLIP);

		// a remap with a soft clip;
		// when augmenting the CIGAR in the remap
		// must merge the soft clips
		remappedParams.originalName = "m54312U_201212_032953/100993164/ccs";
		remappedParams.start        = 0;    // NOLINT
		remappedParams.end          = 3115; // NOLINT

		constexpr uint32_t correctLastSoftClipSize{1517};
		const std::string scRealgnBAMname("../tests/realignWithSC.bam");
		isaSpace::BAMsafeReader scRealgnBAMfile(scRealgnBAMname);
		const auto originalSCheadPtr{scRealgnBAMfile.getHeaderCopy()};
		auto originalBAMrecord3{scRealgnBAMfile.getNextRecord()};
		std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > originalVector3;
		originalVector3.emplace_back( std::move(originalBAMrecord3.first) );
		const auto remappedSCheadPtr{scRealgnBAMfile.getHeaderCopy()};
		const auto remappedBAMrecord3{scRealgnBAMfile.getNextRecord()};
		isaSpace::addRemappedSecondaryAlignment(remappedSCheadPtr, remappedBAMrecord3.first, remappedParams, originalSCheadPtr, readMatchCutoff, originalVector3);
		REQUIRE(originalVector3.size() == 2);
		lastCIGAR = *(bam_get_cigar( originalVector3.back().get() ) + originalVector3.back()->core.n_cigar - 1); // NOLINT
		REQUIRE(bam_cigar_op(lastCIGAR)    == BAM_CSOFT_CLIP);
		REQUIRE(bam_cigar_oplen(lastCIGAR) == correctLastSoftClipSize);

		// addRemappedSecondaryAlignment guard paths that leave the vector unchanged
		{
			isaSpace::BAMheaderDeleter guardHdrDeleter;
			std::unique_ptr<sam_hdr_t, isaSpace::BAMheaderDeleter> guardOrigHeader(sam_hdr_init(), guardHdrDeleter);
			int guardHeadRes = sam_hdr_add_line(guardOrigHeader.get(), "HD", "VN", "1.6", "SO", "unknown", NULL); // NOLINT
			guardHeadRes     = sam_hdr_add_line(guardOrigHeader.get(), "SQ", "SN", "chr1", "LN", "1000000", NULL); // NOLINT

			std::unique_ptr<sam_hdr_t, isaSpace::BAMheaderDeleter> guardNewHeader(sam_hdr_init(), guardHdrDeleter);
			guardHeadRes = sam_hdr_add_line(guardNewHeader.get(), "HD", "VN", "1.6", "SO", "unknown", NULL); // NOLINT
			guardHeadRes = sam_hdr_add_line(guardNewHeader.get(), "SQ", "SN", "chr1", "LN", "1000000", NULL); // NOLINT
			guardHeadRes = sam_hdr_add_line(guardNewHeader.get(), "SQ", "SN", "chr2", "LN", "1000000", NULL); // NOLINT

			constexpr uint32_t guardReadLen{300};
			const std::string guardSeq(guardReadLen, 'A');
			const std::string guardQual(guardReadLen, '~');
			const std::string guardReadName("guardRead");
			constexpr std::array<uint32_t, 1> guardMatchCIGAR{ bam_cigar_gen(guardReadLen, BAM_CMATCH) };
			constexpr std::array<uint32_t, 1> guardDiffCIGAR{ bam_cigar_gen(guardReadLen, BAM_CDIFF) };
			constexpr float guardCutoff{0.95F};

			isaSpace::BAMrecordDeleter guardRecDeleter;
			std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> guardPrimaryPtr(bam_init1(), guardRecDeleter);
			int32_t guardBamSetRes = bam_set1( // NOLINT
				guardPrimaryPtr.get(),
				guardReadName.size(), guardReadName.c_str(),
				0, 0, 1000, 60, // NOLINT
				guardMatchCIGAR.size(), guardMatchCIGAR.data(),
				0, 0, static_cast<hts_pos_t>(guardReadLen),
				guardReadLen, guardSeq.c_str(), guardQual.c_str(), 0
			);
			std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > guardVector;
			guardVector.emplace_back( std::move(guardPrimaryPtr) );

			isaSpace::ReadPortion guardRemapInfo;
			guardRemapInfo.originalName = guardReadName;
			guardRemapInfo.start        = 0;
			guardRemapInfo.end          = guardReadLen;

			// zero-CIGAR remap record triggers early return, vector unchanged
			std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> zeroCIGARptr(bam_init1(), guardRecDeleter);
			guardBamSetRes = bam_set1(
				zeroCIGARptr.get(),
				guardReadName.size(), guardReadName.c_str(),
				0, 0, 1000, 60, // NOLINT
				0, nullptr,
				0, 0, 0,
				0, nullptr, nullptr, 0
			);
			isaSpace::addRemappedSecondaryAlignment(guardNewHeader, zeroCIGARptr, guardRemapInfo, guardOrigHeader, guardCutoff, guardVector);
			REQUIRE(guardVector.size() == 1);

			// all-mismatch remap fails the aligned fraction cutoff, vector unchanged
			std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> lowIdentPtr(bam_init1(), guardRecDeleter);
			guardBamSetRes = bam_set1(
				lowIdentPtr.get(),
				guardReadName.size(), guardReadName.c_str(),
				0, 0, 1000, 60, // NOLINT
				guardDiffCIGAR.size(), guardDiffCIGAR.data(),
				0, 0, static_cast<hts_pos_t>(guardReadLen),
				guardReadLen, guardSeq.c_str(), guardQual.c_str(), 0
			);
			isaSpace::addRemappedSecondaryAlignment(guardNewHeader, lowIdentPtr, guardRemapInfo, guardOrigHeader, guardCutoff, guardVector);
			REQUIRE(guardVector.size() == 1);

			// remap targeting a reference absent from the original header triggers early return, vector unchanged
			std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> diffRefRemapPtr(bam_init1(), guardRecDeleter);
			guardBamSetRes = bam_set1(
				diffRefRemapPtr.get(),
				guardReadName.size(), guardReadName.c_str(),
				0, 1, 1000, 60, // NOLINT - tid=1 is chr2, absent from guardOrigHeader
				guardMatchCIGAR.size(), guardMatchCIGAR.data(),
				0, 0, static_cast<hts_pos_t>(guardReadLen),
				guardReadLen, guardSeq.c_str(), guardQual.c_str(), 0
			);
			isaSpace::addRemappedSecondaryAlignment(guardNewHeader, diffRefRemapPtr, guardRemapInfo, guardOrigHeader, guardCutoff, guardVector);
			REQUIRE(guardVector.size() == 1);

			// remaps that do not cover exactly a valid read range are skipped, and the primary is not modified
			struct InconsistentRemapCase {
				std::string description;
				std::vector<uint32_t> remapCIGAR;
				size_t start;
				size_t end;
			};
			const std::vector<InconsistentRemapCase> inconsistentCases{
				// aligned fraction would be 0/0 = NaN, which passes the cutoff comparison
				{"remap consumes no read bases",               {bam_cigar_gen(100, BAM_CDEL)},                                 0,   guardReadLen},
				{"remap query shorter than the read range",    {bam_cigar_gen(200, BAM_CMATCH)},                               0,   guardReadLen},
				{"remap query longer than the read range",     {bam_cigar_gen(10, BAM_CSOFT_CLIP), bam_cigar_gen(100, BAM_CMATCH)}, 0, 100},
				{"remap query longer than the truncated read range", {bam_cigar_gen(100, BAM_CMATCH)},                         250, 350},
				{"read range starts at the read end",          {bam_cigar_gen(100, BAM_CMATCH)},                               guardReadLen, 400},
				{"read range starts past the read end",        {bam_cigar_gen(100, BAM_CMATCH)},                               350, 450},
				{"empty read range",                           {bam_cigar_gen(10, BAM_CDEL)},                                  100, 100},
				{"read range with start after end",            {bam_cigar_gen(100, BAM_CMATCH)},                               200, 100},
			};
			const std::string guardPrimaryCIGAR{cigarToString( getRecordCIGAR( guardVector.front() ) )};
			for (const auto &eachCase : inconsistentCases) {
				INFO(eachCase.description);
				std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> inconsistentPtr(bam_init1(), guardRecDeleter);
				const auto remapQueryLength{static_cast<size_t>( bam_cigar2qlen( static_cast<int32_t>( eachCase.remapCIGAR.size() ), eachCase.remapCIGAR.data() ) )};
				const std::string remapSeq(remapQueryLength, 'A');
				const std::string remapQual(remapQueryLength, '~');
				guardBamSetRes = bam_set1(
					inconsistentPtr.get(),
					guardReadName.size(), guardReadName.c_str(),
					0, 0, 1000, 60, // NOLINT
					eachCase.remapCIGAR.size(), eachCase.remapCIGAR.data(),
					0, 0, 0,
					remapQueryLength, remapSeq.c_str(), remapQual.c_str(), 0
				);
				REQUIRE(guardBamSetRes >= 0);
				isaSpace::ReadPortion inconsistentInfo;
				inconsistentInfo.originalName = guardReadName;
				inconsistentInfo.start        = eachCase.start;
				inconsistentInfo.end          = eachCase.end;
				isaSpace::addRemappedSecondaryAlignment(guardNewHeader, inconsistentPtr, inconsistentInfo, guardOrigHeader, guardCutoff, guardVector);
				REQUIRE(guardVector.size() == 1);
				REQUIRE(cigarToString( getRecordCIGAR( guardVector.front() ) ) == guardPrimaryCIGAR);
			}
		}

		// soft clips added around the remapped portion in the secondary alignment
		{
			struct RemapCase {
				std::string description;
				std::vector<uint32_t> remapCIGAR;
				size_t start;
				size_t end;
				bool primaryReverse;
				bool remapReverse;
				std::string correctSecondaryCIGAR;
				std::string correctPrimaryCIGAR;
			};
			isaSpace::BAMheaderDeleter remapHdrDeleter;
			std::unique_ptr<sam_hdr_t, isaSpace::BAMheaderDeleter> remapHeader(sam_hdr_init(), remapHdrDeleter);
			int remapHeadRes = sam_hdr_add_line(remapHeader.get(), "HD", "VN", "1.6", "SO", "unknown", NULL); // NOLINT
			remapHeadRes     = sam_hdr_add_line(remapHeader.get(), "SQ", "SN", "chr1", "LN", "1000000", NULL); // NOLINT
			remapHeadRes     = sam_hdr_add_line(remapHeader.get(), "SQ", "SN", "chr2", "LN", "1000000", NULL); // NOLINT
			constexpr hts_pos_t primaryPosition{1000};
			constexpr hts_pos_t remapPosition{5000};
			constexpr float remapCutoff{0.85F};
			const std::vector<RemapCase> remapCases{
				{
					"remap starting with a soft clip after an unmapped read start merges the soft clips",
					{bam_cigar_gen(10, BAM_CSOFT_CLIP), bam_cigar_gen(90, BAM_CMATCH)},
					100, 200, false, false, "110S90M100S", "100M100X100M",
				},
				{
					"remap ending with a soft clip before an unmapped read end merges the soft clips",
					{bam_cigar_gen(90, BAM_CMATCH), bam_cigar_gen(10, BAM_CSOFT_CLIP)},
					100, 200, false, false, "100S90M110S", "100M100X100M",
				},
				{
					"remap reaching the read end adds no 0S",
					{bam_cigar_gen(100, BAM_CMATCH)},
					200, 300, false, false, "200S100M", "200M100S",
				},
				{
					"remap with a leading soft clip reaching the read end",
					{bam_cigar_gen(10, BAM_CSOFT_CLIP), bam_cigar_gen(190, BAM_CMATCH)},
					100, 300, false, false, "110S190M", "100M200S",
				},
				{
					"remap at the read start adds no leading soft clip",
					{bam_cigar_gen(100, BAM_CMATCH)},
					0, 100, false, false, "100M200S", "100S200M",
				},
				// the read range is along the primary CIGAR, but the remap CIGAR runs along the reverse complement
				//   of the primary CIGAR orientation when the strands differ, so the soft clips must swap places
				{
					"forward primary, reverse remap at the read start puts the soft clip first",
					{bam_cigar_gen(100, BAM_CMATCH)},
					0, 100, false, true, "200S100M", "100S200M",
				},
				{
					"reverse primary, forward remap at the read start puts the soft clip first",
					{bam_cigar_gen(100, BAM_CMATCH)},
					0, 100, true, false, "200S100M", "100S200M",
				},
				{
					"reverse primary, reverse remap keeps the soft clip order",
					{bam_cigar_gen(100, BAM_CMATCH)},
					0, 100, true, true, "100M200S", "100S200M",
				},
				{
					"opposite strands, off-center mid-read portion swaps the flanking soft clips",
					{bam_cigar_gen(5, BAM_CSOFT_CLIP), bam_cigar_gen(45, BAM_CMATCH)},
					50, 100, false, true, "205S45M50S", "50M50X200M",
				},
				{
					"opposite strands, portion at the read end gets only a trailing soft clip",
					{bam_cigar_gen(90, BAM_CMATCH), bam_cigar_gen(10, BAM_CSOFT_CLIP)},
					200, 300, true, false, "90M210S", "200M100S",
				},
				// a read range that starts inside the read but extends past its end is truncated at the read end
				{
					"read range past the read end is truncated",
					{bam_cigar_gen(50, BAM_CMATCH)},
					250, 350, false, false, "250S50M", "250M50S",
				},
				{
					"truncated read range with a leading remap soft clip",
					{bam_cigar_gen(10, BAM_CSOFT_CLIP), bam_cigar_gen(90, BAM_CMATCH)},
					200, 400, false, false, "210S90M", "200M100S",
				},
				{
					"truncated read range on opposite strands puts the soft clip last",
					{bam_cigar_gen(50, BAM_CMATCH)},
					250, 350, false, true, "50M250S", "250M50S",
				},
			};
			for (const auto &eachCase : remapCases) {
				INFO(eachCase.description);
				std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > remapVector;
				remapVector.emplace_back( makeCIGARtestRecord({bam_cigar_gen(300, BAM_CMATCH)}, primaryPosition) );
				const auto remapRecord{makeCIGARtestRecord(eachCase.remapCIGAR, remapPosition)};
				if (eachCase.primaryReverse) {
					remapVector.front()->core.flag |= BAM_FREVERSE;
				}
				if (eachCase.remapReverse) {
					remapRecord->core.flag |= BAM_FREVERSE;
				}
				isaSpace::ReadPortion remapInfo;
				remapInfo.originalName = "cigarTestRead";
				remapInfo.start        = eachCase.start;
				remapInfo.end          = eachCase.end;
				isaSpace::addRemappedSecondaryAlignment(remapHeader, remapRecord, remapInfo, remapHeader, remapCutoff, remapVector);
				REQUIRE(remapVector.size() == 2);

				const auto secondaryCIGAR{getRecordCIGAR( remapVector.back() )};
				REQUIRE(cigarToString(secondaryCIGAR) == eachCase.correctSecondaryCIGAR);
				REQUIRE_FALSE( hasZeroLengthCIGARfield(secondaryCIGAR) );
				REQUIRE( (remapVector.back()->core.flag & BAM_FSECONDARY) != 0 );
				REQUIRE(bam_is_rev( remapVector.back().get() ) == eachCase.remapReverse);
				REQUIRE(bam_is_rev( remapVector.front().get() ) == eachCase.primaryReverse);
				REQUIRE(remapVector.back()->core.pos == remapPosition);

				const auto primaryCIGAR{getRecordCIGAR( remapVector.front() )};
				REQUIRE(cigarToString(primaryCIGAR) == eachCase.correctPrimaryCIGAR);
				REQUIRE(
					bam_cigar2qlen( static_cast<int32_t>( secondaryCIGAR.size() ), secondaryCIGAR.data() ) ==
					bam_cigar2qlen( static_cast<int32_t>( primaryCIGAR.size() ), primaryCIGAR.data() )
				);
			}
		}
	}

	SECTION("CIGAR state vector") {
		// every CIGAR operation, including those that do not consume the read, is expanded
		const std::vector<uint32_t> allOpsCIGAR{
			bam_cigar_gen(2, BAM_CHARD_CLIP),
			bam_cigar_gen(3, BAM_CSOFT_CLIP),
			bam_cigar_gen(2, BAM_CEQUAL),
			bam_cigar_gen(1, BAM_CDIFF),
			bam_cigar_gen(2, BAM_CINS),
			bam_cigar_gen(1, BAM_CREF_SKIP),
			bam_cigar_gen(2, BAM_CDEL),
			bam_cigar_gen(3, BAM_CMATCH),
			bam_cigar_gen(1, BAM_CSOFT_CLIP),
		};
		const std::vector<uint32_t> correctAllOpsStates{
			BAM_CHARD_CLIP, BAM_CHARD_CLIP,
			BAM_CSOFT_CLIP, BAM_CSOFT_CLIP, BAM_CSOFT_CLIP,
			BAM_CEQUAL, BAM_CEQUAL,
			BAM_CDIFF,
			BAM_CINS, BAM_CINS,
			BAM_CREF_SKIP,
			BAM_CDEL, BAM_CDEL,
			BAM_CMATCH, BAM_CMATCH, BAM_CMATCH,
			BAM_CSOFT_CLIP,
		};
		const auto allOpsRecord{makeCIGARtestRecord(allOpsCIGAR, 500)};
		const auto allOpsStates{isaSpace::getCIGARstateVector(allOpsRecord)};
		REQUIRE(allOpsStates == correctAllOpsStates);

		// the state vector length is the sum of CIGAR operation lengths
		const std::vector<uint32_t> longCIGAR{
			bam_cigar_gen(5,   BAM_CSOFT_CLIP),
			bam_cigar_gen(100, BAM_CMATCH),
			bam_cigar_gen(3,   BAM_CINS),
			bam_cigar_gen(20,  BAM_CMATCH),
			bam_cigar_gen(2,   BAM_CDEL),
			bam_cigar_gen(50,  BAM_CMATCH),
			bam_cigar_gen(10,  BAM_CSOFT_CLIP),
		};
		const auto longRecord{makeCIGARtestRecord(longCIGAR, 500)};
		const auto longStates{isaSpace::getCIGARstateVector(longRecord)};
		REQUIRE(longStates.size() == 190);
		REQUIRE(std::count(longStates.cbegin(), longStates.cend(), BAM_CMATCH)     == 170);
		REQUIRE(std::count(longStates.cbegin(), longStates.cend(), BAM_CSOFT_CLIP) == 15);
		REQUIRE(std::count(longStates.cbegin(), longStates.cend(), BAM_CINS)       == 3);
		REQUIRE(std::count(longStates.cbegin(), longStates.cend(), BAM_CDEL)       == 2);

		// zero-length CIGAR fields contribute no states
		const std::vector<uint32_t> zeroFieldCIGAR{
			bam_cigar_gen(0,  BAM_CSOFT_CLIP),
			bam_cigar_gen(10, BAM_CMATCH),
			bam_cigar_gen(0,  BAM_CINS),
			bam_cigar_gen(10, BAM_CMATCH),
			bam_cigar_gen(0,  BAM_CDIFF),
		};
		const auto zeroFieldRecord{makeCIGARtestRecord(zeroFieldCIGAR, 500)};
		const auto zeroFieldStates{isaSpace::getCIGARstateVector(zeroFieldRecord)};
		REQUIRE(zeroFieldStates == std::vector<uint32_t>(20, BAM_CMATCH));

		// empty CIGAR produces an empty state vector
		const auto emptyRecord{makeCIGARtestRecord(std::vector<uint32_t>{}, 500)};
		REQUIRE( isaSpace::getCIGARstateVector(emptyRecord).empty() );
	}

	SECTION("CIGAR from state vector") {
		// empty range
		const std::vector<uint32_t> emptyStates;
		REQUIRE( isaSpace::getCIGARfromState( emptyStates.cbegin(), emptyStates.cend() ).empty() );

		// single element
		const std::vector<uint32_t> singleState{BAM_CMATCH};
		const auto singleCIGAR{isaSpace::getCIGARfromState( singleState.cbegin(), singleState.cend() )};
		REQUIRE(cigarToString(singleCIGAR) == "1M");

		// uniform run
		const std::vector<uint32_t> uniformStates(5, BAM_CDIFF);
		const auto uniformCIGAR{isaSpace::getCIGARfromState( uniformStates.cbegin(), uniformStates.cend() )};
		REQUIRE(cigarToString(uniformCIGAR) == "5X");

		// runs of length one at the start and end
		const std::vector<uint32_t> edgeSingletonStates{
			BAM_CINS, BAM_CMATCH, BAM_CMATCH, BAM_CMATCH, BAM_CDIFF,
		};
		const auto edgeSingletonCIGAR{isaSpace::getCIGARfromState( edgeSingletonStates.cbegin(), edgeSingletonStates.cend() )};
		REQUIRE(cigarToString(edgeSingletonCIGAR) == "1I3M1X");

		// mixed runs
		const std::vector<uint32_t> mixedStates{
			BAM_CSOFT_CLIP, BAM_CSOFT_CLIP,
			BAM_CMATCH, BAM_CMATCH, BAM_CMATCH,
			BAM_CINS,
			BAM_CDIFF, BAM_CDIFF,
			BAM_CDEL,
			BAM_CMATCH,
		};
		const auto mixedCIGAR{isaSpace::getCIGARfromState( mixedStates.cbegin(), mixedStates.cend() )};
		REQUIRE(cigarToString(mixedCIGAR) == "2S3M1I2X1D1M");
		REQUIRE_FALSE( hasZeroLengthCIGARfield(mixedCIGAR) );

		// sub-range that starts and ends inside runs
		const auto subrangeCIGAR{isaSpace::getCIGARfromState( std::next( mixedStates.cbegin() ), std::prev( mixedStates.cend(), 2 ) )};
		REQUIRE(cigarToString(subrangeCIGAR) == "1S3M1I2X");

		// round trip through the state vector reproduces the original CIGAR
		const std::vector<uint32_t> roundTripCIGAR{
			bam_cigar_gen(5,   BAM_CSOFT_CLIP),
			bam_cigar_gen(100, BAM_CMATCH),
			bam_cigar_gen(3,   BAM_CINS),
			bam_cigar_gen(20,  BAM_CMATCH),
			bam_cigar_gen(2,   BAM_CDEL),
			bam_cigar_gen(1,   BAM_CDIFF),
			bam_cigar_gen(50,  BAM_CMATCH),
			bam_cigar_gen(10,  BAM_CSOFT_CLIP),
		};
		const auto roundTripRecord{makeCIGARtestRecord(roundTripCIGAR, 500)};
		const auto roundTripStates{isaSpace::getCIGARstateVector(roundTripRecord)};
		REQUIRE(isaSpace::getCIGARfromState( roundTripStates.cbegin(), roundTripStates.cend() ) == roundTripCIGAR);

		// zero-length fields in the input CIGAR are dropped and the flanking fields merged
		const std::vector<uint32_t> zeroFieldCIGAR{
			bam_cigar_gen(0,  BAM_CSOFT_CLIP),
			bam_cigar_gen(10, BAM_CMATCH),
			bam_cigar_gen(0,  BAM_CINS),
			bam_cigar_gen(10, BAM_CMATCH),
			bam_cigar_gen(0,  BAM_CDIFF),
			bam_cigar_gen(5,  BAM_CSOFT_CLIP),
		};
		const auto zeroFieldRecord{makeCIGARtestRecord(zeroFieldCIGAR, 500)};
		const auto zeroFieldStates{isaSpace::getCIGARstateVector(zeroFieldRecord)};
		const auto cleanedCIGAR{isaSpace::getCIGARfromState( zeroFieldStates.cbegin(), zeroFieldStates.cend() )};
		REQUIRE(cigarToString(cleanedCIGAR) == "20M5S");
		REQUIRE_FALSE( hasZeroLengthCIGARfield(cleanedCIGAR) );
	}

	SECTION("Export modified BAM record") {
		const std::string originalName("originalRead");
		const std::string newName("modifiedRead");
		const std::string nucleotides("ACGTNRYKMSWBDHV");
		constexpr size_t   readLength{51}; // odd length tests the last half-byte of the packed sequence
		constexpr uint16_t originalFlag{BAM_FREVERSE | BAM_FSECONDARY};
		constexpr int32_t  originalTID{2};
		constexpr hts_pos_t originalPos{1000};
		constexpr uint8_t  originalMapQ{42};
		constexpr int32_t  originalMateTID{3};
		constexpr hts_pos_t originalMatePos{2000};
		constexpr hts_pos_t originalInsertSize{-150};
		constexpr hts_pos_t newPos{1010};

		std::string sequence;
		std::string quality;
		for (size_t iPos = 0; iPos < readLength; ++iPos) {
			sequence.push_back( nucleotides.at( iPos % nucleotides.size() ) );
			quality.push_back( static_cast<char>(iPos) );
		}
		const std::vector<uint32_t> originalCIGAR{bam_cigar_gen(readLength, BAM_CMATCH)};
		isaSpace::BAMrecordDeleter exportDeleter;
		std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> originalRecord(bam_init1(), exportDeleter);
		const int exportSetResult = bam_set1(
			originalRecord.get(),
			originalName.size(), originalName.c_str(),
			originalFlag, originalTID, originalPos, originalMapQ,
			originalCIGAR.size(), originalCIGAR.data(),
			originalMateTID, originalMatePos, originalInsertSize,
			sequence.size(), sequence.c_str(), quality.c_str(),
			0
		);
		REQUIRE(exportSetResult >= 0);
		// aux fields are not carried over to the modified record
		REQUIRE(bam_aux_update_int(originalRecord.get(), "NM", 3) == 0);
		REQUIRE(bam_get_l_aux( originalRecord.get() ) > 0);

		const std::vector<uint32_t> newCIGAR{
			bam_cigar_gen(10, BAM_CSOFT_CLIP),
			bam_cigar_gen(5,  BAM_CINS),
			bam_cigar_gen(36, BAM_CMATCH),
		};
		const auto modifiedRecord{isaSpace::exportModifiedBAMrecord(originalRecord, newName, newPos, newCIGAR)};
		REQUIRE(modifiedRecord != nullptr);
		REQUIRE(std::string( bam_get_qname( modifiedRecord.get() ) ) == newName); // NOLINT
		REQUIRE(modifiedRecord->core.flag  == originalFlag);
		REQUIRE(modifiedRecord->core.tid   == originalTID);
		REQUIRE(modifiedRecord->core.pos   == newPos);
		REQUIRE(modifiedRecord->core.qual  == originalMapQ);
		REQUIRE(modifiedRecord->core.mtid  == originalMateTID);
		REQUIRE(modifiedRecord->core.mpos  == originalMatePos);
		REQUIRE(modifiedRecord->core.isize == originalInsertSize);
		REQUIRE(modifiedRecord->core.l_qseq == static_cast<int32_t>(readLength));
		REQUIRE(getRecordCIGAR(modifiedRecord) == newCIGAR);
		REQUIRE(getRecordSequence(modifiedRecord) == sequence);
		REQUIRE(getRecordQuality(modifiedRecord)  == quality);
		REQUIRE(bam_get_l_aux( modifiedRecord.get() ) == 0);

		// the original record is untouched
		REQUIRE(std::string( bam_get_qname( originalRecord.get() ) ) == originalName); // NOLINT
		REQUIRE(originalRecord->core.pos == originalPos);
		REQUIRE(getRecordCIGAR(originalRecord) == originalCIGAR);
		REQUIRE(getRecordSequence(originalRecord) == sequence);
	}

	SECTION("Unmatch CIGAR region") {
		struct UnmatchCase {
			std::string description;
			std::vector<uint32_t> inputCIGAR;
			size_t start;
			size_t end;
			std::string correctCIGAR;
			hts_pos_t correctPositionShift;
		};
		constexpr hts_pos_t referenceStart{500};
		const std::vector<UnmatchCase> unmatchCases{
			// region at the read start: everything becomes a soft clip, the reference start moves by the reference bases consumed
			{
				"start region equal to existing soft clip",
				{bam_cigar_gen(100, BAM_CSOFT_CLIP), bam_cigar_gen(200, BAM_CMATCH)},
				0, 100, "100S200M", 0,
			},
			{
				"start region extends existing soft clip",
				{bam_cigar_gen(20, BAM_CSOFT_CLIP), bam_cigar_gen(280, BAM_CMATCH)},
				0, 100, "100S200M", 80,
			},
			{
				"start region with an insertion",
				{bam_cigar_gen(1, BAM_CMATCH), bam_cigar_gen(100, BAM_CINS), bam_cigar_gen(199, BAM_CMATCH)},
				0, 102, "102S198M", 2,
			},
			{
				"start region with an insertion inside a match",
				{bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(10, BAM_CINS), bam_cigar_gen(200, BAM_CMATCH)},
				0, 100, "100S160M", 90,
			},
			{
				"empty start region adds no 0S",
				{bam_cigar_gen(300, BAM_CMATCH)},
				0, 0, "300M", 0,
			},
			{
				"start region with zero-length leading soft clip in the input",
				{bam_cigar_gen(0, BAM_CSOFT_CLIP), bam_cigar_gen(300, BAM_CMATCH)},
				0, 50, "50S250M", 50,
			},
			{
				"deletion right after the start region is skipped",
				{bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(250, BAM_CMATCH)},
				0, 50, "50S250M", 70,
			},
			{
				"deletion inside the start region is skipped",
				{bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(250, BAM_CMATCH)},
				0, 100, "100S200M", 120,
			},
			{
				"reference skip right after the start region is skipped",
				{bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(250, BAM_CMATCH)},
				0, 50, "50S250M", 1050,
			},
			{
				"reference skip inside the start region is skipped",
				{bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(250, BAM_CMATCH)},
				0, 100, "100S200M", 1100,
			},
			{
				"adjacent deletion and reference skip right after the start region are skipped",
				{
					bam_cigar_gen(50,  BAM_CMATCH), bam_cigar_gen(5, BAM_CDEL),
					bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(250, BAM_CMATCH),
				},
				0, 50, "50S250M", 1055,
			},
			// region at the read end: everything becomes a soft clip, including insertions
			{
				"end region equal to existing soft clip",
				{bam_cigar_gen(200, BAM_CMATCH), bam_cigar_gen(100, BAM_CSOFT_CLIP)},
				200, 300, "200M100S", 0,
			},
			{
				"end region extends existing soft clip",
				{bam_cigar_gen(250, BAM_CMATCH), bam_cigar_gen(10, BAM_CSOFT_CLIP)},
				200, 260, "200M60S", 0,
			},
			{
				"end region insertions become soft clips",
				{bam_cigar_gen(150, BAM_CMATCH), bam_cigar_gen(10, BAM_CINS), bam_cigar_gen(100, BAM_CMATCH)},
				100, 260, "100M160S", 0,
			},
			{
				"deletion right before the end region is skipped",
				{bam_cigar_gen(200, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(100, BAM_CMATCH)},
				200, 300, "200M100S", 0,
			},
			{
				"deletion right before the end region with an existing soft clip is skipped",
				{
					bam_cigar_gen(200, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL),
					bam_cigar_gen(90,  BAM_CMATCH), bam_cigar_gen(10, BAM_CSOFT_CLIP),
				},
				200, 300, "200M100S", 0,
			},
			{
				"reference skip right before the end region is skipped",
				{bam_cigar_gen(200, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(100, BAM_CMATCH)},
				200, 300, "200M100S", 0,
			},
			{
				"empty end region adds no 0S",
				{bam_cigar_gen(300, BAM_CMATCH)},
				300, 300, "300M", 0,
			},
			// internal region: insertions are grouped at the region start, the rest become mismatches
			{
				"internal region without insertions adds no 0I",
				{bam_cigar_gen(300, BAM_CMATCH)},
				100, 200, "100M100X100M", 0,
			},
			{
				"internal region of only insertions adds no 0X",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(50, BAM_CINS), bam_cigar_gen(100, BAM_CMATCH)},
				100, 150, "100M50I100M", 0,
			},
			{
				"internal region ending just before an insertion adds no 0I",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(50, BAM_CINS), bam_cigar_gen(100, BAM_CMATCH)},
				50, 100, "50M50X50I100M", 0,
			},
			{
				"empty internal region adds no 0I or 0X",
				{bam_cigar_gen(300, BAM_CMATCH)},
				100, 100, "300M", 0,
			},
			{
				"empty internal region before a deletion leaves the deletion unchanged",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(100, BAM_CMATCH)},
				100, 100, "100M20D100M", 0,
			},
			{
				"empty internal region before a reference skip leaves the skip unchanged",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(100, BAM_CMATCH)},
				100, 100, "100M1000N100M", 0,
			},
			{
				"empty start region before a leading deletion leaves the deletion and start unchanged",
				{bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(300, BAM_CMATCH)},
				0, 0, "20D300M", 0,
			},
			{
				"empty region removes zero-length fields in the input",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(0, BAM_CINS), bam_cigar_gen(200, BAM_CMATCH)},
				100, 100, "300M", 0,
			},
			{
				"scattered insertions are grouped at the region start",
				{
					bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(5, BAM_CINS),
					bam_cigar_gen(20, BAM_CMATCH), bam_cigar_gen(5, BAM_CINS),
					bam_cigar_gen(20, BAM_CMATCH), bam_cigar_gen(5, BAM_CINS),
					bam_cigar_gen(50, BAM_CMATCH),
				},
				40, 130, "40M15I75X25M", 0,
			},
			{
				"grouped insertions merge with a preceding insertion",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(10, BAM_CINS), bam_cigar_gen(100, BAM_CMATCH)},
				105, 150, "100M10I40X60M", 0,
			},
			{
				"mismatches merge with flanking mismatches",
				{
					bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(10, BAM_CDIFF),
					bam_cigar_gen(90,  BAM_CMATCH), bam_cigar_gen(10, BAM_CDIFF),
					bam_cigar_gen(90,  BAM_CMATCH),
				},
				110, 200, "100M110X90M", 0,
			},
			{
				"internal region with mismatches and insertions",
				{
					bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(1,  BAM_CDIFF),
					bam_cigar_gen(99,  BAM_CMATCH), bam_cigar_gen(50, BAM_CDIFF),
					bam_cigar_gen(50,  BAM_CINS),   bam_cigar_gen(200, BAM_CMATCH),
				},
				190, 300, "100M1X89M50I60X200M", 0,
			},
			{
				"deletion inside an internal region becomes a reference skip after the mismatches",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(100, BAM_CMATCH)},
				100, 150, "100M50X20N50M", 0,
			},
			{
				"reference skip inside an internal region is moved after the mismatches",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(100, BAM_CMATCH)},
				50, 150, "50M100X1000N50M", 0,
			},
			{
				"insertions, deletions, and reference skips are grouped around the mismatches",
				{
					bam_cigar_gen(50, BAM_CMATCH), bam_cigar_gen(5,    BAM_CINS),
					bam_cigar_gen(20, BAM_CMATCH), bam_cigar_gen(10,   BAM_CDEL),
					bam_cigar_gen(20, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP),
					bam_cigar_gen(20, BAM_CMATCH), bam_cigar_gen(5,    BAM_CDEL),
					bam_cigar_gen(50, BAM_CMATCH),
				},
				40, 140, "40M5I95X1015N25M", 0,
			},
			{
				"internal region of insertions and deletions adds no 0X",
				{
					bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL),
					bam_cigar_gen(10,  BAM_CINS),   bam_cigar_gen(100, BAM_CMATCH),
				},
				100, 110, "100M10I20N100M", 0,
			},
			{
				"deletion right after an internal region is absorbed as a reference skip",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(20, BAM_CDEL), bam_cigar_gen(100, BAM_CMATCH)},
				50, 100, "50M50X20N100M", 0,
			},
			{
				"reference skip right after an internal region is absorbed",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(100, BAM_CMATCH)},
				50, 100, "50M50X1000N100M", 0,
			},
			{
				"adjacent deletion and reference skip after an internal region are absorbed with those inside",
				{
					bam_cigar_gen(60,  BAM_CMATCH), bam_cigar_gen(10,   BAM_CDEL),
					bam_cigar_gen(40,  BAM_CMATCH), bam_cigar_gen(5,    BAM_CDEL),
					bam_cigar_gen(1000, BAM_CREF_SKIP), bam_cigar_gen(100, BAM_CMATCH),
				},
				50, 100, "50M50X1015N100M", 0,
			},
			{
				"insertions inside and a reference skip after an internal region",
				{
					bam_cigar_gen(60, BAM_CMATCH), bam_cigar_gen(10,   BAM_CINS),
					bam_cigar_gen(30, BAM_CMATCH), bam_cigar_gen(1000, BAM_CREF_SKIP),
					bam_cigar_gen(100, BAM_CMATCH),
				},
				50, 100, "50M10I40X1000N100M", 0,
			},
			{
				"zero-length fields in the input are removed",
				{
					bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(0, BAM_CINS),
					bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(0, BAM_CDIFF),
					bam_cigar_gen(100, BAM_CMATCH),
				},
				150, 160, "150M10X140M", 0,
			},
			// hard clips consume neither the read nor the reference and stay at the CIGAR ends
			{
				"leading hard clip is kept with a start region",
				{bam_cigar_gen(5, BAM_CHARD_CLIP), bam_cigar_gen(100, BAM_CMATCH)},
				0, 10, "5H10S90M", 10,
			},
			{
				"leading hard and soft clips with a start region",
				{bam_cigar_gen(5, BAM_CHARD_CLIP), bam_cigar_gen(10, BAM_CSOFT_CLIP), bam_cigar_gen(90, BAM_CMATCH)},
				0, 20, "5H20S80M", 10,
			},
			{
				"leading hard clip with a deletion right after the start region",
				{bam_cigar_gen(5, BAM_CHARD_CLIP), bam_cigar_gen(10, BAM_CMATCH), bam_cigar_gen(2, BAM_CDEL), bam_cigar_gen(90, BAM_CMATCH)},
				0, 10, "5H10S90M", 12,
			},
			{
				"trailing hard clip is kept with an end region, which becomes a soft clip",
				{bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(5, BAM_CHARD_CLIP)},
				90, 100, "90M10S5H", 0,
			},
			{
				"trailing hard clip with a deletion inside the end region",
				{bam_cigar_gen(90, BAM_CMATCH), bam_cigar_gen(2, BAM_CDEL), bam_cigar_gen(10, BAM_CMATCH), bam_cigar_gen(5, BAM_CHARD_CLIP)},
				90, 100, "90M10S5H", 0,
			},
			{
				"hard clips at both ends with an internal region",
				{bam_cigar_gen(5, BAM_CHARD_CLIP), bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(7, BAM_CHARD_CLIP)},
				40, 50, "5H40M10X50M7H", 0,
			},
			{
				"hard clips at both ends with a region covering the whole read",
				{bam_cigar_gen(5, BAM_CHARD_CLIP), bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(7, BAM_CHARD_CLIP)},
				0, 100, "5H100S7H", 100,
			},
			{
				"hard clips at both ends with an empty region",
				{bam_cigar_gen(5, BAM_CHARD_CLIP), bam_cigar_gen(100, BAM_CMATCH), bam_cigar_gen(7, BAM_CHARD_CLIP)},
				40, 40, "5H100M7H", 0,
			},
		};

		for (const auto &eachCase : unmatchCases) {
			INFO(eachCase.description);
			const auto originalRecord{makeCIGARtestRecord(eachCase.inputCIGAR, referenceStart)};
			isaSpace::ReadPortion modRange;
			modRange.originalName = "unmatchedRead";
			modRange.start        = eachCase.start;
			modRange.end          = eachCase.end;
			const auto modifiedRecord{isaSpace::unmatchCIGARregion(modRange, originalRecord)};
			const auto modifiedCIGAR{getRecordCIGAR(modifiedRecord)};

			REQUIRE(cigarToString(modifiedCIGAR) == eachCase.correctCIGAR);
			REQUIRE_FALSE( hasZeroLengthCIGARfield(modifiedCIGAR) );
			REQUIRE(modifiedRecord->core.pos == referenceStart + eachCase.correctPositionShift);
			// unless the region is at the read end (where it becomes a soft clip), the alignment end on the reference is unchanged
			if (static_cast<hts_pos_t>(eachCase.end) < originalRecord->core.l_qseq) {
				REQUIRE(bam_endpos( modifiedRecord.get() ) == bam_endpos( originalRecord.get() ));
			}
			REQUIRE(bam_cigar2qlen( static_cast<int32_t>( modifiedCIGAR.size() ), modifiedCIGAR.data() ) == originalRecord->core.l_qseq);
			REQUIRE(std::string( bam_get_qname( modifiedRecord.get() ) ) == modRange.originalName); // NOLINT
			REQUIRE(modifiedRecord->core.flag == originalRecord->core.flag);
			REQUIRE(modifiedRecord->core.tid  == originalRecord->core.tid);
			REQUIRE(getRecordSequence(modifiedRecord) == getRecordSequence(originalRecord));
			REQUIRE(getRecordQuality(modifiedRecord)  == getRecordQuality(originalRecord));
		}
	}

	SECTION("Extract parent name") {
		// Parent attribute present among multiple semicolon-delimited attributes
		const std::string attrWithParent(
			"ID=exon-XM_043206943.1-1;Parent=rna-XM_043206943.1;Dbxref=GeneID:6526243"
		);
		const std::string parentResult{isaSpace::extractParentName(attrWithParent)};
		REQUIRE(parentResult == "rna-XM_043206943.1");

		// Parent attribute is the first field
		const std::string attrParentFirst("Parent=gene-LOC6526243;ID=rna-XM_043206943.1");
		const std::string parentFirstResult{isaSpace::extractParentName(attrParentFirst)};
		REQUIRE(parentFirstResult == "gene-LOC6526243");

		// Parent attribute absent
		const std::string attrNoParent("ID=rna-XM_043206943.1;Dbxref=GeneID:6526243");
		const std::string noParentResult{isaSpace::extractParentName(attrNoParent)};
		REQUIRE( noParentResult.empty() );

		// Empty attribute string
		const std::string emptyAttr;
		const std::string emptyAttrResult{isaSpace::extractParentName(emptyAttr)};
		REQUIRE( emptyAttrResult.empty() );

		// Parent attribute with an empty value, followed by other attributes and as the last attribute
		REQUIRE( isaSpace::extractParentName("Parent=;ID=rna-XM_043206943.1").empty() );
		REQUIRE( isaSpace::extractParentName("ID=rna-XM_043206943.1;Parent=").empty() );

		// attributes shorter than the token are skipped, not matched past their end
		REQUIRE(isaSpace::extractParentName("ID;Parent=gene-LOC6526243") == "gene-LOC6526243");
		REQUIRE(isaSpace::extractParentName("Par;Parent=gene-LOC6526243") == "gene-LOC6526243");
	}

	SECTION("Stringify unmapped regions") {
		isaSpace::BinomialWindowParameters windowParams;
		windowParams.windowSize             = 50;     // NOLINT
		windowParams.currentProbability     = 0.25F;  // NOLINT
		windowParams.alternativeProbability = 0.99F;  // NOLINT
		windowParams.bicDifferenceThreshold = 200.0F; // NOLINT
		constexpr hts_pos_t correctMidStart{741};
		constexpr hts_pos_t correctMidEnd{999};
		constexpr int32_t   correctWindowSize{50};

		// record with a poorly mapped region in the middle
		const std::string midBAMname("../tests/longSCmid.bam");
		isaSpace::BAMsafeReader midBAMfile(midBAMname);
		const auto midBAMheader{midBAMfile.getHeaderCopy()};
		const auto midRecordPtr{midBAMfile.getNextRecord()};
		isaSpace::BAMrecord midBAMrecord( midRecordPtr.first.get(), midBAMheader.get() );

		isaSpace::bamGFFvector midVector{ { midBAMrecord, isaSpace::ExonGroup{} } };
		const auto badRegionStr{isaSpace::stringifyUnmappedRegions(midVector.cbegin(), midVector.cend(), windowParams)};

		// one poorly mapped region produces exactly one output line
		REQUIRE(
			std::count_if(
				badRegionStr.cbegin(),
				badRegionStr.cend(),
				[](char eachChar) { return eachChar == '\n'; }
			) == 1
		);

		// parse the line and check the tab-delimited fields
		std::stringstream badRegionStream(badRegionStr);
		std::string field;
		badRegionStream >> field;                   // read name
		badRegionStream >> field;
		REQUIRE(stoi(field) > 0);                   // read length
		badRegionStream >> field;
		REQUIRE(stoi(field) == correctMidStart);    // unmapped start
		badRegionStream >> field;
		REQUIRE(stoi(field) == correctMidEnd);      // unmapped end
		badRegionStream >> field;
		REQUIRE(stoi(field) == correctWindowSize);  // window size

		// fully mapped record produces empty output
		const std::string straightBAMname("../tests/oneRecord.bam");
		isaSpace::BAMsafeReader straightBAMfile(straightBAMname);
		const auto straightBAMheader{straightBAMfile.getHeaderCopy()};
		const auto straightRecordPtr{straightBAMfile.getNextRecord()};
		isaSpace::BAMrecord straightBAMrecord( straightRecordPtr.first.get(), straightBAMheader.get() );

		isaSpace::bamGFFvector straightVector{ { straightBAMrecord, isaSpace::ExonGroup{} } };
		const auto goodRegionStr{isaSpace::stringifyUnmappedRegions(straightVector.cbegin(), straightVector.cend(), windowParams)};
		REQUIRE( goodRegionStr.empty() );
	}

	SECTION("Get unmapped regions and FASTQ") {
		isaSpace::BinomialWindowParameters windowParams;
		windowParams.windowSize             = 50;     // NOLINT
		windowParams.currentProbability     = 0.25F;  // NOLINT
		windowParams.alternativeProbability = 0.99F;  // NOLINT
		windowParams.bicDifferenceThreshold = 200.0F; // NOLINT
		constexpr hts_pos_t correctMidStart{741};
		constexpr hts_pos_t correctMidEnd{999};
		constexpr int correctFQnewlines{4}; // @header, sequence, +, quality

		// record with a poorly mapped region in the middle
		const std::string midBAMname("../tests/longSCmid.bam");
		isaSpace::BAMsafeReader midBAMfile(midBAMname);
		const auto midBAMheader{midBAMfile.getHeaderCopy()};
		const auto midRecordPtr{midBAMfile.getNextRecord()};
		isaSpace::BAMrecord midBAMrecord( midRecordPtr.first.get(), midBAMheader.get() );

		isaSpace::bamGFFvector midVector{ { midBAMrecord, isaSpace::ExonGroup{} } };
		const auto badRegionFQ{isaSpace::getUnmappedRegionsAndFASTQ(midVector.cbegin(), midVector.cend(), windowParams)};

		// .first: stats string matches the stringifyUnmappedRegions format
		REQUIRE( !badRegionFQ.first.empty() );
		std::stringstream statsStream(badRegionFQ.first);
		std::string field;
		statsStream >> field;                    // read name
		statsStream >> field;
		REQUIRE(stoi(field) > 0);                // read length
		statsStream >> field;
		REQUIRE(stoi(field) == correctMidStart); // unmapped start
		statsStream >> field;
		REQUIRE(stoi(field) == correctMidEnd);   // unmapped end

		// .second: FASTQ string has @header, sequence, +, quality
		REQUIRE( !badRegionFQ.second.empty() );
		REQUIRE(badRegionFQ.second.front() == '@');
		REQUIRE(
			std::count_if(
				badRegionFQ.second.cbegin(),
				badRegionFQ.second.cend(),
				[](char eachChar) { return eachChar == '\n'; }
			) == correctFQnewlines
		);
		// FASTQ header contains the unmapped region boundaries
		REQUIRE(badRegionFQ.second.find( std::to_string(correctMidStart) ) != std::string::npos);
		REQUIRE(badRegionFQ.second.find( std::to_string(correctMidEnd) )   != std::string::npos);

		// fully mapped record produces empty output for both fields
		const std::string straightBAMname("../tests/oneRecord.bam");
		isaSpace::BAMsafeReader straightBAMfile(straightBAMname);
		const auto straightBAMheader{straightBAMfile.getHeaderCopy()};
		const auto straightRecordPtr{straightBAMfile.getNextRecord()};
		isaSpace::BAMrecord straightBAMrecord( straightRecordPtr.first.get(), straightBAMheader.get() );

		isaSpace::bamGFFvector straightVector{{straightBAMrecord, isaSpace::ExonGroup{}}};
		const auto goodFQ{isaSpace::getUnmappedRegionsAndFASTQ(straightVector.cbegin(), straightVector.cend(), windowParams)};
		REQUIRE( goodFQ.first.empty() );
		REQUIRE( goodFQ.second.empty() );
	}

	SECTION("Open BGZF file for appending") {
		const std::string tempBAMname("../tests/openBGZFtest_temp.bam");

		// fresh path: returns a valid non-null handle
		{
			const auto bgzfHandle{isaSpace::openBGZFtoAppend(tempBAMname)};
			REQUIRE(bgzfHandle != nullptr);
		}

		// pre-existing file is deleted and a new handle is opened successfully
		{
			std::ofstream preExisting(tempBAMname);
			preExisting << "pre-existing content";
			preExisting.close();
			const auto bgzfHandle2{isaSpace::openBGZFtoAppend(tempBAMname)};
			REQUIRE(bgzfHandle2 != nullptr);
		}

		const auto throwAway{std::filesystem::remove(tempBAMname)};
	}

	SECTION("Parse command line flags") {
		// standard --flag value pairs
		std::vector<std::string> argStrings1{"program", "--input-bam", "test.bam", "--threads", "4"};
		std::vector<char *> argPtrs1;
		argPtrs1.reserve( argStrings1.size() );
		for (auto &eachStr : argStrings1) {
			argPtrs1.push_back( eachStr.data() ); 
		}
		int argc1 = static_cast<int>( argPtrs1.size() );
		const auto result1{isaSpace::parseCL( argc1, argPtrs1.data() )};
		REQUIRE(result1.at("input-bam") == "test.bam");
		REQUIRE(result1.at("threads")   == "4");
		REQUIRE(result1.size() == 2);

		// bare flag with no following value is stored as "set"
		std::vector<std::string> argStrings2{"program", "--unsorted-output"};
		std::vector<char *> argPtrs2;
		argPtrs2.reserve( argStrings2.size() );
		for (auto &eachStr : argStrings2) {
			argPtrs2.push_back( eachStr.data() ); 
		}
		int argc2 = static_cast<int>( argPtrs2.size() );
		const auto result2{isaSpace::parseCL( argc2, argPtrs2.data() )};
		REQUIRE(result2.at("unsorted-output") == "set");

		// flag followed immediately by another flag: first is stored as "set"
		std::vector<std::string> argStrings3{"program", "--input-bam", "--out", "result.tsv"};
		std::vector<char *> argPtrs3;
		argPtrs3.reserve( argStrings3.size() );
		for (auto &eachStr : argStrings3) {
			argPtrs3.push_back( eachStr.data() ); 
		}
		int argc3 = static_cast<int>( argPtrs3.size() );
		const auto result3{isaSpace::parseCL( argc3, argPtrs3.data() )};
		REQUIRE(result3.at("input-bam") == "set");
		REQUIRE(result3.at("out")       == "result.tsv");
	}

	SECTION("Extract command line info") {
		std::unordered_map<std::string, int>         intVars;
		std::unordered_map<std::string, float>       floatVars;
		std::unordered_map<std::string, std::string> strVars;
		constexpr float correctDefaultCutOff{0.99F};
		constexpr float correctSetCutOff{0.95F};

		// empty map throws
		const std::unordered_map<std::string, std::string> emptyMap;
		REQUIRE_THROWS_WITH(
			isaSpace::extractCLinfo(emptyMap, intVars, floatVars, strVars),
			Catch::Matchers::StartsWith("No command line flags specified")
		);

		// all required flags present; optional flags fall back to defaults
		const std::unordered_map<std::string, std::string> minimalCLI{
			{"input-bam",    "reads.bam"},
			{"input-gff",    "annotation.gff"},
			{"out",          "results.tsv"},
			{"remapped-bam", "remap.bam"},
		};
		isaSpace::extractCLinfo(minimalCLI, intVars, floatVars, strVars);
		REQUIRE(strVars.at("input-bam")       == "reads.bam");
		REQUIRE(strVars.at("input-gff")       == "annotation.gff");
		REQUIRE(strVars.at("out")             == "results.tsv");
		REQUIRE(strVars.at("remapped-bam")    == "remap.bam");
		REQUIRE(strVars.at("out-fastq")       == "NULL");
		REQUIRE(strVars.at("unsorted-output") == "unset");
		REQUIRE(intVars.at("threads")         == -1);
		REQUIRE(intVars.at("window-size")     == 75); // NOLINT
		REQUIRE( floatVars.at("remap-cutoff") == Catch::Approx(correctDefaultCutOff) );

		// optional flags provided explicitly override defaults
		const std::unordered_map<std::string, std::string> fullCLI{
			{"input-bam",       "reads.bam"},
			{"input-gff",       "annotation.gff"},
			{"out",             "results.tsv"},
			{"remapped-bam",    "remap.bam"},
			{"threads",         "8"},
			{"window-size",     "100"},
			{"remap-cutoff",    "0.95"},
			{"out-fastq",       "out.fq"},
			{"unsorted-output", "set"},
		};
		isaSpace::extractCLinfo(fullCLI, intVars, floatVars, strVars);
		REQUIRE(intVars.at("threads")         == 8);    // NOLINT
		REQUIRE(intVars.at("window-size")     == 100);  // NOLINT
		REQUIRE( floatVars.at("remap-cutoff") == Catch::Approx(correctSetCutOff) );
		REQUIRE(strVars.at("out-fastq")       == "out.fq");
		REQUIRE(strVars.at("unsorted-output") == "set");

		// missing required flag throws with the flag name in the message
		const std::unordered_map<std::string, std::string> missingRequired{
			{"input-bam", "reads.bam"},
			{"input-gff", "annotation.gff"},
			{"out",       "results.tsv"},
			// "remapped-bam" intentionally absent
		};
		REQUIRE_THROWS_WITH(
			isaSpace::extractCLinfo(missingRequired, intVars, floatVars, strVars),
			Catch::Matchers::StartsWith("ERROR: remapped-bam")
		);
	}

	// Created by Claude
	SECTION("Append BAM records") {
		// Empty readNamesWithPositions returns an empty failedReads vector without
		// touching the file handle (null handle is safe when the loop never executes)
		{
			isaSpace::BGZFhandleDeleter bgzfDeleter;
			std::unique_ptr<BGZF, isaSpace::BGZFhandleDeleter> nullHandle(nullptr, bgzfDeleter);
			const std::vector< std::pair<std::string, hts_pos_t> > emptyNames;
			std::unordered_map< std::string, std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > > emptyRecords;
			const auto failedEmpty = isaSpace::appendBAMrecords(nullHandle, emptyNames, emptyRecords);
			REQUIRE( failedEmpty.empty() );
		}

		// A record that htslib refuses to write is reported as failed, while the other reads are written.
		// bam_write1 rejects positions that do not fit the 32-bit BAM position field before writing anything.
		{
			const std::string tempBAMname("../tests/appendFailureTemp.bam");
			isaSpace::BGZFhandleDeleter bgzfDeleter;
			std::unique_ptr<BGZF, isaSpace::BGZFhandleDeleter> outHandle(
				bgzf_open(tempBAMname.c_str(), "w"),
				bgzfDeleter
			);
			REQUIRE(outHandle != nullptr);

			const std::string goodReadName("writableRead");
			const std::string badReadName("tooFarRead");
			constexpr hts_pos_t goodPosition{1000};
			constexpr hts_pos_t tooFarPosition{static_cast<hts_pos_t>(INT32_MAX) + 1};
			std::unordered_map< std::string, std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > > records;
			records[goodReadName].emplace_back( makeCIGARtestRecord({bam_cigar_gen(50, BAM_CMATCH)}, goodPosition) );
			records[badReadName].emplace_back( makeCIGARtestRecord({bam_cigar_gen(50, BAM_CMATCH)}, tooFarPosition) );
			const std::vector< std::pair<std::string, hts_pos_t> > names{
				{goodReadName, goodPosition},
				{badReadName, tooFarPosition},
			};
			const auto failedWrites = isaSpace::appendBAMrecords(outHandle, names, records);
			REQUIRE(failedWrites.size() == 1);
			REQUIRE(failedWrites.front() == badReadName);

			outHandle.reset();
			std::filesystem::remove(tempBAMname);
		}

		// Normal write; cannot guarantee success as it is up to HTSLIB
		{
			const std::string tempBAMname("../tests/appendBAMrecordsTemp.bam");
			isaSpace::BGZFhandleDeleter bgzfDeleter;
			std::unique_ptr<BGZF, isaSpace::BGZFhandleDeleter> outHandle(
				bgzf_open(tempBAMname.c_str(), "w"),
				bgzfDeleter
			);
			REQUIRE(outHandle != nullptr);

			constexpr uint32_t readLen{50};
			const std::string readName("normalRead");
			const std::string seq(readLen, 'A');
			const std::string qual(readLen, '~');
			constexpr std::array<uint32_t, 1> normalCIGAR{ bam_cigar_gen(readLen, BAM_CMATCH) };
			isaSpace::BAMrecordDeleter recDeleter;
			std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> record(bam_init1(), recDeleter);
			int32_t setRes = bam_set1( // NOLINT
				record.get(),
				readName.size(), readName.c_str(),
				0, 0, 1000, 60, // NOLINT
				normalCIGAR.size(), normalCIGAR.data(),
				0, 0, static_cast<hts_pos_t>(readLen),
				readLen, seq.c_str(), qual.c_str(), 0
			);
			const std::vector< std::pair<std::string, hts_pos_t> > normalNames{ {readName, 1000} }; // NOLINT
			std::unordered_map< std::string, std::vector< std::unique_ptr<bam1_t, isaSpace::BAMrecordDeleter> > > normalRecords;
			normalRecords[readName].emplace_back( std::move(record) );
			const auto failedWrites = isaSpace::appendBAMrecords(outHandle, normalNames, normalRecords);
			// Write success controlled by HTSLIB code,
			// so I cannot guarantee success, thus not requiring empty vector.
			// There must not be more failed than input records.
			REQUIRE( failedWrites.size() <= normalNames.size() );

			outHandle.reset();
			std::filesystem::remove(tempBAMname);
		}
	}
}

TEST_CASE("Exon range extraction works") {
	constexpr size_t nExons{5};
	constexpr std::array<std::pair<hts_pos_t, hts_pos_t>, nExons> testExonSpans{
		std::pair<hts_pos_t, hts_pos_t>{50812, 50970},
		std::pair<hts_pos_t, hts_pos_t>{52164, 52649},
		std::pair<hts_pos_t, hts_pos_t>{52164, 52649},
		std::pair<hts_pos_t, hts_pos_t>{55522, 56102},
		std::pair<hts_pos_t, hts_pos_t>{56205, 56835},
	};
	const std::string testGeneName("testGene");
	// negative strand
	char strand{'-'};
	std::set< std::pair<hts_pos_t, hts_pos_t> > testSet;
	std::copy( testExonSpans.cbegin(), testExonSpans.cend(), std::inserter( testSet, testSet.end() ) );
	isaSpace::ExonGroup testExonGroupNeg(testGeneName, strand, testSet);
	constexpr size_t correctNexons{4};
	REQUIRE(testExonGroupNeg.nExons()  == correctNexons);
	REQUIRE(testExonGroupNeg.strand()  == strand);
	REQUIRE(testExonGroupNeg.at(1).first  == testExonSpans.at(1).first);
	REQUIRE(testExonGroupNeg.at(1).second == testExonSpans.at(1).second);
	auto fullSpan{testExonGroupNeg.geneSpan()};
	REQUIRE(fullSpan.first  == testExonSpans.front().first);
	REQUIRE(fullSpan.second == testExonSpans.back().second);
	auto firstExon{testExonGroupNeg.firstExonSpan()};
	REQUIRE(firstExon.first  == testExonSpans.back().first);
	REQUIRE(firstExon.second == testExonSpans.back().second);
	auto firstIntron{testExonGroupNeg.getFirstIntronSpan()};
	REQUIRE(firstIntron.first  == testExonSpans.at(3).second);
	REQUIRE(firstIntron.second == testExonSpans.at(4).first);
	// positive strand
	strand = '+';
	isaSpace::ExonGroup testExonGroupPos(testGeneName, strand, testSet);
	REQUIRE( !testExonGroupPos.empty() );
	REQUIRE(testExonGroupPos.nExons()  == correctNexons);
	REQUIRE(testExonGroupPos.strand()  == strand);
	REQUIRE(testExonGroupNeg.at(1).first  == testExonSpans.at(1).first);
	REQUIRE(testExonGroupNeg.at(1).second == testExonSpans.at(1).second);
	fullSpan = testExonGroupPos.geneSpan();
	REQUIRE(fullSpan.first  == testExonSpans.front().first);
	REQUIRE(fullSpan.second == testExonSpans.back().second);
	firstExon = testExonGroupPos.firstExonSpan();
	REQUIRE(firstExon.first  == testExonSpans.front().first);
	REQUIRE(firstExon.second == testExonSpans.front().second);
	firstIntron = testExonGroupPos.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == testExonSpans.at(0).second);
	REQUIRE(firstIntron.second == testExonSpans.at(1).first);
	// undetermined strand, assumed positive
	strand = '.';
	isaSpace::ExonGroup testExonGroupUnd(testGeneName, strand, testSet);
	REQUIRE(testExonGroupUnd.nExons()  == correctNexons);
	REQUIRE(testExonGroupUnd.strand()  == '+');
	REQUIRE(testExonGroupNeg.at(1).first  == testExonSpans.at(1).first);
	REQUIRE(testExonGroupNeg.at(1).second == testExonSpans.at(1).second);
	fullSpan = testExonGroupUnd.geneSpan();
	REQUIRE(fullSpan.first  == testExonSpans.front().first);
	REQUIRE(fullSpan.second == testExonSpans.back().second);
	firstExon = testExonGroupUnd.firstExonSpan();
	REQUIRE(firstExon.first  == testExonSpans.front().first);
	REQUIRE(firstExon.second == testExonSpans.front().second);
	firstIntron = testExonGroupUnd.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == testExonSpans.at(0).second);
	REQUIRE(firstIntron.second == testExonSpans.at(1).first);

	// Overlapping first exons and other anomalies
	constexpr std::array<std::pair<hts_pos_t, hts_pos_t>, 3> overExonSpans{
		std::pair<hts_pos_t, hts_pos_t>{50812, 50970},
		std::pair<hts_pos_t, hts_pos_t>{50812, 51000},
		std::pair<hts_pos_t, hts_pos_t>{52164, 52649},
	};
	testSet.clear();
	std::copy( overExonSpans.cbegin(), overExonSpans.cend(), std::inserter( testSet, testSet.end() ) );
	strand = '+';
	isaSpace::ExonGroup testExonGroupOvr(testGeneName, strand, testSet);
	firstIntron = testExonGroupOvr.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == overExonSpans.at(1).second);
	REQUIRE(firstIntron.second == overExonSpans.at(2).first);
	strand = '-';
	isaSpace::ExonGroup testExonGroupOvrNeg(testGeneName, strand, testSet);
	firstIntron = testExonGroupOvrNeg.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == overExonSpans.at(1).second);
	REQUIRE(firstIntron.second == overExonSpans.at(2).first);
	strand = '+';
	testSet.clear();
	std::copy( overExonSpans.cbegin(), overExonSpans.cbegin() + 1, std::inserter( testSet, testSet.end() ) );
	isaSpace::ExonGroup testExonGroupOE(testGeneName, strand, testSet);
	firstIntron = testExonGroupOE.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == -1);
	REQUIRE(firstIntron.second == -1);
	strand = '-';
	isaSpace::ExonGroup testExonGroupOEneg(testGeneName, strand, testSet);
	firstIntron = testExonGroupOEneg.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == -1);
	REQUIRE(firstIntron.second == -1);
	strand = '+';
	testSet.clear();
	std::copy( overExonSpans.cbegin(), overExonSpans.cbegin() + 2, std::inserter( testSet, testSet.end() ) );
	isaSpace::ExonGroup testExonGroupTE(testGeneName, strand, testSet);
	firstIntron = testExonGroupTE.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == -1);
	REQUIRE(firstIntron.second == -1);
	strand = '-';
	isaSpace::ExonGroup testExonGroupTEneg(testGeneName, strand, testSet);
	firstIntron = testExonGroupTEneg.getFirstIntronSpan();
	REQUIRE(firstIntron.first  == -1);
	REQUIRE(firstIntron.second == -1);
	
	// exon index functions only tested once: they do not depend on strand
	constexpr hts_pos_t positionBefore{49000};
	constexpr hts_pos_t positionInMiddle{52500};
	constexpr hts_pos_t positionAfter{59000};
	constexpr uint16_t  correctPosBefore{0};
	constexpr uint16_t  correctPosMidF{2};
	constexpr uint16_t  correctPosMidL{1};
	constexpr uint16_t  correctPosAfter{3};
	REQUIRE(testExonGroupPos.firstExonAfter(positionBefore)   == correctPosBefore);
	REQUIRE(testExonGroupPos.firstExonAfter(positionInMiddle) == correctPosMidF);
	REQUIRE(testExonGroupPos.firstExonAfter(positionAfter)    == correctPosAfter);
	REQUIRE(testExonGroupPos.firstOverlappingExon(positionBefore)   == correctPosBefore);
	REQUIRE(testExonGroupPos.firstOverlappingExon(positionInMiddle) == correctPosMidL);
	REQUIRE(testExonGroupPos.firstOverlappingExon(positionAfter)    == correctPosAfter);
	REQUIRE(testExonGroupPos.lastExonBefore(positionBefore)   == correctPosBefore);
	REQUIRE(testExonGroupPos.lastExonBefore(positionInMiddle) == correctPosMidL);
	REQUIRE(testExonGroupPos.lastExonBefore(positionAfter)    == correctPosAfter);
	REQUIRE(testExonGroupPos.lastOverlappingExon(positionBefore)   == correctPosBefore);
	REQUIRE(testExonGroupPos.lastOverlappingExon(positionInMiddle) == correctPosMidF);
	REQUIRE(testExonGroupPos.lastOverlappingExon(positionAfter)    == correctPosAfter);

	// Per-exon alignment quality tests
	std::unique_ptr<sam_hdr_t, void(*)(sam_hdr_t *)> commonBAMheader(
		sam_hdr_init(),
		[](sam_hdr_t *samHeader) {
			sam_hdr_destroy(samHeader);
		}
	);
	int headRes = sam_hdr_add_line(commonBAMheader.get(), "HD", "VN", "1.6", "SO", "unknown", NULL); // NOLINT
	headRes     = sam_hdr_add_line(commonBAMheader.get(), "SQ", "SN", "test", "LN", "100000", NULL); // NOLINT
	const std::string tstQname("testQueryName");
	constexpr uint16_t  flag{0};
	constexpr int32_t   tid{0};
	constexpr uint8_t   mapq{60};

	// Simple no mismatch alignments
	constexpr std::array<uint32_t, 7> simpleCIGAR{
		bam_cigar_gen(159,  BAM_CMATCH),
		bam_cigar_gen(1193, BAM_CREF_SKIP),
		bam_cigar_gen(486,  BAM_CMATCH),
		bam_cigar_gen(2872, BAM_CREF_SKIP),
		bam_cigar_gen(581,  BAM_CMATCH),
		bam_cigar_gen(102,  BAM_CREF_SKIP),
		bam_cigar_gen(631,  BAM_CMATCH),
	};
	const std::string tstSeq1(bam_cigar2qlen( simpleCIGAR.size(), simpleCIGAR.data() ), 'A');
	const std::string tstQual1(tstSeq1.size(), '~');
	std::unique_ptr<bam1_t, void(*)(bam1_t *)> bamRecordPtr1(
		bam_init1(),
		[](bam1_t *bamRecord){
			bam_destroy1(bamRecord);
		}
	);
	int bamSetRes = bam_set1(
		bamRecordPtr1.get(),
		tstQname.size(),
		tstQname.c_str(),
		flag,
		tid,
		testExonSpans.front().first - 1,
		mapq,
		simpleCIGAR.size(),
		simpleCIGAR.data(),
		0,
		0,
		static_cast<hts_pos_t>( tstSeq1.size() ),
		tstSeq1.size(),
		tstSeq1.c_str(),
		tstQual1.c_str(),
		0
	);
	isaSpace::BAMrecord bamRecord1( bamRecordPtr1.get(), commonBAMheader.get() );
	std::vector<float> exonCoverage{testExonGroupPos.getExonCoverageQuality(bamRecord1)};
	REQUIRE( exonCoverage.size() == testExonGroupPos.nExons() );
	REQUIRE(
		std::all_of(exonCoverage.cbegin(), exonCoverage.cend(), [](float val) {return val == 1.0F;})
	);
	std::vector<float> bestExonCoverage{testExonGroupPos.getBestExonCoverageQuality(bamRecord1)};
	REQUIRE(
		std::equal(
			exonCoverage.cbegin(),
			exonCoverage.cend(),
			bestExonCoverage.cbegin()
		)
	);

	// Read starts early
	constexpr hts_pos_t earlyStartPos{49999}; // must be base-0
	constexpr float qsCutOff{0.95};
	constexpr std::array<uint32_t, 14> earlyCigarFields{
		bam_cigar_gen(100,  BAM_CSOFT_CLIP),
		bam_cigar_gen(821,  BAM_CMATCH),
		bam_cigar_gen(2,    BAM_CINS),
		bam_cigar_gen(50,   BAM_CMATCH),
		bam_cigar_gen(5,    BAM_CDEL),
		bam_cigar_gen(95,   BAM_CMATCH),
		bam_cigar_gen(1193, BAM_CREF_SKIP),
		bam_cigar_gen(486,  BAM_CMATCH),
		bam_cigar_gen(2872, BAM_CDEL),
		bam_cigar_gen(500,  BAM_CMATCH),
		bam_cigar_gen(1,    BAM_CDIFF),
		bam_cigar_gen(80,   BAM_CMATCH),
		bam_cigar_gen(102,  BAM_CREF_SKIP),
		bam_cigar_gen(604,  BAM_CMATCH),
	};
	const std::string tstSeq2(bam_cigar2qlen( earlyCigarFields.size(), earlyCigarFields.data() ), 'A');
	const std::string tstQual2(tstSeq2.size(), '~');
	std::unique_ptr<bam1_t, void(*)(bam1_t *)> bamRecordPtr2(
		bam_init1(),
		[](bam1_t *bamRecord){
			bam_destroy1(bamRecord);
		}
	);
	bamSetRes = bam_set1(
		bamRecordPtr2.get(),
		tstQname.size(),
		tstQname.c_str(),
		flag,
		tid,
		earlyStartPos,
		mapq,
		earlyCigarFields.size(),
		earlyCigarFields.data(),
		0,
		0,
		static_cast<hts_pos_t>( tstSeq2.size() ),
		tstSeq2.size(),
		tstSeq2.c_str(),
		tstQual2.c_str(),
		0
	);
	isaSpace::BAMrecord bamRecord2( bamRecordPtr2.get(), commonBAMheader.get() );
	exonCoverage.clear();
	exonCoverage = testExonGroupPos.getExonCoverageQuality(bamRecord2);
	REQUIRE( exonCoverage.size() == testExonGroupPos.nExons() );
	REQUIRE(
		std::count_if(exonCoverage.cbegin(), exonCoverage.cend(), [](float val) {return val == 1.0F;}) == 1
	);
	REQUIRE(
		std::all_of(exonCoverage.cbegin(), exonCoverage.cend(), [&qsCutOff](float val) {return val > qsCutOff;})
	);
	bestExonCoverage.clear();
	bestExonCoverage = testExonGroupPos.getBestExonCoverageQuality(bamRecord2);
	REQUIRE(
		std::equal(
			exonCoverage.cbegin(),
			exonCoverage.cend(),
			bestExonCoverage.cbegin()
		)
	);

	// Read starts in the middle of an exon
	constexpr hts_pos_t lateStartPos{52299};
	constexpr std::array<uint32_t, 5> lateCigarFields{
		bam_cigar_gen(350,  BAM_CMATCH),
		bam_cigar_gen(2872, BAM_CREF_SKIP),
		bam_cigar_gen(581,  BAM_CMATCH),
		bam_cigar_gen(102,  BAM_CREF_SKIP),
		bam_cigar_gen(701,  BAM_CMATCH),
	};
	const std::string tstSeq3(bam_cigar2qlen( lateCigarFields.size(), lateCigarFields.data() ), 'A');
	const std::string tstQual3(tstSeq3.size(), '~');
	std::unique_ptr<bam1_t, void(*)(bam1_t *)> bamRecordPtr3(
		bam_init1(),
		[](bam1_t *bamRecord){
			bam_destroy1(bamRecord);
		}
	);
	bamSetRes = bam_set1(
		bamRecordPtr3.get(),
		tstQname.size(),
		tstQname.c_str(),
		flag,
		tid,
		lateStartPos,
		mapq,
		lateCigarFields.size(),
		lateCigarFields.data(),
		0,
		0,
		static_cast<hts_pos_t>( tstSeq3.size() ),
		tstSeq3.size(),
		tstSeq3.c_str(),
		tstQual3.c_str(),
		0
	);
	isaSpace::BAMrecord bamRecord3( bamRecordPtr3.get(), commonBAMheader.get() );
	exonCoverage.clear();
	exonCoverage = testExonGroupPos.getExonCoverageQuality(bamRecord3);
	REQUIRE( exonCoverage.size() == testExonGroupPos.nExons() );
	REQUIRE(
		std::count_if(exonCoverage.cbegin(), exonCoverage.cend(), [](float val) {return val == 1.0F;}) == 2
	);
	REQUIRE(
		std::count_if(exonCoverage.cbegin(), exonCoverage.cend(), [](float val) {return val == 0.0F;}) == 1
	);
	REQUIRE(
		std::count_if(exonCoverage.cbegin(), exonCoverage.cend(), [](float val) {return val > 0.0F;}) == 3
	);
	bestExonCoverage.clear();
	bestExonCoverage = testExonGroupPos.getBestExonCoverageQuality(bamRecord3);
	REQUIRE(
		std::equal(
			exonCoverage.cbegin(),
			exonCoverage.cend(),
			bestExonCoverage.cbegin()
		)
	);

	// Negative strand tests
	constexpr std::array<uint32_t, 14> negativeCigarFields{
		bam_cigar_gen(821,  BAM_CMATCH),
		bam_cigar_gen(2,    BAM_CINS),
		bam_cigar_gen(50,   BAM_CMATCH),
		bam_cigar_gen(5,    BAM_CDEL),
		bam_cigar_gen(95,   BAM_CMATCH),
		bam_cigar_gen(1193, BAM_CREF_SKIP),
		bam_cigar_gen(486,  BAM_CMATCH),
		bam_cigar_gen(2872, BAM_CDEL),
		bam_cigar_gen(500,  BAM_CMATCH),
		bam_cigar_gen(1,    BAM_CDIFF),
		bam_cigar_gen(80,   BAM_CMATCH),
		bam_cigar_gen(102,  BAM_CREF_SKIP),
		bam_cigar_gen(500,  BAM_CMATCH),
		bam_cigar_gen(100,  BAM_CSOFT_CLIP),
	};
	const std::string tstSeq4(bam_cigar2qlen( negativeCigarFields.size(), negativeCigarFields.data() ), 'A');
	const std::string tstQual4(tstSeq4.size(), '~');
	std::unique_ptr<bam1_t, void(*)(bam1_t *bamRecord)> bamRecordPtr4(
		bam_init1(),
		[](bam1_t *bamRecord){
			bam_destroy1(bamRecord);
		}
	);
	bamSetRes = bam_set1(
		bamRecordPtr4.get(),
		tstQname.size(),
		tstQname.c_str(),
		flag,
		tid,
		earlyStartPos,
		mapq,
		negativeCigarFields.size(),
		negativeCigarFields.data(),
		0,
		0,
		static_cast<hts_pos_t>( tstSeq4.size() ),
		tstSeq4.size(),
		tstSeq4.c_str(),
		tstQual4.c_str(),
		0
	);
	isaSpace::BAMrecord bamRecord4( bamRecordPtr4.get(), commonBAMheader.get() );
	exonCoverage.clear();
	exonCoverage = testExonGroupNeg.getExonCoverageQuality(bamRecord4);
	REQUIRE( exonCoverage.size() == testExonGroupPos.nExons() );
	REQUIRE(
		std::count_if(exonCoverage.cbegin(), exonCoverage.cend(), [](float val) {return val == 1.0F;}) == 1
	);
	REQUIRE(
		std::count_if(exonCoverage.cbegin(), exonCoverage.cend(), [&qsCutOff](float val) {return val > qsCutOff;}) == 3
	);
	bestExonCoverage.clear();
	bestExonCoverage = testExonGroupNeg.getBestExonCoverageQuality(bamRecord4);
	REQUIRE(
		std::equal(
			exonCoverage.cbegin(),
			exonCoverage.cend(),
			bestExonCoverage.cbegin()
		)
	);

	// Empty ExonGroup returns sentinel values from span and length accessors
	const isaSpace::ExonGroup emptyExonGroup;
	REQUIRE( emptyExonGroup.geneSpan().first     == -1 );
	REQUIRE( emptyExonGroup.geneSpan().second    == -1 );
	REQUIRE( emptyExonGroup.firstExonSpan().first  == -1 );
	REQUIRE( emptyExonGroup.firstExonSpan().second == -1 );
	REQUIRE( emptyExonGroup.firstExonLength() == 0 );
	REQUIRE( emptyExonGroup.empty() );
	REQUIRE( emptyExonGroup.getFirstIntronSpan().first  == -1 );
	REQUIRE( emptyExonGroup.getFirstIntronSpan().second == -1 );
	// strand does not matter for an empty group
	std::set< std::pair<hts_pos_t, hts_pos_t> > noExons;
	const isaSpace::ExonGroup emptyNegExonGroup(testGeneName, '-', noExons);
	REQUIRE( emptyNegExonGroup.getFirstIntronSpan().first  == -1 );
	REQUIRE( emptyNegExonGroup.getFirstIntronSpan().second == -1 );

	// getBestExonCoverageQuality returns empty for a default-constructed (unmapped) BAMrecord
	const isaSpace::BAMrecord defaultBAMrec;
	REQUIRE( testExonGroupPos.getBestExonCoverageQuality(defaultBAMrec).empty() );
}

TEST_CASE("Read match window statistics work") {
	constexpr size_t vecLength{20};
	constexpr std::vector< std::pair<float, hts_pos_t> >::difference_type subWindow{5};
	constexpr float hiProb{0.99F};
	constexpr float loProb{0.25F};
	constexpr float bicDiffCutOff{50.0F};
	isaSpace::BinomialWindowParameters windowParameters;
	windowParameters.currentProbability     = loProb;
	windowParameters.alternativeProbability = hiProb;
	windowParameters.windowSize             = vecLength;
	windowParameters.bicDifferenceThreshold = bicDiffCutOff;

	constexpr float correctBIChi{118.758};
	constexpr float correctBIClo{-112.767};
	std::vector< std::pair<float, hts_pos_t> > window(vecLength, {0.0F, 0});
	std::for_each(
		window.begin(),
		window.begin() + subWindow,
		[](std::pair<float, hts_pos_t> &eachPair) {
			eachPair.first = 1.0F;
		}
	);

	isaSpace::ReadMatchWindowBIC hiProbSwitch(window.cbegin(), windowParameters);
	REQUIRE( hiProbSwitch.getBICdifference() == Catch::Approx(correctBIChi) );

	windowParameters.currentProbability     = hiProb;
	windowParameters.alternativeProbability = loProb;
	isaSpace::ReadMatchWindowBIC loProbSwitch(window.cbegin(), windowParameters);
	REQUIRE( loProbSwitch.getBICdifference() == Catch::Approx(correctBIClo) );
}

TEST_CASE("Reading individual BAM records works") {
	constexpr char openMode{'r'};
	isaSpace::BinomialWindowParameters binomialParams;
	binomialParams.windowSize             = 50;     // NOLINT
	binomialParams.currentProbability     = 0.25F;  // NOLINT
	binomialParams.alternativeProbability = 0.99F;  // NOLINT
	binomialParams.bicDifferenceThreshold = 200.0F; // NOLINT

	SECTION("Reading a single straight record") {
		const std::string oneRecordBAMname("../tests/oneRecord.bam");
		const std::string correctReadName("m54312U_201215_225530/657093/ccs");
		const std::string correctReferenceName("NC_052530.2");
		const std::string correctCIGAR("22M1D667M1552N264M485N193M361N75M81N196M53N1706M62N126M236N170M");
		constexpr std::array<uint32_t, 17> correctCIGV{
			352,  18,   10672, 24835, 4224,
			7763, 3088, 5779,  1200,  1299,
			3136, 851,  27296, 995,   2016,
			3779, 2720,
		};
		constexpr hts_pos_t correctMapPosition{2468434};
		constexpr hts_pos_t correctMapEndPosition{2474684};
		constexpr hts_pos_t correctReadLength{3419};
		constexpr size_t    correctRefMatchLength{6250};
		constexpr std::vector< std::pair<float, hts_pos_t> >::difference_type correctNjumps{8};

		// read one record from the BAM file
		isaSpace::BAMsafeReader orBAMfile(oneRecordBAMname);
		const auto orBAMheader{orBAMfile.getHeaderCopy()};
		const auto bamRecordPtr{orBAMfile.getNextRecord()};
		isaSpace::BAMrecord bamRecord( bamRecordPtr.first.get(), orBAMheader.get() );
		REQUIRE( !bamRecord.isRevComp() );
		REQUIRE(bamRecord.getReadName()    == correctReadName);
		REQUIRE(bamRecord.getmRNAstart()   == correctMapPosition);
		REQUIRE(bamRecord.getMapStart()    == correctMapPosition);
		REQUIRE(bamRecord.getMapEnd()      == correctMapEndPosition);
		REQUIRE(bamRecord.getReadLength()  == correctReadLength);
		REQUIRE(bamRecord.getCIGARstring() == correctCIGAR);

		const auto bamRecordBadAln{bamRecord.getPoorlyMappedRegions(binomialParams)};
		REQUIRE( bamRecordBadAln.empty() );

		const std::vector<uint32_t> cigarVec{bamRecord.getCIGARvector()};
		REQUIRE(
			std::equal( cigarVec.cbegin(), cigarVec.cend(), correctCIGV.cbegin() )
		);
		REQUIRE(bamRecord.getReferenceName() == correctReferenceName);

		std::vector<float> referenceMatches{isaSpace::getReferenceMatchStatus( bamRecord.getCIGARvector() )};
		REQUIRE(referenceMatches.size() == correctRefMatchLength);
		float matchSum = std::accumulate(referenceMatches.cbegin(), referenceMatches.cend(), 0.0F);
		REQUIRE( matchSum == static_cast<float>(correctReadLength) );

		std::vector< std::pair<float, hts_pos_t> > readMatches{bamRecord.getReadCentricMatchStatus()};
		REQUIRE(readMatches.front().second == correctMapPosition);
		REQUIRE(
			std::all_of(
				readMatches.cbegin(),
				readMatches.cend(),
				[](const std::pair<float, hts_pos_t> &eachPair){return eachPair.first == 1.0;}
			)
		);
		std::vector< std::pair<float, hts_pos_t> > posDiffs;
		std::adjacent_difference(
			readMatches.cbegin(),
			readMatches.cend(),
			std::back_inserter(posDiffs),
			[](std::pair<float, hts_pos_t> prevVal, const std::pair<float, hts_pos_t> &eachPair){
				prevVal.second -= eachPair.second;
				return prevVal;
			}
		);
		REQUIRE(
			std::count_if(
				std::next( posDiffs.cbegin() ),
				posDiffs.cend(),
				[](const std::pair<float, hts_pos_t> &eachPair){return eachPair.second > 1;}
			) == correctNjumps
		);

		constexpr auto startTooLate{correctReadLength + 2};
		constexpr auto endTooLate{correctReadLength + 10};
		isaSpace::MappedReadInterval chunkInterval;
		chunkInterval.readStart = startTooLate;
		chunkInterval.readEnd   = endTooLate;
		REQUIRE(bamRecord.getSequenceAndQuality(chunkInterval).size() == 4);
		constexpr hts_pos_t goodStart{2};
		constexpr hts_pos_t goodEnd{10};
		constexpr hts_pos_t goodLength{goodEnd - goodStart};
		chunkInterval.readStart = goodStart;
		chunkInterval.readEnd   = goodEnd;
		const std::string goodSAQ{bamRecord.getSequenceAndQuality(chunkInterval)};
		REQUIRE(goodSAQ.size() == (2 * goodLength) + 4);
		REQUIRE(
			std::count_if(
				goodSAQ.cbegin(),
				goodSAQ.cend(),
				[](char eachChar) {
					return eachChar == '\n';
				}
			) == 3
		);
		REQUIRE(
			std::all_of(
				goodSAQ.cbegin() + goodLength + 4,
				goodSAQ.cend() - 1,
				[](char eachChar) {
					return eachChar == '~';
				}
			) 
		);
		chunkInterval.readEnd = endTooLate;
		const std::string tooLateSAQ{bamRecord.getSequenceAndQuality(chunkInterval)};
		REQUIRE(tooLateSAQ.size() == ( 2 * (correctReadLength - goodStart) ) + 4);
		// negative or inverted intervals, including the default-constructed one, give an empty segment
		const std::vector<isaSpace::MappedReadInterval> emptyIntervals{
			isaSpace::MappedReadInterval{},
			isaSpace::MappedReadInterval{-5, -1, -1, -1},
			isaSpace::MappedReadInterval{goodEnd, goodStart, -1, -1},
			isaSpace::MappedReadInterval{goodStart, goodStart, -1, -1},
			isaSpace::MappedReadInterval{correctReadLength + 10, goodStart, -1, -1},
		};
		for (const auto &eachInterval : emptyIntervals) {
			INFO("start: " << eachInterval.readStart << "; end: " << eachInterval.readEnd);
			REQUIRE(bamRecord.getSequenceAndQuality(eachInterval) == "\n+\n\n");
		}
		// a negative start is moved to the read start
		chunkInterval.readStart = -5;
		chunkInterval.readEnd   = goodEnd;
		REQUIRE(bamRecord.getSequenceAndQuality(chunkInterval).size() == (2 * goodEnd) + 4);
		chunkInterval.readStart = 0;
		REQUIRE(bamRecord.getSequenceAndQuality(chunkInterval) == bamRecord.getSequenceAndQuality(isaSpace::MappedReadInterval{-5, goodEnd, -1, -1}));
		// read too short for the window
		const std::string shortBAMname("../tests/shortRead.bam");
		isaSpace::BAMsafeReader shortBAMfile(shortBAMname);
		const auto shortBAMheader{shortBAMfile.getHeaderCopy()};
		const auto shortBamRecordPtr{shortBAMfile.getNextRecord()};
		isaSpace::BAMrecord shortBamRecord( shortBamRecordPtr.first.get(), shortBAMheader.get() );
		binomialParams.windowSize = 80;//NOLINT
		const auto regions{shortBamRecord.getPoorlyMappedRegions(binomialParams)};
		REQUIRE( regions.empty() );
	}

	SECTION("Reading a single reverse-complemented record") {
		const std::string oneRecordRevBAMname("../tests/oneRecordRev.bam");
		const std::string correctRevReadName("m54312U_201215_225530/38470652/ccs");
		const std::string correctRevReferenceName("NC_052528.2");
		const std::string correctCIGARrev("454M68N701M61N133M61N1652M78N106M56N280M");
		constexpr std::array<uint32_t, 11> correctCIGVrev{
			4480, 899,  1696, 1251,  26432,
			979,  2128, 979,  11216, 1091, 7264,
		};
		constexpr hts_pos_t correctRevMapPosition{22550967};
		constexpr hts_pos_t correctRevmRNAposition{22554617};
		constexpr hts_pos_t correctRevReadLength{3326};
		constexpr hts_pos_t correctRevMapEndPosition = correctRevmRNAposition;
		constexpr size_t    correctRevRefMatchLength{3650};
		constexpr std::vector< std::pair<float, hts_pos_t> >::difference_type correctNjumpsRev{5};

		isaSpace::BAMsafeReader orRevBAMfile(oneRecordRevBAMname);
		const auto orRevBAMheader{orRevBAMfile.getHeaderCopy()};
		const auto bamRevRecordPtr{orRevBAMfile.getNextRecord()};
		isaSpace::BAMrecord bamRecordRev( bamRevRecordPtr.first.get(), orRevBAMheader.get() );
		REQUIRE( bamRecordRev.isRevComp() );
		REQUIRE(bamRecordRev.getReadName()      == correctRevReadName);
		REQUIRE(bamRecordRev.getmRNAstart()     == correctRevmRNAposition);
		REQUIRE(bamRecordRev.getMapStart()      == correctRevMapPosition);
		REQUIRE(bamRecordRev.getMapEnd()        == correctRevMapEndPosition);
		REQUIRE(bamRecordRev.getReadLength()    == correctRevReadLength);
		REQUIRE(bamRecordRev.getCIGARstring()   == correctCIGARrev);
		REQUIRE(bamRecordRev.getReferenceName() == correctRevReferenceName);

		const auto bamRecordBadAlnRev{bamRecordRev.getPoorlyMappedRegions(binomialParams)};
		REQUIRE( bamRecordBadAlnRev.empty() );

		const std::vector<uint32_t> cigarVecRev{bamRecordRev.getCIGARvector()};
		REQUIRE(
			std::equal( cigarVecRev.cbegin(), cigarVecRev.cend(), correctCIGVrev.cbegin() )
		);

		std::vector<float> referenceMatches = isaSpace::getReferenceMatchStatus( bamRecordRev.getCIGARvector() );
		REQUIRE(referenceMatches.size() == correctRevRefMatchLength);
		float matchSum = std::accumulate(referenceMatches.cbegin(), referenceMatches.cend(), 0.0F);
		REQUIRE( matchSum == static_cast<float>(correctRevReadLength) );

		std::vector< std::pair<float, hts_pos_t> > readMatches = bamRecordRev.getReadCentricMatchStatus();
		REQUIRE(readMatches.front().second == correctRevMapPosition);
		REQUIRE(
			std::all_of(
				readMatches.cbegin(),
				readMatches.cend(),
				[](const std::pair<float, hts_pos_t> &eachPair){return eachPair.first == 1.0;}
			)
		);
		std::vector< std::pair<float, hts_pos_t> > posDiffs;
		std::adjacent_difference(
			readMatches.cbegin(),
			readMatches.cend(),
			std::back_inserter(posDiffs),
			[](std::pair<float, hts_pos_t> prevVal, const std::pair<float, hts_pos_t> &eachPair){
				prevVal.second -= eachPair.second;
				return prevVal;
			}
		);
		REQUIRE(
			std::count_if(
				std::next( posDiffs.cbegin() ),
				posDiffs.cend(),
				[](const std::pair<float, hts_pos_t> &eachPair){return eachPair.second > 1;}
			) == correctNjumpsRev
		);
		constexpr auto startTooLate{correctRevReadLength + 2};
		constexpr auto endTooLate{correctRevReadLength + 10};
		isaSpace::MappedReadInterval chunkInterval;
		chunkInterval.readStart = startTooLate;
		chunkInterval.readEnd   = endTooLate;
		REQUIRE(bamRecordRev.getSequenceAndQuality(chunkInterval).size() == 4);
		constexpr hts_pos_t goodStart{2};
		constexpr hts_pos_t goodEnd{10};
		constexpr hts_pos_t goodLength{goodEnd - goodStart};
		chunkInterval.readStart = goodStart;
		chunkInterval.readEnd   = goodEnd;
		const std::string goodSAQ{bamRecordRev.getSequenceAndQuality(chunkInterval)};
		REQUIRE(goodSAQ.size() == (2 * goodLength) + 4);
		REQUIRE(
			std::count_if(
				goodSAQ.cbegin(),
				goodSAQ.cend(),
				[](char eachChar) {
					return eachChar == '\n';
				}
			) == 3
		);
		REQUIRE(
			std::all_of(
				goodSAQ.cbegin() + goodLength + 4,
				goodSAQ.cend() - 1,
				[](char eachChar) {
					return eachChar == '~';
				}
			) 
		);
		chunkInterval.readEnd = endTooLate;
		const std::string tooLateSAQ{bamRecordRev.getSequenceAndQuality(chunkInterval)};
		REQUIRE(tooLateSAQ.size() == ( 2 * (correctRevReadLength - goodStart) ) + 4);
		// negative or inverted intervals, including the default-constructed one, give an empty segment
		const std::vector<isaSpace::MappedReadInterval> emptyIntervals{
			isaSpace::MappedReadInterval{},
			isaSpace::MappedReadInterval{-5, -1, -1, -1},
			isaSpace::MappedReadInterval{goodEnd, goodStart, -1, -1},
			isaSpace::MappedReadInterval{goodStart, goodStart, -1, -1},
			isaSpace::MappedReadInterval{correctRevReadLength + 10, goodStart, -1, -1},
		};
		for (const auto &eachInterval : emptyIntervals) {
			INFO("start: " << eachInterval.readStart << "; end: " << eachInterval.readEnd);
			REQUIRE(bamRecordRev.getSequenceAndQuality(eachInterval) == "\n+\n\n");
		}
		// a negative start is moved to the read start
		chunkInterval.readStart = -5;
		chunkInterval.readEnd   = goodEnd;
		REQUIRE(bamRecordRev.getSequenceAndQuality(chunkInterval).size() == (2 * goodEnd) + 4);
		chunkInterval.readStart = 0;
		REQUIRE(bamRecordRev.getSequenceAndQuality(chunkInterval) == bamRecordRev.getSequenceAndQuality(isaSpace::MappedReadInterval{-5, goodEnd, -1, -1}));
	}

	SECTION("Reading a single soft clipped record") {
		const std::string oneRecordSoftBAMname("../tests/oneRecordSC.bam");
		const std::string correctSoftReadName("m54312U_201215_225530/1115205/ccs");
		const std::string correctSoftReferenceName("NC_052528.2");
		const std::string correctCIGARsoft("13S119M2003N264M1538N210M221N887M168N79M765N1176M67N906M701N64M440N164M");
		constexpr std::array<uint32_t, 18> correctCIGVsoft{
			2624,  7043,  1024, 11219, 14496, 1075,
			18816, 12243, 1264, 2691,  14192, 3539,
			3360,  24611, 4224, 32051, 1904,  212,
		};
		constexpr hts_pos_t correctSoftMapPosition{6894852};
		constexpr hts_pos_t correctSoftmRNAposition{6904624};
		constexpr hts_pos_t correctSoftReadLength{3882};
		constexpr hts_pos_t correctSoftMapEndPosition{6904624};
		constexpr hts_pos_t correctSoftMisMatchCount{13};
		constexpr size_t    correctSoftRefMatchLength{9772};
		constexpr float     correctSoftMatchCount{3869};
		constexpr std::vector< std::pair<float, hts_pos_t> >::difference_type correctNjumpsSoft{8};

		isaSpace::BAMsafeReader orSoftBAMfile(oneRecordSoftBAMname);
		const auto orSoftBAMheader{orSoftBAMfile.getHeaderCopy()};
		const auto bamSoftRecordPtr{orSoftBAMfile.getNextRecord()};
		isaSpace::BAMrecord bamRecordSoft( bamSoftRecordPtr.first.get(), orSoftBAMheader.get() );
		REQUIRE( bamRecordSoft.isRevComp() );
		REQUIRE(bamRecordSoft.getReadName()      == correctSoftReadName);
		REQUIRE(bamRecordSoft.getMapStart()      == correctSoftMapPosition);
		REQUIRE(bamRecordSoft.getmRNAstart()     == correctSoftmRNAposition);
		REQUIRE(bamRecordSoft.getMapEnd()        == correctSoftMapEndPosition);
		REQUIRE(bamRecordSoft.getReadLength()    == correctSoftReadLength);
		REQUIRE(bamRecordSoft.getCIGARstring()   == correctCIGARsoft);
		REQUIRE(bamRecordSoft.getReferenceName() == correctSoftReferenceName);

		const auto bamRecordBadAlnSoft{bamRecordSoft.getPoorlyMappedRegions(binomialParams)};
		REQUIRE( bamRecordBadAlnSoft.empty() );

		const std::vector<uint32_t> cigarVecSoft{bamRecordSoft.getCIGARvector()};
		REQUIRE(
			std::equal( cigarVecSoft.cbegin(), cigarVecSoft.cend(), correctCIGVsoft.cbegin() )
		);

		std::vector<float> referenceMatches = isaSpace::getReferenceMatchStatus( bamRecordSoft.getCIGARvector() );
		REQUIRE(referenceMatches.size() == correctSoftRefMatchLength);
		float matchSum = std::accumulate(referenceMatches.cbegin(), referenceMatches.cend(), 0.0F);
		REQUIRE(matchSum == correctSoftMatchCount);

		std::vector< std::pair<float, hts_pos_t> > readMatches = bamRecordSoft.getReadCentricMatchStatus();
		REQUIRE(readMatches.front().second == correctSoftMapPosition);
		REQUIRE(
			std::count_if(
				readMatches.cbegin(),
				readMatches.cend(),
				[](const std::pair<float, hts_pos_t> &eachPair){return eachPair.first == 0.0;}
			) == correctSoftMisMatchCount
		);
		std::vector< std::pair<float, hts_pos_t> > posDiffs;
		std::adjacent_difference(
			readMatches.cbegin(),
			readMatches.cend(),
			std::back_inserter(posDiffs),
			[](std::pair<float, hts_pos_t> prevVal, const std::pair<float, hts_pos_t> &eachPair){
				prevVal.second -= eachPair.second;
				return prevVal;
			}
		);
		REQUIRE(
			std::count_if(
				std::next( posDiffs.cbegin() ),
				posDiffs.cend(),
				[](const std::pair<float, hts_pos_t> &eachPair){return eachPair.second > 1;}
			) == correctNjumpsSoft
		);
	}

	SECTION("Reading a single record with a poorly mapped region in front") {
		const std::string longSoftClipBAMname("../tests/longSC.bam");
		isaSpace::BAMsafeReader longSoftClipBAMfile(longSoftClipBAMname);
		const auto longSoftClipBAMheader{longSoftClipBAMfile.getHeaderCopy()};
		const auto longSoftClipRecordPtr{longSoftClipBAMfile.getNextRecord()};
		isaSpace::BAMrecord longSoftClipBAM( longSoftClipRecordPtr.first.get(), longSoftClipBAMheader.get() );

		constexpr hts_pos_t correctSoftClipSize{258};
		const auto poorlyMappedRegion{longSoftClipBAM.getPoorlyMappedRegions(binomialParams)};
		REQUIRE(poorlyMappedRegion.size() == 1);
		REQUIRE(poorlyMappedRegion.front().referenceStart == poorlyMappedRegion.front().referenceEnd);
		REQUIRE(poorlyMappedRegion.front().readStart == 0);
		REQUIRE(poorlyMappedRegion.front().readEnd == correctSoftClipSize);
	}

	SECTION("Reading a single record with a poorly mapped region at the end") {
		const std::string longSoftClipEndBAMname("../tests/longSCrc.bam");
		isaSpace::BAMsafeReader longSoftClipEndBAMfile(longSoftClipEndBAMname);
		const auto longSoftClipEndBAMheader{longSoftClipEndBAMfile.getHeaderCopy()};
		const auto longSoftClipEndRecordPtr{longSoftClipEndBAMfile.getNextRecord()};
		isaSpace::BAMrecord longSoftClipEndBAM( longSoftClipEndRecordPtr.first.get(), longSoftClipEndBAMheader.get() );

		constexpr hts_pos_t correctSoftClipEndSize{215};
		const auto poorlyMappedEndRegion{longSoftClipEndBAM.getPoorlyMappedRegions(binomialParams)};
		REQUIRE(poorlyMappedEndRegion.size() == 1);
		REQUIRE(poorlyMappedEndRegion.front().referenceStart == poorlyMappedEndRegion.front().referenceEnd);
		REQUIRE( (poorlyMappedEndRegion.front().readEnd - poorlyMappedEndRegion.front().readStart) == correctSoftClipEndSize );
		REQUIRE( poorlyMappedEndRegion.front().readEnd == longSoftClipEndBAM.getReadLength() );
	}

	SECTION("Reading a single record with a poorly mapped region in the middle") {
		const std::string longSoftClipMidBAMname("../tests/longSCmid.bam");
		isaSpace::BAMsafeReader longSoftClipMidBAMfile(longSoftClipMidBAMname);
		const auto longSoftClipMidBAMheader{longSoftClipMidBAMfile.getHeaderCopy()};
		const auto longSoftClipMidRecordPtr{longSoftClipMidBAMfile.getNextRecord()};
		isaSpace::BAMrecord longSoftClipMidBAM( longSoftClipMidRecordPtr.first.get(), longSoftClipMidBAMheader.get() );

		constexpr hts_pos_t correctSoftClipMidSize{258};
		constexpr hts_pos_t correctSoftClipMidStart{741};
		constexpr hts_pos_t correctSoftClipMidEnd{999};
		const auto poorlyMappedMidRegion{longSoftClipMidBAM.getPoorlyMappedRegions(binomialParams)};
		REQUIRE(poorlyMappedMidRegion.size() == 1);
		REQUIRE(poorlyMappedMidRegion.front().referenceStart == poorlyMappedMidRegion.front().referenceEnd);
		REQUIRE( (poorlyMappedMidRegion.front().readEnd - poorlyMappedMidRegion.front().readStart) == correctSoftClipMidSize );
		REQUIRE(poorlyMappedMidRegion.front().readStart == correctSoftClipMidStart);
		REQUIRE(poorlyMappedMidRegion.front().readEnd   == correctSoftClipMidEnd);
	}

	SECTION("Reading a record with secondary alignments") {
		constexpr uint16_t correctNsecondary{5};
		constexpr uint16_t correctNlocalSecondary{4};
		constexpr uint16_t correctNlocalSecondaryRev{1};
		const std::string secondaryBAMname("../tests/oneRecordWithSecondary.bam");
		isaSpace::BAMsafeReader secondaryBAMfile(secondaryBAMname);
		const auto secondaryBAMheader{secondaryBAMfile.getHeaderCopy()};
		const auto primaryRecordPtr{secondaryBAMfile.getNextRecord()};
		isaSpace::BAMrecord primaryWithSecondaryBAM( primaryRecordPtr.first.get(), secondaryBAMheader.get() );
		while (true) {
			const auto secondaryRecordPtr{secondaryBAMfile.getNextRecord()};
			if (secondaryRecordPtr.second < 0) {
				break;
			}
			primaryWithSecondaryBAM.addSecondaryAlignment( secondaryRecordPtr.first.get(), secondaryBAMheader.get() );
		}
		REQUIRE( primaryWithSecondaryBAM.hasSecondaryAlignments() );
		REQUIRE(primaryWithSecondaryBAM.secondaryAlignmentCount() == correctNsecondary);
		REQUIRE(primaryWithSecondaryBAM.localSecondaryAlignmentCount() == correctNlocalSecondary);
		REQUIRE(primaryWithSecondaryBAM.localReversedSecondaryAlignmentCount() == correctNlocalSecondaryRev);
		REQUIRE( primaryWithSecondaryBAM.hasLocalSecondaryAlignments() );
		// a record with no secondary alignments added returns false
		const std::string noLocalSecBAMname("../tests/oneRecord.bam");
		isaSpace::BAMsafeReader noLocalSecBAMfile(noLocalSecBAMname);
		const auto noLocalSecBAMheader{noLocalSecBAMfile.getHeaderCopy()};
		const auto noLocalSecRecordPtr{noLocalSecBAMfile.getNextRecord()};
		isaSpace::BAMrecord noLocalSecBAMrecord( noLocalSecRecordPtr.first.get(), noLocalSecBAMheader.get() );
		REQUIRE( !noLocalSecBAMrecord.hasLocalSecondaryAlignments() );
		const isaSpace::MappedReadMatchStatus primaryBAQ{primaryWithSecondaryBAM.getBestReferenceMatchStatus()};
		const std::vector<float> primaryAQ{isaSpace::getReferenceMatchStatus( primaryWithSecondaryBAM.getCIGARvector() )};
		REQUIRE(primaryWithSecondaryBAM.getMapStart() == primaryBAQ.mapStart);
		REQUIRE( primaryAQ.size() < primaryBAQ.matchStatus.size() );
		const auto aqMatchCount = std::count_if(
			primaryAQ.cbegin(),
			primaryAQ.cend(),
			[](float matchStatus) {
				return matchStatus == 1.0F;
			}
		);
		const auto baqMatchCount = std::count_if(
			primaryBAQ.matchStatus.cbegin(),
			primaryBAQ.matchStatus.cend(),
			[](float matchStatus) {
				return matchStatus == 1.0F;
			}
		);
		REQUIRE(aqMatchCount < baqMatchCount);

		// secondary that is completely in front of the primary
		const std::string noOverlapBAMname("../tests/noOverlapRealign.bam");
		isaSpace::BAMsafeReader noOverlapBAMfile(noOverlapBAMname);
		const auto noOverlapBAMheader{noOverlapBAMfile.getHeaderCopy()};
		const auto noOverlapPrimaryRecordPtr{noOverlapBAMfile.getNextRecord()};
		isaSpace::BAMrecord noOverlapBAM( noOverlapPrimaryRecordPtr.first.get(), noOverlapBAMheader.get() );
		const auto noOverlapSecondaryRecordPtr{noOverlapBAMfile.getNextRecord()};
		noOverlapBAM.addSecondaryAlignment( noOverlapSecondaryRecordPtr.first.get(), noOverlapBAMheader.get() );
		const std::vector<float> noOverlapPrimaryAQ{isaSpace::getReferenceMatchStatus( noOverlapBAM.getCIGARvector() )};
		REQUIRE( noOverlapBAM.hasSecondaryAlignments() );
		REQUIRE(noOverlapBAM.secondaryAlignmentCount() == 1);
		REQUIRE(noOverlapBAM.localSecondaryAlignmentCount() == 1);
		const isaSpace::MappedReadMatchStatus noOverlapBestAQ{noOverlapBAM.getBestReferenceMatchStatus()};
		REQUIRE( noOverlapBestAQ.mapStart < noOverlapBAM.getMapStart() );
		REQUIRE( noOverlapPrimaryAQ.size() < noOverlapBestAQ.matchStatus.size() );
	}

	SECTION("BAMrecord constructor and accessor edge cases") {
		// minimal two-reference header for synthetic records
		std::unique_ptr<sam_hdr_t, void(*)(sam_hdr_t *)> edgeHeader(
			sam_hdr_init(),
			[](sam_hdr_t *rawHeader) { sam_hdr_destroy(rawHeader); }
		);
		int32_t edgeHeadRes = sam_hdr_add_line(edgeHeader.get(), "HD", "VN", "1.6", "SO", "unknown", NULL);  // NOLINT
		edgeHeadRes         = sam_hdr_add_line(edgeHeader.get(), "SQ", "SN", "chr1", "LN", "1000000", NULL); // NOLINT
		edgeHeadRes         = sam_hdr_add_line(edgeHeader.get(), "SQ", "SN", "chr2", "LN", "1000000", NULL); // NOLINT

		const std::string edgePrimaryName("edgePrimaryRead");
		const std::string edgeAltName("otherRead");
		constexpr uint32_t edgeReadLen{100};
		const std::string edgeSeq(edgeReadLen, 'A');
		const std::string edgeQual(edgeReadLen, '~');
		constexpr std::array<uint32_t, 1> edgeMatchCIGAR{ bam_cigar_gen(edgeReadLen, BAM_CMATCH) };

		// getFirstCIGAR returns 0 for a default-constructed BAMrecord with no CIGAR
		const isaSpace::BAMrecord defaultRec;
		REQUIRE(defaultRec.getFirstCIGAR() == 0);

		// BAMrecord constructor throws when given a secondary-flagged record
		std::unique_ptr<bam1_t, void(*)(bam1_t *)> secFlagPtr(
			bam_init1(),
			[](bam1_t *rawBAM) { bam_destroy1(rawBAM); }
		);
		int32_t edgeBamSetRes = bam_set1( // NOLINT
			secFlagPtr.get(),
			edgePrimaryName.size(), edgePrimaryName.c_str(),
			BAM_FSECONDARY, 0, 1000, 60, // NOLINT
			edgeMatchCIGAR.size(), edgeMatchCIGAR.data(),
			0, 0, static_cast<hts_pos_t>(edgeReadLen),
			edgeReadLen, edgeSeq.c_str(), edgeQual.c_str(), 0
		);
		REQUIRE_THROWS_WITH(
			isaSpace::BAMrecord( secFlagPtr.get(), edgeHeader.get() ),
			Catch::Matchers::StartsWith("ERROR: source BAM alignment record is not primary")
		);

		// BAMrecord constructor stores "Unknown" when the record has no reference (tid == -1)
		std::unique_ptr<bam1_t, void(*)(bam1_t *)> noRefPtr(
			bam_init1(),
			[](bam1_t *rawBAM) { bam_destroy1(rawBAM); }
		);
		edgeBamSetRes = bam_set1(
			noRefPtr.get(),
			edgePrimaryName.size(), edgePrimaryName.c_str(),
			BAM_FUNMAP, -1, 0, 0,
			0, nullptr,
			0, 0, 0,
			0, nullptr, nullptr, 0
		);
		const isaSpace::BAMrecord unknownRefRec( noRefPtr.get(), edgeHeader.get() );
		REQUIRE(unknownRefRec.getReferenceName() == "Unknown");

		// build a primary BAMrecord on chr1 for the addSecondaryAlignment tests
		std::unique_ptr<bam1_t, void(*)(bam1_t *)> edgePrimaryPtr(
			bam_init1(),
			[](bam1_t *rawBAM) { bam_destroy1(rawBAM); }
		);
		edgeBamSetRes = bam_set1(
			edgePrimaryPtr.get(),
			edgePrimaryName.size(), edgePrimaryName.c_str(),
			0, 0, 1000, 60, // NOLINT
			edgeMatchCIGAR.size(), edgeMatchCIGAR.data(),
			0, 0, static_cast<hts_pos_t>(edgeReadLen),
			edgeReadLen, edgeSeq.c_str(), edgeQual.c_str(), 0
		);
		isaSpace::BAMrecord edgePrimaryRec( edgePrimaryPtr.get(), edgeHeader.get() );

		// wrong read name causes early return with no count increment
		std::unique_ptr<bam1_t, void(*)(bam1_t *)> wrongNameSecPtr(
			bam_init1(),
			[](bam1_t *rawBAM) { bam_destroy1(rawBAM); }
		);
		edgeBamSetRes = bam_set1(
			wrongNameSecPtr.get(),
			edgeAltName.size(), edgeAltName.c_str(),
			BAM_FSECONDARY, 0, 2000, 60, // NOLINT
			edgeMatchCIGAR.size(), edgeMatchCIGAR.data(),
			0, 0, static_cast<hts_pos_t>(edgeReadLen),
			edgeReadLen, edgeSeq.c_str(), edgeQual.c_str(), 0
		);
		edgePrimaryRec.addSecondaryAlignment( wrongNameSecPtr.get(), edgeHeader.get() );
		REQUIRE( !edgePrimaryRec.hasSecondaryAlignments() );

		// different reference increments total count but not local count
		std::unique_ptr<bam1_t, void(*)(bam1_t *)> diffRefSecPtr(
			bam_init1(),
			[](bam1_t *rawBAM) { bam_destroy1(rawBAM); }
		);
		edgeBamSetRes = bam_set1(
			diffRefSecPtr.get(),
			edgePrimaryName.size(), edgePrimaryName.c_str(),
			BAM_FSECONDARY, 1, 2000, 60, // NOLINT - tid=1 is chr2, different from primary (chr1)
			edgeMatchCIGAR.size(), edgeMatchCIGAR.data(),
			0, 0, static_cast<hts_pos_t>(edgeReadLen),
			edgeReadLen, edgeSeq.c_str(), edgeQual.c_str(), 0
		);
		edgePrimaryRec.addSecondaryAlignment( diffRefSecPtr.get(), edgeHeader.get() );
		REQUIRE(edgePrimaryRec.secondaryAlignmentCount() == 1);
		REQUIRE(edgePrimaryRec.localSecondaryAlignmentCount() == 0);
	}
}

/*
 Since HTSLIB is not in my control, I cannot test everything
 For example, testing the throw on wrong file name is iffy
 because sometimes HTSLIB seems to create the file if there is none, but not consistently
 There also are occasional unexplained crashes, perhaps HTSLIB is not thread safe?
 I have commented out the bad BAM tests for now
TEST_CASE("Catching bad GFF and BAM files works") {
	const std::string goodGFFname("../tests/goodGFF.gff");
	const std::string nomrnaGFFname("../tests/nomRNA.gff");
	const std::string goodBAMname("../tests/testAlgn.bam");
	const std::string randomNoiseBAMname("../tests/randomNoise.bam"); // completely random noise, no magic bytes, but valid EOF sequence
	const std::string headerlessBAMname("../tests/headerless.bam");   // random noise with magic bytes and EOF but no header
	isaSpace::BamAndGffFiles gffPair;
	gffPair.gffFileName = goodGFFname;
	gffPair.bamFileName = randomNoiseBAMname;
	REQUIRE_THROWS_WITH(
		isaSpace::BAMtoGenome(gffPair),
		Catch::Matchers::StartsWith("ERROR: failed to read the header from the BAM file")
	);
	gffPair.bamFileName = headerlessBAMname;
	REQUIRE_THROWS_WITH(
		isaSpace::BAMtoGenome(gffPair),
		Catch::Matchers::StartsWith("ERROR: failed to read the header from the BAM file")
	);
	gffPair.gffFileName = nomrnaGFFname;
	gffPair.bamFileName = goodBAMname;
	REQUIRE_THROWS_WITH(
		isaSpace::BAMtoGenome(gffPair),
		Catch::Matchers::StartsWith("ERROR: no mRNAs with exons found in the")
	);
}
*/

TEST_CASE("GFF and BAM parsing works") {
	isaSpace::BamAndGffFiles doNotExist;
	doNotExist.gffFileName = "doesNotExist.gff";
	doNotExist.bamFileName = "doesNotExist.bam";
	REQUIRE_THROWS_WITH(
		isaSpace::BAMtoGenome(doNotExist),
		Catch::Matchers::StartsWith("ERROR: GFF file doesNotExist.gff does not exist")
	);
	doNotExist.gffFileName = "../tests/posNegYak.gff";
	REQUIRE_THROWS_WITH(
		isaSpace::BAMtoGenome(doNotExist),
		Catch::Matchers::StartsWith("ERROR: BAM file doesNotExist.bam does not exist")
	);

	const std::string gffName("../tests/posNegYak.gff");
	const std::string emptyGFFname("../tests/empty.gff");
	const std::string testAlignmentBAMname("../tests/testAlignment.bam");
	const std::string outFileName("../tests/testResults.tsv");
	constexpr size_t nThreads{2};
	isaSpace::BamAndGffFiles gffPair;
	gffPair.gffFileName = emptyGFFname;
	gffPair.bamFileName = testAlignmentBAMname;
	REQUIRE_THROWS_WITH(
		isaSpace::BAMtoGenome(gffPair),
		Catch::Matchers::StartsWith("ERROR: no mRNAs with exons found in the")
	);


	gffPair.gffFileName = gffName;
	isaSpace::BAMtoGenome testBTG(gffPair);
	constexpr size_t correctNChroms{3};
	constexpr size_t correctNexonSets{8};
	REQUIRE(testBTG.nChromosomes() == correctNChroms);
	REQUIRE(testBTG.nExonSets()    == correctNexonSets);
	testBTG.saveReadCoverageStats(outFileName, nThreads);

	std::fstream saveResultFile(outFileName, std::ios::in);
	std::string line;
	std::vector<char> strands;
	std::vector<int32_t> fscLengths;                // first soft clip length
	std::vector<int32_t> nSecondary;
	std::vector<std::string> geneNames;
	std::vector<int32_t> nExons;
	std::vector<int32_t> firstEL;
	std::vector<int32_t> fesValues;                 // first exon starts
	std::vector<int32_t> felValues;                 // first exon lengths
	std::getline(saveResultFile, line);             // get rid of the header
	while ( std::getline(saveResultFile, line) ) {
		std::stringstream lineStream;
		lineStream.str(line);
		std::string field;
		lineStream >> field;
		lineStream >> field;
		lineStream >> field;
		strands.push_back( field.at(0) );
		lineStream >> field;
		lineStream >> field;
		lineStream >> field;
		lineStream >> field;
		lineStream >> field;
		fscLengths.push_back( stoi(field) );
		lineStream >> field;
		nSecondary.push_back( stoi(field) );
		lineStream >> field;
		lineStream >> field;
		lineStream >> field;
		geneNames.emplace_back(field);
		lineStream >> field;
		nExons.push_back( stoi(field) );
		lineStream >> field;
		felValues.push_back( stoi(field) );
		lineStream >> field;
		fesValues.push_back( stoi(field) );
	}
	saveResultFile.close();
	constexpr size_t correctResSize{12};
	constexpr int32_t correctNpos{6};
	constexpr int32_t correctNneg{6};
	constexpr int32_t correctNgenes{8};
	constexpr int32_t correctNfailed{4};
	constexpr int32_t correctNsoftClip{4};
	constexpr int32_t correctNsecondary{3};

	REQUIRE(strands.size() == correctResSize);
	REQUIRE(std::count(strands.cbegin(), strands.cend(), '+') == correctNpos);
	REQUIRE(std::count(strands.cbegin(), strands.cend(), '-') == correctNneg);

	REQUIRE(
		std::count_if(
			geneNames.cbegin(),
			geneNames.cend(),
			[](const std::string &name) {
				return name == "no_overlap";
			}
		) == correctNfailed
	);
	REQUIRE(
		std::count_if(
			geneNames.cbegin(),
			geneNames.cend(),
			[](const std::string &name) {
				return name.substr(0, 4) == "gene";
			}
		) == correctNgenes
	);

	REQUIRE(std::count(nExons.cbegin(), nExons.cend(), 0) == correctNfailed);
	REQUIRE(std::count(fesValues.cbegin(), fesValues.cend(), -1) == correctNfailed);

	REQUIRE(
		std::count_if(
			fscLengths.cbegin(),
			fscLengths.cend(),
			[](int32_t val){return val > 0;}
		) == correctNsoftClip
	);
	REQUIRE(
		std::count_if(
			felValues.cbegin(),
			felValues.cend(),
			[](int32_t val){return val > 0;}
		) == correctNgenes
	);
	REQUIRE(
		std::count_if(
			nSecondary.cbegin(),
			nSecondary.cend(),
			[](int32_t val){return val > 0;}
		) == correctNsecondary
	);
	// poorly aligned portions test
	const std::string badRegionFileName("../tests/testBadRegions.tsv");
	constexpr float hiProb{0.99F};
	constexpr float loProb{0.25F};
	constexpr float bicDiffCutOff{100.0F};
	constexpr hts_pos_t windowSize{80};
	isaSpace::BinomialWindowParameters bwParams;
	bwParams.currentProbability     = loProb;
	bwParams.alternativeProbability = hiProb;
	bwParams.windowSize             = windowSize;
	bwParams.bicDifferenceThreshold = bicDiffCutOff;
	testBTG.saveUnmappedRegions(badRegionFileName, bwParams, nThreads);

	std::fstream badRgionResultFile(badRegionFileName, std::ios::in);
	constexpr size_t nIntFields{4};
	std::unordered_set<std::string> uniqueReadNames;
	std::vector< std::array<int32_t, nIntFields> > intFields;
	std::getline(badRgionResultFile, line);             // get rid of the header
	while ( std::getline(badRgionResultFile, line) ) {
		std::stringstream lineStream;
		std::array<int32_t, nIntFields> currentIntFields{0, 0, 0};
		lineStream.str(line);
		std::string field;
		lineStream >> field;
		uniqueReadNames.insert(field);
		lineStream >> field;
		currentIntFields.at(0) = stoi(field);
		lineStream >> field;
		currentIntFields.at(1) = stoi(field);
		lineStream >> field;
		currentIntFields.at(2) = stoi(field);
		lineStream >> field;
		currentIntFields.at(3) = stoi(field);
		intFields.emplace_back(currentIntFields);
	}
	badRgionResultFile.close();

	constexpr size_t correctBadRegionResSize{3};
	constexpr size_t correctNuniqueReads{2};
	REQUIRE(uniqueReadNames.size() == correctNuniqueReads);
    REQUIRE(intFields.size() == correctBadRegionResSize);
	REQUIRE(
		std::all_of(
			intFields.cbegin(),
			intFields.cend(),
			[](const std::array<int, nIntFields> &eachLine) {
				return eachLine.at(0) >= eachLine.at(2);
			}
		)
	);
	REQUIRE(
		std::all_of(
			intFields.cbegin(),
			intFields.cend(),
			[&bwParams](const std::array<int, nIntFields> &eachLine) {
				return ( eachLine.at(2) - eachLine.at(1) ) >= bwParams.windowSize;
			}
		)
	);
	REQUIRE(
		std::all_of(
			intFields.cbegin(),
			intFields.cend(),
			[&bwParams](const std::array<int, nIntFields> &eachLine) {
				return eachLine.at(3)== bwParams.windowSize;
			}
		)
	);

	isaSpace::StatsAndFastqFiles badRegionFiles;
	badRegionFiles.statsFileName = "../tests/testBadRegionsWFQ.tsv";
	badRegionFiles.fastqFileName = "../tests/testBadRegionsWFQ.fq";
	testBTG.saveUnmappedRegions(badRegionFiles, bwParams, nThreads);
	std::fstream badRgionFASTQfile(badRegionFiles.fastqFileName, std::ios::in);
	uint16_t nPluses{0};
	uint16_t nHeaders{0};
	while ( std::getline(badRgionFASTQfile, line) ) {
		if (line == "+") {
			nPluses++;
		}
		if (line.front() == '@') {
			nHeaders++;
		}
	}
	badRgionResultFile.close();
	REQUIRE(nPluses  == correctBadRegionResSize);
    REQUIRE(nHeaders == correctBadRegionResSize);
}

TEST_CASE("Test adding and saving unmapped regions from a BAM file") {
	const std::string testInputAlgnBAMname("../tests/remappedOriginals.bam");
	constexpr size_t correctNprimary{6};
	isaSpace::BAMfile testInputAlgnBAM(testInputAlgnBAMname);
	REQUIRE(testInputAlgnBAM.getPrimaryAlignmentCount() == correctNprimary);

	const std::string testRemappedBAMname("../tests/remappedPortions.bam");
	constexpr float readMatchCutoff{0.99F};
	testInputAlgnBAM.addRemaps(testRemappedBAMname, readMatchCutoff);
	REQUIRE(testInputAlgnBAM.getPrimaryAlignmentCount() == correctNprimary);

	const std::string unsortedOutBAMname("../tests/remappedUnsortedOut.bam");
	const auto failedReadsUnsorted{testInputAlgnBAM.saveRemappedBAM(unsortedOutBAMname)};
	REQUIRE( failedReadsUnsorted.empty() );

	const std::string sortedOutBAMname("../tests/remappedSortedOut.bam");
	const auto failedReadsSorted{testInputAlgnBAM.saveSortedRemappedBAM(sortedOutBAMname)};
	REQUIRE( failedReadsSorted.empty() );

	// read the saved files back
	// the original file has 6 primary alignments (its 2 supplementary alignments are not loaded);
	//   of the 3 remapped portions, two pass the aligned fraction cutoff and the third is unmapped
	const auto unsortedSaved{readSavedBAM(unsortedOutBAMname)};
	const auto sortedSaved{readSavedBAM(sortedOutBAMname)};
	const std::string unsortedOriginalsName("../tests/remappedOriginals.bam");
	const auto originalReferenceCount{readSavedBAM(unsortedOriginalsName).second};
	constexpr size_t correctNsecondary{2};
	for (const auto &eachSaved : {unsortedSaved, sortedSaved}) {
		REQUIRE(eachSaved.second == originalReferenceCount);
		const auto &savedRecords{eachSaved.first};
		REQUIRE(savedRecords.size() == correctNprimary + correctNsecondary);
		REQUIRE(
			std::count_if(
				savedRecords.cbegin(),
				savedRecords.cend(),
				[](const SavedBAMrecord &eachRecord){ return (eachRecord.flag & BAM_FSECONDARY) != 0; }
			) == correctNsecondary
		);
		// every alignment of a read is written right after its primary, and a secondary covers the same read length as its primary
		std::string currentPrimaryName;
		hts_pos_t currentPrimaryQueryLength{0};
		std::unordered_set<std::string> primaryNames;
		for (const auto &eachRecord : savedRecords) {
			INFO(eachRecord.name + " " + eachRecord.cigar);
			if ( (eachRecord.flag & BAM_FSECONDARY) == 0 ) {
				REQUIRE( primaryNames.insert(eachRecord.name).second ); // each read has one primary
				currentPrimaryName        = eachRecord.name;
				currentPrimaryQueryLength = eachRecord.queryLength;
				continue;
			}
			REQUIRE(eachRecord.name        == currentPrimaryName);
			REQUIRE(eachRecord.queryLength == currentPrimaryQueryLength);
		}
		// the remapped portions; the first is reverse-strand like its primary, so the soft clips are not swapped
		const auto firstSecondaryIt = std::find_if(
			savedRecords.cbegin(),
			savedRecords.cend(),
			[](const SavedBAMrecord &eachRecord){ return eachRecord.name == "m54312U_201212_032953/4064952/ccs" && ( (eachRecord.flag & BAM_FSECONDARY) != 0 ); }
		);
		REQUIRE( firstSecondaryIt != savedRecords.cend() );
		REQUIRE(firstSecondaryIt->cigar    == "1576S72M1D250M4163N80M5613N428M1S");
		REQUIRE(firstSecondaryIt->flag     == (BAM_FREVERSE | BAM_FSECONDARY) );
		REQUIRE(firstSecondaryIt->position == 11985137);
		const auto secondSecondaryIt = std::find_if(
			savedRecords.cbegin(),
			savedRecords.cend(),
			[](const SavedBAMrecord &eachRecord){ return eachRecord.name == "m54312U_201212_032953/919963/ccs" && ( (eachRecord.flag & BAM_FSECONDARY) != 0 ); }
		);
		REQUIRE( secondSecondaryIt != savedRecords.cend() );
		REQUIRE(secondSecondaryIt->cigar    == "314M3843S");
		REQUIRE(secondSecondaryIt->flag     == BAM_FSECONDARY);
		REQUIRE(secondSecondaryIt->position == 7308460);
		// primaries of the remapped reads already soft clip the remapped portions, so they are unchanged
		const auto firstPrimaryIt = std::find_if(
			savedRecords.cbegin(),
			savedRecords.cend(),
			[](const SavedBAMrecord &eachRecord){ return eachRecord.name == "m54312U_201212_032953/4064952/ccs" && ( (eachRecord.flag & BAM_FSECONDARY) == 0 ); }
		);
		REQUIRE( firstPrimaryIt != savedRecords.cend() );
		REQUIRE(firstPrimaryIt->cigar == "116M3D314M7I503M2I472M222N162M831S");
	}
	// both files hold the same alignments; references are in header order in both,
	//   and the sorted file also has primary positions in order within each reference
	const auto recordKey = [](const SavedBAMrecord &eachRecord) {
		return eachRecord.name + "|" + std::to_string(eachRecord.flag) + "|" + std::to_string(eachRecord.tid) + "|" +
			std::to_string(eachRecord.position) + "|" + eachRecord.cigar;
	};
	std::vector<std::string> unsortedKeys;
	std::vector<std::string> sortedKeys;
	std::transform( unsortedSaved.first.cbegin(), unsortedSaved.first.cend(), std::back_inserter(unsortedKeys), recordKey );
	std::transform( sortedSaved.first.cbegin(), sortedSaved.first.cend(), std::back_inserter(sortedKeys), recordKey );
	std::sort( unsortedKeys.begin(), unsortedKeys.end() );
	std::sort( sortedKeys.begin(), sortedKeys.end() );
	REQUIRE(unsortedKeys == sortedKeys);
	for (const auto &eachSaved : {unsortedSaved, sortedSaved}) {
		std::vector< std::pair<int32_t, hts_pos_t> > primaryPositions;
		for (const auto &eachRecord : eachSaved.first) {
			if ( (eachRecord.flag & BAM_FSECONDARY) == 0 ) {
				primaryPositions.emplace_back(eachRecord.tid, eachRecord.position);
			}
		}
		REQUIRE(
			std::is_sorted(
				primaryPositions.cbegin(),
				primaryPositions.cend(),
				[](const std::pair<int32_t, hts_pos_t> &first, const std::pair<int32_t, hts_pos_t> &second){ return first.first < second.first; }
			)
		);
	}
	std::vector< std::pair<int32_t, hts_pos_t> > sortedPrimaryPositions;
	for (const auto &eachRecord : sortedSaved.first) {
		if ( (eachRecord.flag & BAM_FSECONDARY) == 0 ) {
			sortedPrimaryPositions.emplace_back(eachRecord.tid, eachRecord.position);
		}
	}
	REQUIRE( std::is_sorted( sortedPrimaryPositions.cbegin(), sortedPrimaryPositions.cend() ) );

	const auto rmvUSSuccess = std::filesystem::remove(unsortedOutBAMname);
	const auto rmvSSuccess = std::filesystem::remove(sortedOutBAMname);
}
