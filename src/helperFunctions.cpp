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
 * Implementation of class-external functions needed by genomic analyses.
 *
 */

#include <cassert>
#include <cctype>
#include <algorithm>
#include <array>
#include <functional>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sstream>
#include <fstream>
#include <utility>
#include <filesystem>

#include "sam.h"

#include "helperFunctions.hpp"
#include "isoseqAlgn.hpp"

using namespace isaSpace;

std::string isaSpace::extractAttributeName(const TokenAttibuteListPair &tokenAndAttrList) {
	constexpr char attrDelimEscape{'\\'};
	constexpr char attrDelimiter{';'};
	auto tokenIt = std::find_if(
		tokenAndAttrList.attributeList.cbegin(),
		tokenAndAttrList.attributeList.cend(),
		[&tokenAndAttrList](const std::string &eachAttr) {
			// compare() stops at the end of an attribute shorter than the token, unlike std::equal
			return eachAttr.compare(0, tokenAndAttrList.tokenName.size(), tokenAndAttrList.tokenName) == 0;
		}
	);
	if ( tokenIt == tokenAndAttrList.attributeList.cend() ) {
		return "";
	}
	std::string attributeField;
	const auto tokenNameDistance = static_cast<std::string::difference_type>( tokenAndAttrList.tokenName.size() );
	std::copy(
		tokenIt->cbegin() + tokenNameDistance,
		tokenIt->cend(),
		std::back_inserter(attributeField)
	);
	// deal with any escaped ';' delimiters
	std::advance(tokenIt, 1);
	// an empty value (e.g., "Parent=") has no last character to test
	while ( !attributeField.empty() && (attributeField.back() == attrDelimEscape) && ( tokenIt != tokenAndAttrList.attributeList.cend() ) ) {
		attributeField.push_back(attrDelimiter);
		std::copy(
			tokenIt->cbegin(),
			tokenIt->cend(),
			std::back_inserter(attributeField)
		);
		++tokenIt;
	}
	return attributeField;
}

std::string isaSpace::extractParentName(const std::string &attributeString) {
	const std::string parentToken{"Parent="};
	constexpr char attrDelimiter{';'};
	std::stringstream attributeStream(attributeString);
	std::string attrField;
	TokenAttibuteListPair tokenPair;
	while ( std::getline(attributeStream, attrField, attrDelimiter) ) {
		tokenPair.attributeList.emplace_back(attrField);
	}
	tokenPair.tokenName = parentToken;

	return extractAttributeName(tokenPair);
}

bool isaSpace::rangesOverlap(const std::pair<hts_pos_t, hts_pos_t> &range1, const std::pair<hts_pos_t, hts_pos_t> &range2) noexcept {
	const auto local1 = std::minmax(range1.first, range1.second);
	const auto local2 = std::minmax(range2.first, range2.second);
	return (local2.first <= local1.second) && (local2.second >= local1.first);
}

std::array<std::string, nGFFfields> isaSpace::parseGFFline(const std::string &gffLine) {
	constexpr char gffDelimiter{'\t'};
	std::array<std::string, nGFFfields> result;
	std::stringstream lineStream(gffLine);
	size_t iField{0};
	while ( (iField < nGFFfields) && std::getline(lineStream, result.at(iField), gffDelimiter) ) {
		++iField;
	}
	// skip incomplete lines
	if (iField < nGFFfields) {
		result.at(0) = "FAIL";
	}

	return result;
}

std::unordered_map< std::string, std::vector<ExonGroup> > isaSpace::parseGFF(const std::string &gffFileName) {
	constexpr size_t strandIDidx{6UL};
	constexpr size_t typeIDidx{2UL};

	std::unordered_map< std::string, std::vector<ExonGroup> > result;
	std::string gffLine;
	std::fstream gffStream(gffFileName, std::ios::in);
	std::string currentGeneName;
	std::string currentChromosome;
	std::string currentStrandedChromosome;
	char currentStrandID{'+'};
	std::vector<std::string> exonLines;
	while ( std::getline(gffStream, gffLine) ) {
		if ( gffLine.empty() || (gffLine.at(0) == '#') ) {
			continue;
		}
		std::array<std::string, nGFFfields> gffFields{parseGFFline(gffLine)};
		// skip incomplete lines
		if (gffFields.at(0) == "FAIL") {
			continue;
		}
		// exons on a chromosome other than that of the current mRNA are skipped
		if ( (gffFields.at(typeIDidx) == "exon") && (gffFields.front() == currentChromosome) ) {
			exonLines.emplace_back(gffLine);
			continue;
		}
		if (gffFields.at(typeIDidx) == "mRNA") {
			std::string thisGeneName{extractParentName( gffFields.back() )};
			// another transcript of the current gene
			if ( !thisGeneName.empty() && (thisGeneName == currentGeneName) ) {
				continue;
			}
			// a new gene starts; save the current one if it has a name and exons
			if ( !currentGeneName.empty() && !exonLines.empty() ) {
				result[currentStrandedChromosome].emplace_back(currentGeneName, currentStrandID, exonLines);
			}
			// exons collected without a named gene (before the first mRNA or after an mRNA without a Parent) are dropped here
			exonLines.clear();
			currentStrandID           = (gffFields.at(strandIDidx) == "-" ? '-' : '+');
			currentChromosome         = gffFields.front();
			currentStrandedChromosome = currentChromosome + currentStrandID;
			currentGeneName           = thisGeneName;
		}
	}
	if ( ( !exonLines.empty() ) && ( !currentGeneName.empty() ) ) {
		result[currentStrandedChromosome].emplace_back(currentGeneName, currentStrandID, exonLines);
	}
	return result;
}

std::vector<std::vector<float>::const_iterator> isaSpace::getPeaks(const std::vector<float> &values, const float &threshold) {
	std::vector<std::vector<float>::const_iterator> result;
	auto peakIt = values.cbegin();
	while ( peakIt != values.cend() ) {
		const auto peakBeginIt = std::find_if(peakIt,      values.cend(), [&threshold](float value){return value >= threshold;});
		const auto peakEndIt   = std::find_if(peakBeginIt, values.cend(), [&threshold](float value){return value < threshold;});
		auto localPeakIt       = std::max_element(peakBeginIt, peakEndIt);
		result.push_back(localPeakIt);
		peakIt = peakEndIt;
	}
	// a series that ends inside a peak never reaches the search that returns the end iterator,
	//   so add the end sentinel that callers rely on
	if ( !result.empty() && ( result.back() != values.cend() ) ) {
		result.push_back( values.cend() );
	}

	return result;
}

std::vector<std::vector<float>::const_iterator> isaSpace::getValleys(const std::vector<float> &values, const float &threshold) {
	std::vector<std::vector<float>::const_iterator> result;
	auto peakIt = values.cbegin();
	while ( peakIt != values.cend() ) {
		const auto peakBeginIt = std::find_if(peakIt,      values.cend(), [&threshold](float value){return value <= threshold;});
		const auto peakEndIt   = std::find_if(peakBeginIt, values.cend(), [&threshold](float value){return value > threshold;});
		auto localPeakIt       = std::min_element(peakBeginIt, peakEndIt);
		result.push_back(localPeakIt);
		peakIt = peakEndIt;
	}
	// a series that ends inside a valley never reaches the search that returns the end iterator,
	//   so add the end sentinel that callers rely on
	if ( !result.empty() && ( result.back() != values.cend() ) ) {
		result.push_back( values.cend() );
	}

	return result;
}

std::vector<float> isaSpace::getReferenceMatchStatus(const std::vector<uint32_t> &cigar) {
	// bam_cigar_op returns a 4-bit value, but only the first 10 are defined by the CIGAR spec
	// I pretend that the remaining values consume neither the reference nor the read
	constexpr std::array<hts_pos_t, 16> referenceConsumption{
		1, 0, 1, 1, 0,
		0, 0, 1, 1, 0,
		0, 0, 0, 0, 0, 0,
	};
	constexpr std::array<float, 16> sequenceMatch{
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0, 0.0,
		0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
	};
	std::vector<float> referenceMatchStatus;
	for (const auto &eachCIGAR : cigar) {
		const std::vector<float> currCIGARfield(
			bam_cigar_oplen(eachCIGAR) * referenceConsumption.at( bam_cigar_op(eachCIGAR) ),
			sequenceMatch.at( bam_cigar_op(eachCIGAR) )
		);
		std::copy( currCIGARfield.cbegin(), currCIGARfield.cend(), std::back_inserter(referenceMatchStatus) );
	}
	return referenceMatchStatus;
}

std::vector<uint32_t> isaSpace::getCIGARstateVector(const std::unique_ptr<bam1_t, BAMrecordDeleter> &bamRecord) {
	auto *cigarPtr = bam_get_cigar( bamRecord.get() );
	std::vector<uint32_t> readCIGARstates;

	for (uint32_t iCIGAR = 0; iCIGAR < bamRecord->core.n_cigar; ++iCIGAR) {
		const auto currSize = readCIGARstates.size();
		readCIGARstates.resize(
			currSize + bam_cigar_oplen(cigarPtr[iCIGAR]),
			bam_cigar_op(cigarPtr[iCIGAR])
		);
	}
	return readCIGARstates;
}

std::vector<uint32_t> isaSpace::getCIGARfromState(const std::vector<uint32_t>::const_iterator &begin, const std::vector<uint32_t>::const_iterator &end) {
	auto fieldStartIt = begin;
	std::vector<uint32_t> cigar;
	if (begin == end) {
		return cigar;
	}
	while (true) {
		// looking for an end of a run of equal values
		// the resulting iterator points to the last element of the run or end()
		const auto fieldEnd = std::adjacent_find( fieldStartIt, end, std::not_equal_to<>() );
		if (fieldEnd == end) {
			const uint32_t cigarFieldLength = std::distance(fieldStartIt, fieldEnd);
			cigar.push_back( bam_cigar_gen( cigarFieldLength, *std::prev(fieldEnd) ) );
			break;
		}
		const uint32_t cigarFieldLength = std::distance(fieldStartIt, fieldEnd) + 1;
		cigar.push_back( bam_cigar_gen(cigarFieldLength, *fieldEnd) );
		fieldStartIt = std::next(fieldEnd);
	}
	return cigar;
}

ReadExonCoverage isaSpace::getExonCoverageStats(const std::pair<BAMrecord, ExonGroup> &readAndExons) {
	const char strandID = (readAndExons.first.isRevComp() ? '-' : '+' );
	const auto firstCIGAR{readAndExons.first.getFirstCIGAR()};
	ReadExonCoverage currentAlignmentInfo;
	currentAlignmentInfo.readName       = readAndExons.first.getReadName();
	currentAlignmentInfo.strand         = strandID;
	currentAlignmentInfo.chromosomeName = "not_mapped";
	if ( readAndExons.first.isMapped() && (firstCIGAR > 0) ) {
		const MappedReadMatchStatus bestMatchStats{readAndExons.first.getBestReferenceMatchStatus()};
		const std::pair<hts_pos_t, hts_pos_t> geneSpan{readAndExons.second.geneSpan()};
		currentAlignmentInfo.chromosomeName           = readAndExons.first.getReferenceName();
		currentAlignmentInfo.alignmentStart           = readAndExons.first.getMapStart();
		currentAlignmentInfo.alignmentEnd             = readAndExons.first.getMapEnd();
		currentAlignmentInfo.bestAlignmentStart       = bestMatchStats.mapStart;
		currentAlignmentInfo.bestAlignmentEnd         = bestMatchStats.mapStart + static_cast<hts_pos_t>( bestMatchStats.matchStatus.size() );
		currentAlignmentInfo.firstSoftClipLength      = bam_cigar_oplen(firstCIGAR) * static_cast<uint32_t>(bam_cigar_opchr(firstCIGAR) == 'S');
		currentAlignmentInfo.nSecondaryAlignments     = readAndExons.first.secondaryAlignmentCount();
		currentAlignmentInfo.nLocalReversedAlignments = readAndExons.first.localReversedSecondaryAlignmentCount();
		currentAlignmentInfo.nGoodSecondaryAlignments = readAndExons.first.localSecondaryAlignmentCount() - currentAlignmentInfo.nLocalReversedAlignments;
		currentAlignmentInfo.geneName                 = readAndExons.second.geneName();
		currentAlignmentInfo.nExons                   = readAndExons.second.nExons();
		currentAlignmentInfo.firstExonStart           = geneSpan.first;
		currentAlignmentInfo.lastExonEnd              = geneSpan.second;
		currentAlignmentInfo.firstExonLength          = readAndExons.second.firstExonLength();
		currentAlignmentInfo.exonCoverageScores       = readAndExons.second.getExonCoverageQuality(readAndExons.first);
		currentAlignmentInfo.bestExonCoverageScores   = readAndExons.second.getBestExonCoverageQuality(readAndExons.first);
	}

	if ( currentAlignmentInfo.geneName.empty() ) {
		currentAlignmentInfo.geneName = "no_overlap";
	}
	return currentAlignmentInfo;
}

std::string isaSpace::stringifyExonCoverage(const ReadExonCoverage &readRecord, char separator) {
	std::string coverages = std::accumulate(
		readRecord.exonCoverageScores.cbegin(),
		readRecord.exonCoverageScores.cend(),
		std::string("{"),
		[](std::string strVal, float val) {
			return std::move(strVal) + std::to_string(val) + ',';
		}
	);
	coverages.resize(std::max( 2UL, coverages.size() ) - 1);
	coverages += '}';
	std::string bestCoverages = std::accumulate(
		readRecord.bestExonCoverageScores.cbegin(),
		readRecord.bestExonCoverageScores.cend(),
		std::string("{"),
		[](std::string strVal, float val) {
			return std::move(strVal) + std::to_string(val) + ',';
		}
	);
	bestCoverages.resize(std::max( 2UL, bestCoverages.size() ) - 1);
	bestCoverages += '}';
	std::string result =  readRecord.readName                                 + separator
						+ readRecord.chromosomeName                           + separator
						+ readRecord.strand                                   + separator
						+ std::to_string(readRecord.alignmentStart)           + separator
						+ std::to_string(readRecord.alignmentEnd)             + separator
						+ std::to_string(readRecord.bestAlignmentStart)       + separator
						+ std::to_string(readRecord.bestAlignmentEnd)         + separator
						+ std::to_string(readRecord.firstSoftClipLength)      + separator
						+ std::to_string(readRecord.nSecondaryAlignments)     + separator
						+ std::to_string(readRecord.nGoodSecondaryAlignments) + separator
						+ std::to_string(readRecord.nLocalReversedAlignments) + separator
						+ readRecord.geneName                                 + separator
						+ std::to_string(readRecord.nExons)                   + separator
						+ std::to_string(readRecord.firstExonLength)          + separator
						+ std::to_string(readRecord.firstExonStart)           + separator
						+ std::to_string(readRecord.lastExonEnd)              + separator
						+ coverages + separator + bestCoverages;

	return result;
}

std::string isaSpace::stringifyAlignmentRange(const bamGFFvector::const_iterator &begin, const bamGFFvector::const_iterator &end) {
	std::string outString;
	std::for_each(
		begin,
		end,
		[&outString](const  std::pair<BAMrecord, ExonGroup>  &currentAlignment) {
			const ReadExonCoverage exonCoverage = getExonCoverageStats(currentAlignment);
			outString += stringifyExonCoverage(exonCoverage) + "\n";
		}
	);
	return outString;
}

std::string isaSpace::stringifyUnmappedRegions(const bamGFFvector::const_iterator &begin, const bamGFFvector::const_iterator &end, const BinomialWindowParameters &windowParameters) {
	std::string badAlignmentString;
	std::for_each(
		begin,
		end,
		[&badAlignmentString, &windowParameters](const std::pair<BAMrecord, ExonGroup> &currentRAG) {
			const std::vector<MappedReadInterval> badRegions{currentRAG.first.getPoorlyMappedRegions(windowParameters)};
			std::for_each(
				badRegions.cbegin(),
				badRegions.cend(),
				[&badAlignmentString, &windowParameters, &currentRAG](const MappedReadInterval &eachInterval) {
					std::string regionStats =
						currentRAG.first.getReadName() + "\t" +
						std::to_string( currentRAG.first.getReadLength() ) + "\t" +
						std::to_string(eachInterval.readStart) + "\t" +
						std::to_string(eachInterval.readEnd) + "\t" +
						std::to_string(windowParameters.windowSize) + "\n";
					badAlignmentString += regionStats;
				}
			);
		}
	);
	return badAlignmentString;
}

std::pair<std::string, std::string> isaSpace::getUnmappedRegionsAndFASTQ(const bamGFFvector::const_iterator &begin, const bamGFFvector::const_iterator &end, const BinomialWindowParameters &windowParameters) {
	std::pair<std::string, std::string> badAlignmentInfoFQ;
	std::for_each(
		begin,
		end,
		[&badAlignmentInfoFQ, &windowParameters](const std::pair<BAMrecord, ExonGroup> &currentRAG) {
			const std::vector<MappedReadInterval> badRegions{currentRAG.first.getPoorlyMappedRegions(windowParameters)};
			std::for_each(
				badRegions.cbegin(),
				badRegions.cend(),
				[&badAlignmentInfoFQ, &windowParameters, &currentRAG](const MappedReadInterval &eachInterval) {
					std::string regionStats =
						currentRAG.first.getReadName() + "\t" +
						std::to_string( currentRAG.first.getReadLength() ) + "\t" +
						std::to_string(eachInterval.readStart) + "\t" +
						std::to_string(eachInterval.readEnd) + "\t" +
						std::to_string(windowParameters.windowSize) + "\n";
					badAlignmentInfoFQ.first += regionStats;
					std::string fastqString{currentRAG.first.getSequenceAndQuality(eachInterval)};
					fastqString =
						"@"  + currentRAG.first.getReadName() +
						"_"  + std::to_string(eachInterval.readStart) +
						"_"  + std::to_string(eachInterval.readEnd) +
						"\n" + fastqString;
					badAlignmentInfoFQ.second += fastqString;
				}
			);
		}
	);
	return badAlignmentInfoFQ;
}

ReadPortion isaSpace::parseRemappedReadName(const std::string &remappedReadName) {
	ReadPortion result;
	if ( remappedReadName.empty() ) {
		return result;
	}
	constexpr size_t nStartEnd{2};
	std::array<std::string, nStartEnd> startAndEndStrings;
	auto trailerBeginIt = std::prev( remappedReadName.end() );
	size_t iRange{0};
	while ( (iRange < nStartEnd) && ( trailerBeginIt != remappedReadName.begin() ) ) {
		if (*trailerBeginIt == '_') {
			++iRange;
			--trailerBeginIt;
			continue;
		}
		startAndEndStrings.at(iRange) = *trailerBeginIt + startAndEndStrings.at(iRange); // reversing the order since we are moving from the back
		--trailerBeginIt;
	}

	// both separators must be present and each coordinate must be a non-empty run of digits
	// std::stoul alone would accept a sign (wrapping negative numbers), leading white space, and trailing non-digits
	const auto isDigitString = [](const std::string &field) {
		return !field.empty() &&
			std::all_of( field.cbegin(), field.cend(), [](char eachChar){ return std::isdigit( static_cast<unsigned char>(eachChar) ) != 0; } );
	};
	if ( (iRange < nStartEnd) || !isDigitString( startAndEndStrings.at(0) ) || !isDigitString( startAndEndStrings.at(1) ) ) {
		return result;
	}
	try {
		// start is in the back of the array because we are reading back to front
		result.start = std::stoul( startAndEndStrings.at(1) );
		result.end   = std::stoul( startAndEndStrings.at(0) );
	} catch(const std::out_of_range &) { // the only possible failure for a digit string
		return ReadPortion{};
	}
	// the portion must be non-empty
	if (result.start >= result.end) {
		return ReadPortion{};
	}
	result.originalName = std::string( remappedReadName.begin(), std::next(trailerBeginIt) ); // next because we advance back on '_'
	return result;
}

std::unique_ptr<bam1_t, BAMrecordDeleter> isaSpace::exportModifiedBAMrecord(
		const std::unique_ptr<bam1_t, BAMrecordDeleter> &oldBAMrecord, const std::string &newName, const hts_pos_t &newReferenceStart, const std::vector<uint32_t> &newCIGAR) {

	constexpr std::array<char, 16> seqNT16str{'=', 'A', 'C', 'M', 'G', 'R', 'S', 'V', 'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'};
	BAMrecordDeleter localDeleter;
	std::unique_ptr<bam1_t, BAMrecordDeleter> modifiedBAM(bam_init1(), localDeleter);

	// Casting from uint8_t*, should be safe
	// Necessary to match the function signature
	auto *const seqPtr  = bam_get_seq( oldBAMrecord.get() );
	auto *const qualPtr = reinterpret_cast<char*>( bam_get_qual( oldBAMrecord.get() ) );

	// Must unpack the sequence before presenting it to bam_set1
	std::string unpackedSequence;
	for (size_t iSeq = 0; iSeq < oldBAMrecord->core.l_qseq; ++iSeq) {
		unpackedSequence += seqNT16str.at( static_cast<char>( bam_seqi(seqPtr, iSeq) ) );
	}
	const int32_t success = bam_set1(
		modifiedBAM.get(),
		newName.size(),
		newName.c_str(),
		oldBAMrecord->core.flag,
		oldBAMrecord->core.tid,
		newReferenceStart,
		oldBAMrecord->core.qual,
		newCIGAR.size(),
		newCIGAR.data(),
		oldBAMrecord->core.mtid,
		oldBAMrecord->core.mpos,
		oldBAMrecord->core.isize,
		oldBAMrecord->core.l_qseq,
		//seqPtr,
		unpackedSequence.c_str(),
		qualPtr,
		0 // no need for the aux field
	);

	assert( (success >= 0) // NOLINT(misc-static-assert,cert-dcl03-c)
		&& "ERROR: failed to set new BAM record" );

	return modifiedBAM;
}

std::unique_ptr<bam1_t, BAMrecordDeleter> isaSpace::unmatchCIGARregion(const ReadPortion &modRange, const std::unique_ptr<bam1_t, BAMrecordDeleter> &bamRecord) {
	assert( (modRange.end >= modRange.start) // NOLINT(misc-static-assert,cert-dcl03-c)
		&& "ERROR: end of the range must be no smaller than the start" );
	assert( (bamRecord->core.n_cigar > 0) // NOLINT(misc-static-assert,cert-dcl03-c)
		&& "ERROR: CIGAR string is empty" );

	constexpr std::array<uint32_t, 10> readConsumption{1, 1, 0, 0, 1, 0, 0, 1, 1, 0};
	constexpr std::array<uint32_t, 10> referenceConsumption{1, 0, 1, 1, 0, 0, 0, 1, 1, 0};

	const auto fullInputCIGAR{getCIGARstateVector(bamRecord)};
	// hard clips (allowed only at the CIGAR ends) consume neither the read nor the reference,
	//   so they are set aside here and restored at the ends of the new CIGAR
	const auto notHardClip = [](uint32_t cigarState){ return cigarState != BAM_CHARD_CLIP; };
	const auto leadingHardClipEnd{std::find_if(fullInputCIGAR.cbegin(), fullInputCIGAR.cend(), notHardClip)};
	const auto trailingHardClipBegin{std::find_if( fullInputCIGAR.crbegin(), std::make_reverse_iterator(leadingHardClipEnd), notHardClip ).base()};
	const std::vector<uint32_t> leadingHardClip{getCIGARfromState(fullInputCIGAR.cbegin(), leadingHardClipEnd)};      // empty or one field
	const std::vector<uint32_t> trailingHardClip{getCIGARfromState( trailingHardClipBegin, fullInputCIGAR.cend() )}; // empty or one field
	const std::vector<uint32_t> unwrappedInputCIGAR(leadingHardClipEnd, trailingHardClipBegin);
	const auto exportWithHardClips = [&](std::vector<uint32_t> newCIGAR, const hts_pos_t &newReferenceStart) {
		newCIGAR.insert( newCIGAR.begin(), leadingHardClip.cbegin(), leadingHardClip.cend() );
		newCIGAR.insert( newCIGAR.end(), trailingHardClip.cbegin(), trailingHardClip.cend() );
		return exportModifiedBAMrecord(bamRecord, modRange.originalName, newReferenceStart, newCIGAR);
	};

	// nothing to unmatch in an empty range; the CIGAR is only re-built to remove any zero-length fields
	if (modRange.start == modRange.end) {
		return exportWithHardClips(getCIGARfromState( unwrappedInputCIGAR.cbegin(), unwrappedInputCIGAR.cend() ), bamRecord->core.pos);
	}

	if (modRange.start == 0) {
		hts_pos_t newReadLeftPos = bamRecord->core.pos;
		uint32_t readConsumptionCounter{0};
		auto inputIt = unwrappedInputCIGAR.cbegin();
		// deletions and reference skips immediately after the region are also consumed,
		// so that the soft clip is not followed by them; they still advance the alignment start
		while ( ( inputIt != unwrappedInputCIGAR.cend() )
				&& ( (readConsumptionCounter < modRange.end) || (*inputIt == BAM_CDEL) || (*inputIt == BAM_CREF_SKIP) ) ) {
			readConsumptionCounter += readConsumption.at( bam_cigar_op(*inputIt) );
			newReadLeftPos         += referenceConsumption.at( bam_cigar_op(*inputIt) );
			++inputIt;
		}
		std::vector<uint32_t> unwrappedOutputCIGAR(readConsumptionCounter, BAM_CSOFT_CLIP);
		std::copy( inputIt, unwrappedInputCIGAR.cend(), std::back_inserter(unwrappedOutputCIGAR) );
		return exportWithHardClips(getCIGARfromState( unwrappedOutputCIGAR.cbegin(), unwrappedOutputCIGAR.cend() ), newReadLeftPos);
	}

	uint32_t readConsumptionCount{0};
	auto inputIt = unwrappedInputCIGAR.cbegin();
	std::vector<uint32_t> unwrappedOutputCIGAR;
	while ( (readConsumptionCount < modRange.start) && ( inputIt != unwrappedInputCIGAR.cend() ) ) {
		readConsumptionCount += readConsumption.at( bam_cigar_op(*inputIt) );
		unwrappedOutputCIGAR.push_back(*inputIt);
		++inputIt;
	}

	uint32_t insToReadCount{0};
	uint32_t refSkipCount{0};
	const uint32_t initReadConsumptionCount = readConsumptionCount;
	// deletions and reference skips immediately after the region are also absorbed into it
	while ( ( inputIt != unwrappedInputCIGAR.cend() )
			&& ( (readConsumptionCount < modRange.end) || (*inputIt == BAM_CDEL) || (*inputIt == BAM_CREF_SKIP) ) ) {
		readConsumptionCount += readConsumption.at( bam_cigar_op(*inputIt) );
		insToReadCount       += static_cast<uint32_t>(bam_cigar_op(*inputIt) == BAM_CINS);
		// operations that consume the reference but not the read (D and N)
		refSkipCount         += referenceConsumption.at( bam_cigar_op(*inputIt) ) * ( 1 - readConsumption.at( bam_cigar_op(*inputIt) ) );
		++inputIt;
	}

	// this should imply modRange.end == readLength (strictly >=, but for real data modRange.end should never be more than one past the end of the read)
	// must deal with this separately because edge mismatches (and them only) are soft clips
	if ( inputIt == unwrappedInputCIGAR.cend() ) {
		const size_t currentOutLen = unwrappedOutputCIGAR.size();
		unwrappedOutputCIGAR.resize(currentOutLen + readConsumptionCount - initReadConsumptionCount, BAM_CSOFT_CLIP);
		return exportWithHardClips(getCIGARfromState( unwrappedOutputCIGAR.cbegin(), unwrappedOutputCIGAR.cend() ), bamRecord->core.pos);
	}

	const uint32_t mismatchCount = readConsumptionCount - (initReadConsumptionCount + insToReadCount);
	size_t currentOutLen = unwrappedOutputCIGAR.size();
	unwrappedOutputCIGAR.resize(currentOutLen + insToReadCount, BAM_CINS);
	currentOutLen = unwrappedOutputCIGAR.size();
	unwrappedOutputCIGAR.resize(currentOutLen + mismatchCount, BAM_CDIFF);
	// deletions and reference skips are kept as a single reference skip after the mismatches,
	// so that the alignment after the region stays at the same reference positions
	currentOutLen = unwrappedOutputCIGAR.size();
	unwrappedOutputCIGAR.resize(currentOutLen + refSkipCount, BAM_CREF_SKIP);
	std::copy( inputIt, unwrappedInputCIGAR.cend(), std::back_inserter(unwrappedOutputCIGAR) );
	return exportWithHardClips(getCIGARfromState( unwrappedOutputCIGAR.cbegin(), unwrappedOutputCIGAR.cend() ), bamRecord->core.pos);
}

void isaSpace::addRemappedSecondaryAlignment(
		const std::unique_ptr<sam_hdr_t, BAMheaderDeleter> &newRecordHeader, const std::unique_ptr<bam1_t, BAMrecordDeleter> &newRecord, const ReadPortion &remapInfo,
		const std::unique_ptr<sam_hdr_t, BAMheaderDeleter> &originalHeader, const float &remapAlignedFractionCutoff, std::vector< std::unique_ptr<bam1_t, BAMrecordDeleter> > &readMapVector) {
	BAMrecordDeleter newSecondaryDeleter;
	std::unique_ptr<bam1_t, BAMrecordDeleter> secondaryFromNew(bam_init1(), newSecondaryDeleter);

	// reference indexes may not be the same in the original and new headers
	// retrieve the original index from the reference name
	const auto *const newRefNamePtr = sam_hdr_tid2name(newRecordHeader.get(), newRecord->core.tid); 
	if ( (newRefNamePtr == nullptr) || (newRecord->core.n_cigar == 0) ) {
		return;
	}
	const int32_t originalTID = bam_name2id(originalHeader.get(), newRefNamePtr);
	if (originalTID < 0) {
		return;
	}
	// the read portion must be non-empty and start inside the original read; a portion that extends past the read end
	//   is truncated at the read end (the exported portion sequence is truncated the same way)
	// the remap must cover exactly the (truncated) portion, otherwise the secondary CIGAR would imply a different read length than the primary
	// this also rejects remaps that consume no read bases, which would make the aligned fraction below 0/0 (NaN passes the cutoff)
	const auto originalReadLength{static_cast<size_t>( std::max(readMapVector.front()->core.l_qseq, 0) )};
	if ( (remapInfo.start >= remapInfo.end) || (remapInfo.start >= originalReadLength) ) {
		return;
	}
	ReadPortion readRange{remapInfo};
	readRange.end = std::min(readRange.end, originalReadLength);
	const hts_pos_t remapQueryLength{bam_cigar2qlen( static_cast<int32_t>(newRecord->core.n_cigar), bam_get_cigar( newRecord.get() ) )};
	if ( remapQueryLength != static_cast<hts_pos_t>(readRange.end - readRange.start) ) {
		return;
	}

	constexpr std::array<float, 10> sequenceMatch{
		1.0, 0.0, 0.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0, 0.0,
	};
	constexpr std::array<float, 10> readConsumption{
		1.0, 1.0, 0.0, 0.0, 1.0,
		0.0, 0.0, 1.0, 1.0, 0.0,
	};
	// Add soft clips to the CIGAR string of the remapped portion if necessary
	// readRange start and end are positions along the primary alignment CIGAR, which runs along the reverse complement of the read
	//   if the primary is on the reverse strand; the remapped portion was saved in the original read orientation,
	//   so the remap CIGAR runs along the reverse complement only if the remap is on the reverse strand
	// the leading and trailing soft clips therefore swap places when the primary and the remap are on different strands
	const size_t clipAfterPortion{originalReadLength - readRange.end};
	const bool strandsDiffer{bam_is_rev( readMapVector.front().get() ) != bam_is_rev( newRecord.get() )};
	const auto leadingClip{static_cast<uint32_t>(strandsDiffer ? clipAfterPortion : readRange.start)};
	const auto trailingClip{static_cast<uint32_t>(strandsDiffer ? readRange.start : clipAfterPortion)};
	std::vector<uint32_t> remapCIGAR(
		static_cast<size_t>(leadingClip > 0),
		bam_cigar_gen(leadingClip, BAM_CSOFT_CLIP)
	);
	// only the remapped portion of the read counts towards the aligned fraction calculation
	float matchCount{0.0};
	float readLength{0.0};
	// we made sure there is at least one CIGAR field above
	// must test if the first CIGAR is a soft clip because we can only have one
	const uint32_t firstCIGAR{*bam_get_cigar( newRecord.get() )};
	if ( (bam_cigar_op(firstCIGAR) == BAM_CSOFT_CLIP) && !remapCIGAR.empty() ) {
		const uint32_t summedFirstSoftClips{bam_cigar_oplen( remapCIGAR.back() ) + bam_cigar_oplen(firstCIGAR)};
		remapCIGAR.back() = bam_cigar_gen(summedFirstSoftClips, BAM_CSOFT_CLIP);
		const auto cigarOpLength{static_cast<float>( bam_cigar_oplen(firstCIGAR) )};
		// match count is 0 for a soft clip
		readLength += cigarOpLength * readConsumption.at( bam_cigar_op( remapCIGAR.back() ) );
	} else {
		remapCIGAR.push_back( *( bam_get_cigar( newRecord.get() ) ) );
		const auto cigarOpLength{static_cast<float>( bam_cigar_oplen( remapCIGAR.back() ) )};
		matchCount += cigarOpLength * sequenceMatch.at( bam_cigar_op( remapCIGAR.back() ) );
		readLength += cigarOpLength * readConsumption.at( bam_cigar_op( remapCIGAR.back() ) );
	}
	for (uint32_t iCIGAR = 1; iCIGAR < newRecord->core.n_cigar; ++iCIGAR) {
		remapCIGAR.push_back( *(bam_get_cigar( newRecord.get() ) + iCIGAR) );
		const auto cigarOpLength{static_cast<float>( bam_cigar_oplen( remapCIGAR.back() ) )};
		matchCount += cigarOpLength * sequenceMatch.at( bam_cigar_op( remapCIGAR.back() ) );
		readLength += cigarOpLength * readConsumption.at( bam_cigar_op( remapCIGAR.back() ) );
	}
	if (matchCount/readLength < remapAlignedFractionCutoff) {
		return;
	}
	// a remapped portion that reaches the read end needs no trailing soft clip (it would be 0S)
	if (trailingClip > 0) {
		if (bam_cigar_op( remapCIGAR.back() ) == BAM_CSOFT_CLIP) {
			const uint32_t summedLastSoftClips{bam_cigar_oplen( remapCIGAR.back() ) + trailingClip};
			remapCIGAR.back() = bam_cigar_gen(summedLastSoftClips, BAM_CSOFT_CLIP);
		} else {
			remapCIGAR.push_back( bam_cigar_gen(trailingClip, BAM_CSOFT_CLIP) );
		}
	}
	assert( // NOLINT(misc-static-assert,cert-dcl03-c)
		bam_cigar2qlen( static_cast<int32_t>( remapCIGAR.size() ), remapCIGAR.data() ) == 
			bam_cigar2qlen(
				static_cast<int32_t>(readMapVector.front()->core.n_cigar), bam_get_cigar( readMapVector.front().get() )
			) &&
		"ERROR: original and new CIGAR strings imply different read lengths"
	);
	const int32_t success = bam_set1(
		secondaryFromNew.get(),
		remapInfo.originalName.size(),
		remapInfo.originalName.c_str(),
		newRecord->core.flag | BAM_FSECONDARY,
		originalTID,
		newRecord->core.pos,
		newRecord->core.qual,
		remapCIGAR.size(),
		remapCIGAR.data(),
		0, 0, newRecord->core.isize, 0, nullptr, nullptr, 0
	);

	if (success >= 0) {
		readMapVector.emplace_back( std::move(secondaryFromNew) );
		readMapVector.front() = unmatchCIGARregion( readRange, readMapVector.front() );
	}
}

std::unique_ptr<BGZF, BGZFhandleDeleter> isaSpace::openBGZFtoAppend(const std::string &bamFileName) {
	// we will be appending, so must delete this file if it exists
	const auto rmvSuccess = std::filesystem::remove(bamFileName);
	if ( std::filesystem::exists(bamFileName) ) {
		return nullptr;
	}

	// must be a NUL-terminated string: htslib scans the mode until the terminator
	constexpr const char *openMode{"a"};
	BGZFhandleDeleter handleDeleter;
	std::unique_ptr<BGZF, BGZFhandleDeleter> outputBAMfile(
		bgzf_open(bamFileName.c_str(), openMode),
		handleDeleter
	);
	if (outputBAMfile == nullptr) {
		throw std::runtime_error( std::string("ERROR: failed to open the BAM file ")
			+ bamFileName + " for writing in "
			+ std::string( static_cast<const char*>(__PRETTY_FUNCTION__) )
			+ std::string( strerror(errno) ) ); // NOLINT
	}

	return outputBAMfile;
}

std::vector<std::string> isaSpace::appendBAMrecords(
		const std::unique_ptr<BGZF, BGZFhandleDeleter> &outputBAMfile,
		const std::vector< std::pair<std::string, hts_pos_t> > &readNamesWithPositions,
		const std::unordered_map< std::string, std::vector< std::unique_ptr<bam1_t, BAMrecordDeleter> > > &bamRecords) {

	std::vector<std::string> failedReads;
	for (const auto &eachReadName : readNamesWithPositions) {
		std::for_each(
			bamRecords.at(eachReadName.first).cbegin(),
			bamRecords.at(eachReadName.first).cend(),
			[&failedReads, &outputBAMfile, &eachReadName](const auto &eachAlignment) {
				const int32_t writeSuccess{bam_write1( outputBAMfile.get(), eachAlignment.get() )};
				if (writeSuccess < 0) {
					failedReads.push_back(eachReadName.first);
				}
			}
		);
	}
	return failedReads;
}

std::vector< std::pair<bamGFFvector::const_iterator, bamGFFvector::const_iterator> > 
											isaSpace::makeThreadRanges(const bamGFFvector &targetVector, const size_t &threadCount) {
	// zero threads would divide by zero; process everything in one chunk instead
	const size_t actualThreadCount{std::max(threadCount, size_t{1})};
	std::vector<bamGFFvector::difference_type> chunkSizes(
		actualThreadCount,
		static_cast<bamGFFvector::difference_type>(targetVector.size() / actualThreadCount)
	);
	// spread the left over elements among chunks
	std::for_each(
		chunkSizes.begin(),
		chunkSizes.begin() +
			static_cast<bamGFFvector::difference_type >(targetVector.size() % actualThreadCount),
		[](bamGFFvector::difference_type &currSize) {return ++currSize;}
	);
	std::vector<
		std::pair<
			bamGFFvector::const_iterator,
			bamGFFvector::const_iterator
		>
	> threadRanges;
	auto chunkBeginIt = targetVector.cbegin();

	std::for_each(
		chunkSizes.cbegin(),
		chunkSizes.cend(),
		[&chunkBeginIt, &threadRanges](bamGFFvector::difference_type currDiff) {
			std::pair<
				bamGFFvector::const_iterator,
				bamGFFvector::const_iterator
			> currItPair{chunkBeginIt, chunkBeginIt + currDiff};
			chunkBeginIt = currItPair.second;
			threadRanges.emplace_back( std::move(currItPair) );
		}
	);
	return threadRanges;
}

std::unordered_map<std::string, std::string> isaSpace::parseCL(int &argc, char **argv) {
	std::unordered_map<std::string, std::string> cliResult;
	// set to true after encountering a flag token (the characters after the dash)
	bool val = false;
	// store the token value here
	std::string curFlag;

	for (int iArg = 1; iArg < argc; iArg++) {
		const char *pchar = argv[iArg];
		if ( (pchar[0] == '-') && (pchar[1] == '-') ) { // encountered the double dash, look for the token after it
			if (val) { // A previous flag had no value
				cliResult[curFlag] = "set";
			}
			// what follows the dash?
			val     = true;
			curFlag = pchar + 2;
			continue;
		}
		if (val) {
			val                = false;
			cliResult[curFlag] = pchar;
		}
	}
	if (val) { // The last flag had no value
		cliResult[curFlag] = "set";
	}
	return cliResult;
}

void isaSpace::extractCLinfo(
		const std::unordered_map<std::string, std::string> &parsedCLI,
		std::unordered_map<std::string, int> &intVariables,
		std::unordered_map<std::string, float> &floatVariables,
		std::unordered_map<std::string, std::string> &stringVariables) {
	intVariables.clear();
	floatVariables.clear();
	stringVariables.clear();
	const std::array<std::string, 4> requiredStringVariables{"input-bam", "input-gff", "out", "remapped-bam"};
	const std::array<std::string, 2> optionalStringVariables{"out-fastq", "unsorted-output"};
	const std::array<std::string, 2> optionalIntVariables{"threads", "window-size"};
	const std::array<std::string, 1> optionalFloatVariables{"remap-cutoff"};

	const std::unordered_map<std::string, int> defaultIntValues{ {"threads", -1}, {"window-size", 75} };
	const std::unordered_map<std::string, float> defaultFloatValues{ {"remap-cutoff", 0.99F} };
	const std::unordered_map<std::string, std::string> defaultStringValues{ {"out-fastq", "NULL"}, {"unsorted-output", "unset"} };

	if ( parsedCLI.empty() ) {
		throw std::invalid_argument( std::string("No command line flags specified;") );
	}
	for (const auto &eachFlag : optionalIntVariables) {
		try {
			intVariables[eachFlag] = stoi( parsedCLI.at(eachFlag) );
		} catch(const std::exception &problem) {
			intVariables[eachFlag] = defaultIntValues.at(eachFlag);
		}
	}
	for (const auto &eachFlag : optionalFloatVariables) {
		try {
			floatVariables[eachFlag] = stof( parsedCLI.at(eachFlag) );
		} catch(const std::exception &problem) {
			floatVariables[eachFlag] = defaultFloatValues.at(eachFlag);
		}
	}
	for (const auto &eachFlag : requiredStringVariables) {
		try {
			stringVariables[eachFlag] = parsedCLI.at(eachFlag);
		} catch(const std::exception &problem) {
			throw std::invalid_argument( std::string("ERROR: ") + eachFlag + std::string(" specification is required") );
		}
	}
	for (const auto &eachFlag : optionalStringVariables) {
		try {
			stringVariables[eachFlag] = parsedCLI.at(eachFlag);
		} catch(const std::exception &problem) {
			stringVariables[eachFlag] = defaultStringValues.at(eachFlag);
		}
	}
}
