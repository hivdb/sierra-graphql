/*

	Copyright (C) 2026 Stanford HIVDB team

	Sierra is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	Sierra is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

package edu.stanford.hivdb.graphql;

import static edu.stanford.hivdb.graphql.Queries.*;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.List;
import java.util.Map;

import org.junit.Test;

public class SequenceReadsAnalysisTest {

	private static final String CODON_READS = "codonReads(maxProportion: 1, minProportion: 0) { codon reads }";

	@Test
	public void testCodonReads() {
		Object position = at(analyzeReads(
			// short codons are filled up with gaps
			List.of(reads("PR", 30, "A", 60, "gat", 30, "AAT", 10)),
			"allGeneSequenceReads { allPositionCodonReads { position totalReads " + CODON_READS +
			" mutations: codonReads(mutationOnly: true, maxProportion: 0.2, minProportion: 0.05) { codon aminoAcid proportion aaPercent } } }"
		), "allGeneSequenceReads", 0, "allPositionCodonReads", 0);
		assertEquals(30, at(position, "position"));
		assertEquals(100L, at(position, "totalReads"));
		assertEquals(List.of("A--", "GAT", "AAT"), all(at(position, "codonReads"), "codon"));
		assertEquals(List.of(60L, 30L, 10L), all(at(position, "codonReads"), "reads"));
		assertEquals(List.of("AAT"), all(at(position, "mutations"), "codon"));
		assertEquals("N", at(position, "mutations", 0, "aminoAcid"));
		assertEquals(0.1, (Double) at(position, "mutations", 0, "proportion"), 1e-9);
	}

	@Test
	public void testCodonReadsWithoutLimits() {
		Object gene = at(analyzeReads(
			List.of(reads("PR", 30, "GAT", 90, "AAT", 10)),
			"allGeneSequenceReads { allPositionCodonReads { codonReads { reads } nulls: codonReads(maxProportion: null, minProportion: null) { reads } } " +
			"internalJsonAllPositionCodonReads }"
		), "allGeneSequenceReads", 0);
		assertEquals(List.of(90L, 10L), all(at(gene, "allPositionCodonReads", 0, "codonReads"), "reads"));
		assertEquals(List.of(90L, 10L), all(at(gene, "allPositionCodonReads", 0, "nulls"), "reads"));
		assertTrue(((String) at(gene, "internalJsonAllPositionCodonReads")).contains("\"codon\":\"AAT\""));
	}

	@Test
	public void testCodonReadsAsJson() {
		String json = (String) at(analyzeReads(
			List.of(reads("PR", 30, "GAT", 90, "AAT", 10)),
			"allGeneSequenceReads { internalJsonAllPositionCodonReads(mutationOnly: true, maxProportion: 1, minProportion: 0) }"
		), "allGeneSequenceReads", 0, "internalJsonAllPositionCodonReads");
		assertTrue(json, json.startsWith("[{\"position\":30,\"totalReads\":100,\"codonReads\":[{\"codon\":\"AAT\",\"reads\":10,"));
	}

	/** The total is optional, and so is the number of reads of a codon */
	@Test
	public void testTotalReadsCalculated() {
		Object result = get(
			"{ sequenceReadsAnalysis(sequenceReads: [{name: \"test\", strain: HIV1, allReads: [{gene: PR, position: 3, " +
			"allCodonReads: [{codon: \"ATC\", reads: 7}, {codon: \"ATT\"}, {codon: \"atc\", reads: 2}]}]}]) { " +
			"allGeneSequenceReads { allPositionCodonReads { totalReads } } } }");
		assertEquals(9L, at(result, 0, "allGeneSequenceReads", 0, "allPositionCodonReads", 0, "totalReads"));
	}

	@Test
	public void testRequiredFields() {
		String error = getError("{ sequenceReadsAnalysis(sequenceReads: [{strain: HIV1, allReads: []}]) { name } }", Map.of());
		assertTrue(error, error.contains("`name` is a required field"));
		error = getError("{ sequenceReadsAnalysis(sequenceReads: [{name: \"test\", allReads: []}]) { name } }", Map.of());
		assertTrue(error, error.contains("`strain` is a required field"));
	}

	@Test
	public void testNoReads() {
		Object analysis = analyzeReads(List.of(),
			"name strain { name } subtypes { display } bestMatchingSubtype { display } mutations { text } validationResults { level }");
		assertEquals("test", at(analysis, "name"));
		assertEquals("HIV1", at(analysis, "strain", "name"));
		assertEquals(List.of(), at(analysis, "subtypes"));
		assertEquals(null, at(analysis, "bestMatchingSubtype"));
		assertEquals(List.of(), at(analysis, "mutations"));
		assertEquals(List.of("CRITICAL"), all(at(analysis, "validationResults"), "level"));
	}

	@Test
	public void testDrugResistance() {
		Object analysis = analyzeReads(
			List.of(reads("PR", 46, "ATA", 100), reads("RT", 41, "TTG", 100)),
			"drugResistance(algorithm: HIVDB_9_2, includeGenes: [RT]) { gene { name } algorithm { text } mutationsByTypes { mutations { text } } } " +
			"none: algorithmComparison { drugClass { name } } " +
			"one: algorithmComparison(algorithms: [ANRS_34]) { drugScores { algorithm } } subtypes(first: 1) { display }");
		assertEquals(1, ((List<?>) at(analysis, "drugResistance")).size());
		assertEquals("RT", at(analysis, "drugResistance", 0, "gene", "name"));
		assertEquals("HIVDB_9.2", at(analysis, "drugResistance", 0, "algorithm", "text"));
		assertEquals(List.of(Map.of("text", "M41L")), at(analysis, "drugResistance", 0, "mutationsByTypes", 0, "mutations"));
		assertEquals(List.of(), at(analysis, "none"));
		assertEquals("ANRS_34", at(analysis, "one", 0, "drugScores", 0, "algorithm"));
		assertEquals(1, ((List<?>) at(analysis, "subtypes")).size());
	}

	@Test
	public void testCoverage() {
		Object analysis = analyzeReads(
			List.of(reads("PR", 46, "ATA", 100), reads("RT", 41, "TTG", 50)),
			"codonReadsCoverage(includeGenes: [RT]) { gene { name } position totalReads isTrimmed } " +
			"internalJsonCodonReadsCoverage(includeGenes: [PR])");
		assertEquals(
			List.of(Map.of("gene", Map.of("name", "RT"), "position", 41L, "totalReads", 50L, "isTrimmed", false)),
			at(analysis, "codonReadsCoverage"));
		String json = (String) at(analysis, "internalJsonCodonReadsCoverage");
		assertTrue(json, json.contains("\"position\":46") && json.contains("\"totalReads\":100"));
		assertTrue(json, !json.contains("\"position\":41"));
	}

	@Test
	public void testHistogram() {
		List<Map<String, Object>> reads = List.of(reads("RT", 41, "ATG", 90, "TTG", 10), reads("RT", 42, "GAA", 100));
		Object histogram = at(analyzeReads(reads,
			"histogram(pcntLowerLimit: 0.01, pcntUpperLimit: 0.2, numBins: 2, cumulative: false) { numPositions " +
			"drmSites { percentStart percentStop count } usualSites { count } " +
			"naiveB: usualSitesBy(treatment: \"all\", subtype: \"all\") { count } }"), "histogram");
		assertEquals(2, at(histogram, "numPositions"));
		assertEquals(2, ((List<?>) at(histogram, "drmSites")).size());
		assertEquals(1, all(at(histogram, "drmSites"), "count").stream().mapToInt(n -> (Integer) n).sum());
		assertEquals(at(histogram, "usualSites"), at(histogram, "naiveB"));
	}

	@Test
	public void testUsualSitesByWithoutData() {
		List<Map<String, Object>> reads = List.of(reads("RT", 41, "ATG", 90, "TTG", 10));
		String error = getError(
			"query ($reads: [SequenceReadsInput]) { sequenceReadsAnalysis(sequenceReads: $reads) { " +
			"histogram(pcntLowerLimit: 0.01, pcntUpperLimit: 0.2, numBins: 2) { usualSitesBy(treatment: \"naive\", subtype: \"C\") { count } } } }",
			Map.of("reads", List.of(Map.of("name", "test", "strain", "HIV1", "allReads", reads))));
		assertTrue(error, error.endsWith("There is no prevalence data for treatment \"naive\" and subtype \"C\"."));
	}

	@Test
	public void testHistogramByCodonReads() {
		Object histogram = at(analyzeReads(
			List.of(reads("RT", 41, "ATG", 90, "TTG", 20)),
			"histogramByCodonReads(codonReadsCutoffs: [16, 32], aggregatesBy: AminoAcid) { drmSites { cutoff count } }"
		), "histogramByCodonReads");
		assertEquals(
			List.of(Map.of("cutoff", 16L, "count", 1), Map.of("cutoff", 32L, "count", 0)),
			at(histogram, "drmSites"));

		histogram = at(analyzeReads(
			List.of(reads("RT", 41, "ATG", 90, "TTG", 20)), "histogramByCodonReads { drmSites { cutoff } }"
		), "histogramByCodonReads");
		assertEquals(
			List.of(16L, 32L, 64L, 128L, 256L, 512L, 1024L, 2048L),
			all(at(histogram, "drmSites"), "cutoff"));
	}

	@Test
	public void testPercentile() {
		Object stats = at(analyzeReads(
			List.of(reads("RT", 41, "ATG", 90), reads("RT", 42, "GAA", 100), reads("RT", 43, "AAG", 110)),
			"allGeneSequenceReads(includeGenes: [RT]) { readDepthStats { n mean p50: percentile(p: 50) } }"
		), "allGeneSequenceReads", 0, "readDepthStats");
		assertEquals(Map.of("n", 3., "mean", 100., "p50", 100.), stats);
	}

}
