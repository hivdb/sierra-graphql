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
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import org.junit.Test;

import edu.stanford.hivdb.testutils.SampleSequence;
import edu.stanford.hivdb.testutils.TestUtils;
import graphql.ExecutionResult;

public class SequenceAnalysisTest {

	private static final String SEQUENCE = sequenceWithRT(41, "TTG", 103, "AAC");

	private static Map<String, Object> sequences(Object... sequences) {
		return Map.of("sequences", Arrays.asList(sequences));
	}

	private static final String QUERY =
		"query ($sequences: [UnalignedSequenceInput]) { sequenceAnalysis(sequences: $sequences) { inputSequence { header } } }";

	@Test
	public void testIncompleteInputIgnored() {
		Object result = get(QUERY, sequences(
			Map.of("sequence", "ACGT"), Map.of("header", "a"), null,
			Map.of("header", "b", "sequence", "ACGT")));
		assertEquals(1, ((List<?>) result).size());
		assertEquals("b", at(result, 0, "inputSequence", "header"));
		assertEquals(List.of(), get(QUERY, sequences()));
	}

	@Test
	public void testInputLimits() {
		Map<String, String> sequence = Map.of("header", "test", "sequence", "ACGT");
		assertEquals(120, ((List<?>) get(QUERY, sequences(Collections.nCopies(120, sequence).toArray()))).size());
		String error = getError(QUERY, sequences(Collections.nCopies(121, sequence).toArray()));
		assertTrue(error, error.contains("Too many sequences submitted in one request. (121 > 120)"));

		error = getError(QUERY, sequences(Map.of("header", "test", "sequence", "A".repeat(100001))));
		assertTrue(error, error.contains("The length of sequence 'test' exceeded the maximum limitation. (100001 > 100000)"));
	}

	@Test
	public void testSequenceWithoutGenes() {
		Object analysis = analyzeSequence("ACGT",
			"subtypes { display } subtypesV2 { display } genotypes { display } bestMatchingSubtype { display } subtypeText " +
			"alignedGeneSequences { size } drugResistance { gene { name } } mutations { text } frameShifts { text } " +
			"validationResults { level message }");
		for (String field : List.of(
			"subtypes", "subtypesV2", "genotypes", "alignedGeneSequences", "drugResistance", "mutations", "frameShifts"
		)) {
			assertEquals(field, List.of(), at(analysis, field));
		}
		assertEquals(null, at(analysis, "bestMatchingSubtype"));
		assertEquals("NA", at(analysis, "subtypeText"));
		assertEquals("CRITICAL", at(analysis, "validationResults", 0, "level"));
	}

	@Test
	public void testSubtypes() {
		Object analysis = analyzeSequence(new SampleSequence().getSampleString(),
			"bestMatchingSubtype { display } two: subtypesV2 { display } " +
			"one: subtypesV2(first: 1) { display } all: subtypesV2(first: 100000) { distance } " +
			"subtypes(first: 1) { name distancePcnt display }");
		String best = (String) at(analysis, "bestMatchingSubtype", "display");
		assertTrue(best, best.startsWith("B ("));
		assertEquals(2, ((List<?>) at(analysis, "two")).size());
		assertEquals(List.of(best), all(at(analysis, "one"), "display"));
		assertTrue(((List<?>) at(analysis, "all")).size() > 100);
		assertEquals("B", at(analysis, "subtypes", 0, "name"));
		assertEquals(best, at(analysis, "subtypes", 0, "display"));
		assertEquals(best, String.format("B (%.2f%%)", at(analysis, "subtypes", 0, "distancePcnt")));
	}

	@Test
	public void testIncludeGenes() {
		Object analysis = analyzeSequence(sequenceWithRT(250, "GACA"),
			"alignedGeneSequences(includeGenes: [IN, PR]) { gene { name } } " +
			"drugResistance(includeGenes: [IN]) { gene { name } } " +
			"rt: frameShifts(includeGenes: [RT]) { gene { name } position isInsertion } " +
			"pr: frameShifts(includeGenes: [PR]) { text }");
		assertEquals(
			List.of(Map.of("name", "IN"), Map.of("name", "PR")),
			all(at(analysis, "alignedGeneSequences"), "gene"));
		assertEquals(List.of(Map.of("name", "IN")), all(at(analysis, "drugResistance"), "gene"));
		assertEquals(1, ((List<?>) at(analysis, "rt")).size());
		assertEquals(true, at(analysis, "rt", 0, "isInsertion"));
		assertEquals(List.of(), at(analysis, "pr"));
	}

	@Test
	public void testDrugResistance() {
		Object analysis = analyzeSequence(SEQUENCE,
			"drugResistance(includeGenes: [RT], algorithm: HIVDB_9_2) { " +
			"  algorithm { text } drugScores { drug { name } drugClass { name } SIR level text score partialScores { score mutations { text } } } " +
			"  mutationsByTypes { drugClass { name } mutationType mutations { text } } " +
			"  commentsByTypes { commentType comments { text } } }");
		assertEquals("HIVDB_9.2", at(analysis, "drugResistance", 0, "algorithm", "text"));
		Map<?, ?> efv = ((List<?>) at(analysis, "drugResistance", 0, "drugScores")).stream()
			.map(score -> (Map<?, ?>) score)
			.filter(score -> "EFV".equals(at(score, "drug", "name")))
			.findFirst().get();
		assertEquals("NNRTI", at(efv, "drugClass", "name"));
		assertEquals("R", at(efv, "SIR"));
		assertEquals(5, at(efv, "level"));
		assertEquals("High-Level Resistance", at(efv, "text"));
		assertEquals(60., at(efv, "score"));
		assertEquals(
			List.of(Map.of("score", 60., "mutations", List.of(Map.of("text", "K103N")))),
			at(efv, "partialScores"));

		List<?> byTypes = (List<?>) at(analysis, "drugResistance", 0, "mutationsByTypes");
		assertEquals(List.of("NRTI", "NNRTI", "Other"), all(byTypes, "mutationType"));
		assertEquals(
			Arrays.asList(List.of(Map.of("text", "M41L")), List.of(Map.of("text", "K103N")), List.of()),
			all(byTypes, "mutations"));
		assertEquals(null, at(byTypes, 2, "drugClass"));
		assertEquals(List.of("NRTI", "NNRTI"), all(at(analysis, "drugResistance", 0, "commentsByTypes"), "commentType"));
	}

	@Test
	public void testDrugScoresOfOneDrugClass() {
		Object analysis = analyzeSequence(SEQUENCE,
			"drugResistance(includeGenes: [RT]) { drugScores(drugClass: NNRTI) { drugClass { name } } all: drugScores(drugClass: null) { drugClass { name } } }");
		assertEquals(
			List.of(Map.of("name", "NNRTI")),
			all(at(analysis, "drugResistance", 0, "drugScores"), "drugClass").stream().distinct().toList());
		assertEquals(
			2, all(at(analysis, "drugResistance", 0, "all"), "drugClass").stream().distinct().count());
	}

	@Test
	public void testAlgorithmComparison() {
		Object analysis = analyzeSequence(SEQUENCE,
			"none: algorithmComparison { drugClass { name } } " +
			"two: algorithmComparison(algorithms: [HIVDB_9_2, null, ANRS_34]) { " +
			"  drugClass { name } drugScores { algorithm drug { name } SIR interpretation } }");
		assertEquals(List.of(), at(analysis, "none"));
		List<?> nnrti = ((List<?>) at(analysis, "two")).stream()
			.filter(item -> "NNRTI".equals(at(item, "drugClass", "name")))
			.flatMap(item -> ((List<?>) at(item, "drugScores")).stream())
			.filter(score -> "EFV".equals(at(score, "drug", "name")))
			.toList();
		assertEquals(List.of("ANRS_34", "HIVDB_9.2"), all(nnrti, "algorithm").stream().sorted().toList());
		assertEquals(List.of("R", "R"), all(nnrti, "SIR"));
	}

	@Test
	public void testCustomAlgorithm() throws Exception {
		String xml = TestUtils.readTestResourceToString("testvirus/hiv1/algorithms/HIVDB_9.8.xml");
		Object result = get(
			"query ($sequences: [UnalignedSequenceInput], $xml: String) { sequenceAnalysis(sequences: $sequences) { " +
			"algorithmComparison(customAlgorithms: [{name: \"mine\", xml: $xml}, null]) { drugScores { algorithm } } } }",
			Map.of("sequences", List.of(Map.of("header", "test", "sequence", SEQUENCE)), "xml", xml));
		List<Object> algorithms = all(at(result, 0, "algorithmComparison", 0, "drugScores"), "algorithm");
		assertEquals(List.of("mine"), algorithms.stream().distinct().toList());
	}

	@Test
	public void testInvalidCustomAlgorithm() throws Exception {
		String xml = TestUtils.readTestResourceToString("testvirus/hiv1/algorithms/HIVDB_9.8.xml")
			.replace("SCORE FROM (", "SCORE FORM (");
		ExecutionResult result = execute(
			"query ($sequences: [UnalignedSequenceInput], $xml: String) { sequenceAnalysis(sequences: $sequences) { " +
			"inputSequence { header } algorithmComparison(customAlgorithms: [{name: \"mine\", xml: $xml}]) { drugScores { algorithm } } } }",
			Map.of("sequences", List.of(Map.of("header", "test", "sequence", SEQUENCE)), "xml", xml));
		// the other fields still have their values
		Object sequence = at(result.getData(), "sequenceAnalysis", 0);
		assertEquals("test", at(sequence, "inputSequence", "header"));
		assertNull(at(sequence, "algorithmComparison"));
		List<Map<String, Object>> errors = GraphQLErrorFormatter.format(result.getErrors());
		assertEquals(1, errors.size());
		String message = (String) errors.get(0).get("message");
		assertTrue(message, message.startsWith(
			"Exception while fetching data (/sequenceAnalysis[0]/algorithmComparison) : " +
			"Invalid ASI XML of algorithm \"mine\": Invalid condition statement: "));
		assertTrue(message, message.endsWith("expecting: 'FROM'"));
	}

	@Test
	public void testAdjustedAlignment() {
		String query = "alignedGeneSequences(includeGenes: [PR]) { " +
			"adjustedAlignedAAs a: adjustedAlignedAAs(targetStrain: \"HIV1\") adjustedAlignedNAs n: adjustedAlignedNAs(targetStrain: \"HIV1\") }";
		Object pr = at(analyzeSequence(SEQUENCE, query), "alignedGeneSequences", 0);
		assertEquals(new SampleSequence().getPR(), at(pr, "adjustedAlignedNAs"));
		assertEquals(at(pr, "adjustedAlignedNAs"), at(pr, "n"));
		assertEquals(99, ((String) at(pr, "adjustedAlignedAAs")).length());
		assertEquals(at(pr, "adjustedAlignedAAs"), at(pr, "a"));
	}

	@Test
	public void testUnsequencedRegions() {
		// PR and the first 200 positions of RT
		Object rt = at(analyzeSequence(SEQUENCE.substring(0, 897),
			"alignedGeneSequences(includeGenes: [RT]) { firstAA lastAA unsequencedRegions { size regions { posStart posEnd size } } " +
			"mutations(filterOptions: [SEQUENCED_ONLY]) { text isUnsequenced } }"
		), "alignedGeneSequences", 0);
		assertEquals(1, at(rt, "firstAA"));
		assertEquals(200, at(rt, "lastAA"));
		assertEquals(
			Map.of("size", 360L, "regions", List.of(Map.of("posStart", 201L, "posEnd", 560L, "size", 360L))),
			at(rt, "unsequencedRegions"));
		assertEquals(List.of("M41L", "K103N"), all(at(rt, "mutations"), "text"));
		assertEquals(List.of(false, false), all(at(rt, "mutations"), "isUnsequenced"));
	}

}
