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

import java.util.Arrays;
import java.util.List;
import java.util.Map;

import org.junit.Test;

/** Tests the analysis of mutation lists, and the fields which describe the virus */
public class MutationsAnalysisTest {

	@Test
	public void testPatterns() {
		Object result = get(
			"{ patternAnalysis(patterns: [[\"RT:M41L\"], [\"PR:M46I\", \"RT:K103N\"], []], patternNames: [\"a\", \"b\"]) { " +
			"name allGeneMutations { gene { name } mutations { text } } } }");
		assertEquals(Arrays.asList("a", "b", null), all(result, "name"));
		assertEquals(
			List.of(Map.of("gene", Map.of("name", "RT"), "mutations", List.of(Map.of("text", "M41L")))),
			at(result, 0, "allGeneMutations"));
		assertEquals(
			List.of("PR", "RT"),
			all(at(result, 1, "allGeneMutations"), "gene").stream().map(gene -> at(gene, "name")).sorted().toList());
		assertEquals(List.of(), at(result, 2, "allGeneMutations"));

		result = get("{ patternAnalysis(patterns: [[\"RT:M41L\"]]) { name } }");
		assertEquals(Arrays.asList((Object) null), all(result, "name"));
	}

	@Test
	public void testIncludeGenes() {
		Object analysis = analyzeMutations(List.of("PR:M46I", "RT:K103N"),
			"allGeneMutations(includeGenes: [RT]) { gene { name } } drugResistance(includeGenes: [PR], algorithm: ANRS_34) { gene { name } algorithm { family } } " +
			"mutationPrevalences(includeGenes: [PR]) { boundMutation { text } matched { AA } }");
		assertEquals(List.of(Map.of("name", "RT")), all(at(analysis, "allGeneMutations"), "gene"));
		assertEquals(List.of(Map.of("name", "PR")), all(at(analysis, "drugResistance"), "gene"));
		assertEquals("ANRS", at(analysis, "drugResistance", 0, "algorithm", "family"));
		assertEquals(
			List.of(Map.of("boundMutation", Map.of("text", "M46I"), "matched", List.of(Map.of("AA", "I")))),
			at(analysis, "mutationPrevalences"));
	}

	@Test
	public void testGeneMutationsFilters() {
		Object analysis = analyzeMutations(List.of("RT:M41L", "RT:V179I", "RT:K103N"),
			"allGeneMutations { all: mutations { text } " +
			"drms: mutations(filterOptions: [DRM]) { text } " +
			"nnrti: mutations(drugClass: NNRTI) { text } } ");
		assertEquals(List.of("M41L", "K103N", "V179I"), all(at(analysis, "allGeneMutations", 0, "all"), "text"));
		assertEquals(List.of("M41L", "K103N"), all(at(analysis, "allGeneMutations", 0, "drms"), "text"));
		assertEquals(List.of("K103N"), all(at(analysis, "allGeneMutations", 0, "nnrti"), "text"));
	}

	@Test
	public void testDrugClassFields() {
		Object nnrti = at(get("{ genes(names: [RT]) { drugClasses { name gene { name nameWithStrain } " +
			"all: drugResistMutations { text } " +
			"unfiltered: drugResistMutations(customList: [\"RT:K103N\", \"RT:V179I\"]) { text } " +
			"custom: drugResistMutations(filterOptions: [CUSTOMLIST], customList: [\"RT:K103N\", \"RT:V179I\"]) { text } } } }"),
			0, "drugClasses", 1);
		assertEquals("NNRTI", at(nnrti, "name"));
		assertEquals(Map.of("name", "RT", "nameWithStrain", "HIV1RT"), at(nnrti, "gene"));
		assertTrue(all(at(nnrti, "all"), "text").contains("K103HNRST"));
		// customList is used only with the filter option CUSTOMLIST
		assertEquals(all(at(nnrti, "all"), "text"), all(at(nnrti, "unfiltered"), "text"));
		assertEquals(List.of("K103N"), all(at(nnrti, "custom"), "text"));
	}

	@Test
	public void testAlgorithmComparison() {
		Object analysis = analyzeMutations(List.of("RT:K103N"),
			"none: algorithmComparison { drugClass { name } } " +
			"one: algorithmComparison(algorithms: [Rega_10_0]) { drugScores { algorithm } }");
		assertEquals(List.of(), at(analysis, "none"));
		assertEquals("Rega_10.0", at(analysis, "one", 0, "drugScores", 0, "algorithm"));
	}

	@Test
	public void testInvalidMutation() {
		String error = getError("{ mutationsAnalysis(mutations: [\"RT:foo\"]) { name } }", Map.of());
		assertTrue(error, error.contains("invalid parameters: RT:foo"));
	}

	@Test
	public void testGenes() {
		assertEquals(
			List.of(Map.of("nameWithStrain", "HIV1PR", "AASize", 99, "NASize", 297, "strain", Map.of("display", "HIV-1"))),
			get("{ genes(names: [PR]) { nameWithStrain AASize NASize strain { display } } }"));
		assertEquals(13, ((List<?>) get("{ genes { name } }")).size());
		assertEquals(13, ((List<?>) get("{ genes(names: []) { name } }")).size());
	}

	@Test
	public void testViewer() {
		assertEquals(Map.of("genes", List.of(Map.of("name", "IN"))), get("{ viewer { genes(names: [IN]) { name } } }"));
	}

	@Test
	public void testMutationPrevalenceSubtypes() {
		Object result = get("{ mutationPrevalenceSubtypes { name stats(includeGenes: [IN]) { gene { name } totalNaive totalTreated } } }");
		assertEquals(List.of("A", "B"), all(result, "name").subList(0, 2));
		assertEquals(List.of(Map.of("name", "IN")), all(at(result, 0, "stats"), "gene"));
		assertTrue((Integer) at(result, 1, "stats", 0, "totalNaive") > 0);
	}

}
