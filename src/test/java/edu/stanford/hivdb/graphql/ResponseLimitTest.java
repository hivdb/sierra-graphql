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

import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;
import graphql.ExecutionInput;
import graphql.ExecutionResult;
import graphql.GraphQL;

public class ResponseLimitTest {

	private static final TestVirus VIRUS = TestVirus.getInstance();
	private static final String GENES = "{ genes { name length } }";
	private static final String PATTERNS =
		"query ($patterns: [[String]]) { patternAnalysis(patterns: $patterns) { validationResults { message } } }";

	private static ExecutionResult execute(
		long baseSize, long sizePerAnalysis, long sizePerRequestCharacter, String query, Map<String, Object> variables
	) {
		return GraphQL.newGraphQL(SierraSchema.makeSchema(VIRUS))
			.instrumentation(new ResponseLimitInstrumentation(baseSize, sizePerAnalysis, 2, sizePerRequestCharacter))
			.build()
			.execute(ExecutionInput.newExecutionInput().query(query).variables(variables).build());
	}

	private static ExecutionResult execute(long baseSize, String query) {
		return execute(baseSize, 0, 0, query, Collections.emptyMap());
	}

	private static void assertAllowed(ExecutionResult result) {
		assertEquals(Collections.emptyList(), result.getErrors());
		assertNotNull(result.getData());
	}

	private static void assertRejected(ExecutionResult result) {
		// No partial data, and one error instead of one for each field
		assertFalse(result.isDataPresent());
		assertNull(result.getData());
		assertEquals(1, result.getErrors().size());
		String message = result.getErrors().get(0).getMessage();
		assertTrue(message, message.startsWith("The response is too large for this request"));
	}

	/** The estimated size is close to the size of the JSON text */
	private static void assertSize(String query) {
		ExecutionResult result = execute(Long.MAX_VALUE / 2, query);
		assertAllowed(result);
		int size = new com.google.gson.GsonBuilder().serializeNulls().create()
			.toJson((Object) result.getData()).length();
		assertAllowed(execute(size * 13 / 10 + 10, query));
		assertRejected(execute(size * 7 / 10, query));
	}

	@Test
	public void testEstimatedSize() {
		assertSize(GENES);
		assertSize("{ genes { refSequence } }");
		assertSize("{ genes { drugClasses { name mutationTypes drugs { name fullName } } } }");
		assertSize("{ __schema { types { name fields { name description } } } }");
	}

	@Test
	public void testLimitGrowsWithQuery() {
		assertRejected(execute(0, 0, 1, GENES, Collections.emptyMap()));
		assertAllowed(execute(0, 0, 100, GENES, Collections.emptyMap()));
	}

	@Test
	public void testLimitGrowsWithVariables() {
		Map<String, Object> variables = Map.of("unused", Map.of("list", List.of("A".repeat(1000), 1, true)));
		assertRejected(execute(0, 0, 1, GENES, Collections.emptyMap()));
		assertAllowed(execute(0, 0, 1, GENES, variables));
	}

	@Test
	public void testLimitGrowsWithAnalyses() {
		Map<String, Object> variables = Map.of("patterns", List.of(List.of("RT:184V"), List.of("RT:41L")));
		assertRejected(execute(20, 0, 0, PATTERNS, variables));
		assertAllowed(execute(20, 1000, 0, PATTERNS, variables));
		assertAllowed(execute(
			20, 1000, 0, "{ viewer { mutationsAnalysis(mutations: [\"RT:184V\"]) { validationResults { message } } } }",
			Collections.emptyMap()));
	}

	/** At most 2 analyses are counted, see `execute` */
	@Test
	public void testManyAnalysesCannotLiftLimit() {
		List<List<String>> patterns = Collections.nCopies(100, List.of("RT:184V"));
		assertRejected(execute(20, 500, 0, PATTERNS, Map.of("patterns", patterns)));
		assertAllowed(execute(20, 50000, 0, PATTERNS, Map.of("patterns", patterns)));
	}

	/** Clients send many samples in one request, and the response has all the reads again */
	@Test
	public void testManySamplesOfReadsAllowed() {
		List<Map<String, Object>> allReads = new ArrayList<>();
		for (int pos = 1; pos <= 99; pos ++) {
			allReads.add(Queries.reads("PR", pos, "AAA", 60, "GAT", 30, "AAT", 10));
		}
		String query =
			"query ($samples: [SequenceReadsInput]) { sequenceReadsAnalysis(sequenceReads: $samples) { name " +
			"codonReadsCoverage { gene { name } position totalReads isTrimmed } internalJsonCodonReadsCoverage " +
			"mutations { text totalReads allAAReads { aminoAcid numReads percent } } " +
			"allGeneSequenceReads { internalJsonAllPositionCodonReads allPositionCodonReads { position totalReads " +
			"codonReads { codon reads refAminoAcid aminoAcid proportion codonPercent aaPercent isReference isDRM } } } } }";
		for (int numSamples : new int[] {1, 20}) {
			List<Map<String, Object>> samples = Collections.nCopies(numSamples, Map.of("name", "sample", "strain", "HIV1", "allReads", allReads));
			ExecutionResult result = SierraSchema.makeGraphQL(VIRUS).execute(
				ExecutionInput.newExecutionInput().query(query).variables(Map.of("samples", samples)).build());
			assertAllowed(result);
			Map<String, List<?>> data = result.getData();
			assertEquals(numSamples, data.get("sequenceReadsAnalysis").size());
		}
	}

	/** Repeated long texts are within the limit of selected fields, but the response is too large */
	@Test
	public void testPublicServiceIsLimited() {
		StringBuilder query = new StringBuilder("{ genes {");
		for (int i = 0; i < 490; i ++) {
			query.append(" s").append(i).append(": refSequence");
		}
		query.append(" } }");
		assertRejected(SierraSchema.makeGraphQL(VIRUS).execute(query.toString()));
		assertAllowed(SierraSchema.makeGraphQL(VIRUS).execute("{ genes { refSequence } }"));
	}

}
