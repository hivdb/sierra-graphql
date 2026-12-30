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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import edu.stanford.hivdb.testutils.SampleSequence;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.utilities.Json;
import graphql.ExecutionInput;
import graphql.ExecutionResult;
import graphql.GraphQL;
import graphql.schema.GraphQLFieldDefinition;
import graphql.schema.GraphQLObjectType;
import graphql.schema.GraphQLSchema;
import graphql.schema.GraphQLTypeUtil;
import graphql.schema.GraphQLUnmodifiedType;

/** Helpers to send queries to the schema of a test virus and to check the answers */
class Queries {

	private static final TestVirus virus = TestVirus.getInstance();
	private static final GraphQL graphQL = SierraSchema.makeGraphQL(virus);

	private Queries() {}

	static ExecutionResult execute(String query, Map<String, Object> variables) {
		return graphQL.execute(
			ExecutionInput.newExecutionInput().query(query).variables(variables).build());
	}

	/** Returns the only field of the answer, which must not have errors */
	static Object get(String query, Map<String, Object> variables) {
		ExecutionResult result = execute(query, variables);
		assertEquals(Collections.emptyList(), result.getErrors());
		Map<String, Object> data = result.getData();
		assertEquals(1, data.size());
		return data.values().iterator().next();
	}

	static Object get(String query) {
		return get(query, Collections.emptyMap());
	}

	/** Returns the message of the only error */
	static String getError(String query, Map<String, Object> variables) {
		ExecutionResult result = execute(query, variables);
		assertEquals(result.getErrors().toString(), 1, result.getErrors().size());
		return result.getErrors().get(0).getMessage();
	}

	/** Follows field names and list indices, such as `at(result, "genes", 0, "name")` */
	static Object at(Object result, Object... path) {
		for (Object step : path) {
			result = step instanceof Integer ?
				((List<?>) result).get((Integer) step) :
				((Map<?, ?>) result).get(step);
		}
		return result;
	}

	/** Returns one field of all items of a list */
	static List<Object> all(Object list, String field) {
		return ((List<?>) list).stream()
			.map(item -> ((Map<?, ?>) item).get(field))
			.collect(Collectors.toCollection(ArrayList::new));
	}

	/** The sample sequence with codons replaced, as pairs of an RT position and a codon */
	static String sequenceWithRT(Object... positionsAndCodons) {
		SampleSequence sample = new SampleSequence();
		// changed from the end to the start, because the length can change
		for (int i = positionsAndCodons.length - 2; i >= 0; i -= 2) {
			int pos = (Integer) positionsAndCodons[i];
			sample.addSubstitutionRule(
				virus.getGene("HIV1RT"), pos * 3 - 3, pos * 3, (String) positionsAndCodons[i + 1]);
		}
		return sample.getSampleString();
	}

	/** Analyzes one sequence and returns the selected fields */
	static Object analyzeSequence(String sequence, String selection) {
		return at(get(
			"query ($sequences: [UnalignedSequenceInput]) { sequenceAnalysis(sequences: $sequences) { " + selection + " } }",
			Map.of("sequences", List.of(Map.of("header", "test", "sequence", sequence)))
		), 0);
	}

	/** Reads for one position, with pairs of a codon and its number */
	static Map<String, Object> reads(String gene, int position, Object... codonsAndNumbers) {
		List<Map<String, Object>> codons = new ArrayList<>();
		long total = 0;
		for (int i = 0; i < codonsAndNumbers.length; i += 2) {
			long number = ((Integer) codonsAndNumbers[i + 1]).longValue();
			codons.add(Map.of("codon", codonsAndNumbers[i], "reads", number));
			total += number;
		}
		return Map.of("gene", gene, "position", position, "totalReads", total, "allCodonReads", codons);
	}

	/** Analyzes reads and returns the selected fields */
	static Object analyzeReads(List<Map<String, Object>> reads, String selection) {
		return at(get(
			"query ($reads: [SequenceReadsInput]) { sequenceReadsAnalysis(sequenceReads: $reads) { " + selection + " } }",
			Map.of("reads", List.of(Map.of("name", "test", "strain", "HIV1", "allReads", reads)))
		), 0);
	}

	/** Analyzes a list of mutations and returns the selected fields */
	static Object analyzeMutations(List<String> mutations, String selection) {
		return get(
			"query ($mutations: [String]) { mutationsAnalysis(mutations: $mutations) { " + selection + " } }",
			Map.of("mutations", mutations));
	}

	/**
	 * Selects all fields of a type and of the types below it. Where a type
	 * appears again, only its name or text is selected, or else its plain
	 * fields. The same is done for the types in `shortTypes`.
	 */
	static String selectAll(GraphQLSchema schema, String typeName, String... shortTypes) {
		return selectAll(schema.getObjectType(typeName), new HashSet<>(List.of(shortTypes)));
	}

	private static String selectAll(GraphQLObjectType type, Set<String> seen) {
		boolean isFirst = seen.add(type.getName());
		if (!isFirst) {
			for (String name : List.of("name", "text")) {
				if (type.getFieldDefinition(name) != null) {
					return name;
				}
			}
		}
		List<String> fields = new ArrayList<>();
		for (GraphQLFieldDefinition field : type.getFieldDefinitions()) {
			GraphQLUnmodifiedType fieldType = GraphQLTypeUtil.unwrapAll(field.getType());
			if (!(fieldType instanceof GraphQLObjectType)) {
				fields.add(field.getName());
			}
			else if (isFirst) {
				fields.add(field.getName() + " { " + selectAll((GraphQLObjectType) fieldType, seen) + " }");
			}
		}
		return String.join(" ", fields);
	}

	/**
	 * Compares a text with a file in `src/test/resources/expected`. To accept
	 * an intended change, run the tests once with UPDATE_EXPECTED=1 and check
	 * the difference before the commit.
	 */
	static void assertExpected(String fileName, String actual) throws IOException {
		actual = actual.stripTrailing() + "\n";
		if (System.getenv("UPDATE_EXPECTED") != null) {
			Path path = Path.of("src/test/resources/expected", fileName);
			Files.createDirectories(path.getParent());
			Files.writeString(path, actual);
			return;
		}
		try (InputStream stream = Queries.class.getResourceAsStream("/expected/" + fileName)) {
			assertNotNull("No such file: " + fileName, stream);
			assertEquals(fileName, new String(stream.readAllBytes(), StandardCharsets.UTF_8), actual);
		}
	}

	static void assertExpectedJson(String fileName, Object actual) throws IOException {
		assertExpected(fileName, Json.dumps(actual));
	}

}
