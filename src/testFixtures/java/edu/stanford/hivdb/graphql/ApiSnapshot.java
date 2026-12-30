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
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import edu.stanford.hivdb.utilities.Json;
import edu.stanford.hivdb.viruses.Virus;
import graphql.ExecutionInput;
import graphql.ExecutionResult;
import graphql.GraphQL;
import graphql.GraphQLError;
import graphql.schema.GraphQLFieldDefinition;
import graphql.schema.GraphQLObjectType;
import graphql.schema.GraphQLSchema;
import graphql.schema.GraphQLTypeUtil;
import graphql.schema.GraphQLUnmodifiedType;
import graphql.schema.idl.SchemaPrinter;

/**
 * Compares what API clients see with files in `src/test/resources/expected`:
 * the schema of a virus, and answers with every field.
 *
 * Every service can use this for its virus, to find the changes which an
 * upgrade of sierra-core, sierra-graphql or a library makes to the API.
 *
 * To accept an intended change, run the tests once with UPDATE_EXPECTED=1 and
 * check the difference before the commit.
 */
public class ApiSnapshot {

	private static final Pattern LONG_DECIMAL = Pattern.compile("-?\\d+\\.\\d{10,}(E-?\\d+)?");

	private final GraphQLSchema schema;
	private final GraphQL graphQL;
	private final String folder;
	private final String algorithms;

	/**
	 * @param folder in `src/test/resources/expected`; an empty string for none
	 * @param algorithms names of the algorithms to be compared, such as HIVDB_9_2
	 */
	public <T extends Virus<T>> ApiSnapshot(T virus, String folder, String... algorithms) {
		this.schema = SierraSchema.makeSchema(virus);
		// not SierraSchema.makeGraphQL, whose limit is lower than the number of all fields
		this.graphQL = GraphQL.newGraphQL(schema).build();
		this.folder = folder;
		this.algorithms = String.join(", ", algorithms);
	}

	public void assertSchema(String fileName) throws IOException {
		assertExpected(fileName, new SchemaPrinter(
			SchemaPrinter.Options.defaultOptions().includeDirectiveDefinitions(false)
		).print(schema));
	}

	/** Sequences are aligned, so the tests need postalign or its recorded output */
	public void assertSequence(String fileName, String sequence) throws IOException {
		assertAnswer(fileName, "SequenceAnalysis",
			"query ($sequences: [UnalignedSequenceInput]) { sequenceAnalysis(sequences: $sequences) { %s } }",
			Map.of("sequences", List.of(Map.of("header", "test", "sequence", sequence))));
	}

	public void assertReads(String fileName, String strain, List<Map<String, Object>> allReads) throws IOException {
		assertAnswer(fileName, "SequenceReadsAnalysis",
			"query ($reads: [SequenceReadsInput]) { sequenceReadsAnalysis(sequenceReads: $reads) { %s } }",
			Map.of("reads", List.of(Map.of("name", "test", "strain", strain, "allReads", allReads))));
	}

	public void assertMutations(String fileName, List<String> mutations) throws IOException {
		assertAnswer(fileName, "MutationsAnalysis",
			"query ($mutations: [String]) { mutationsAnalysis(mutations: $mutations) { %s } }",
			Map.of("mutations", mutations));
	}

	public void assertGene(String fileName, String gene) throws IOException {
		assertAnswer(fileName, "genes(names: [" + gene + "]) { " + selectAll("Gene") + " }");
	}

	/** The versions of the program and the algorithm, and the subtypes with prevalence data */
	public void assertVersions(String fileName) throws IOException {
		assertAnswer(fileName,
			"currentVersion { " + selectAll("DrugResistanceAlgorithm") + " } " +
			"currentProgramVersion { " + selectAll("SierraVersion") + " } " +
			"mutationPrevalenceSubtypes { " + selectAll("MutationPrevalenceSubtype", "Gene") + " }");
	}

	/** Compares the answer for any other fields of the root type */
	public void assertAnswer(String fileName, String selection) throws IOException {
		assertAnswer(fileName, graphQL.execute("{ " + selection + " }"));
	}

	private void assertAnswer(
		String fileName, String type, String query, Map<String, Object> variables
	) throws IOException {
		// these are the same for every request, see assertGene
		String selection = selectAll(type, "Gene", "DrugClass", "Drug")
			// fields which need arguments, or have too long answers without
			.replace("algorithmComparison ", "algorithmComparison(algorithms: [" + algorithms + "]) ")
			.replace("histogramByCodonReads ", "histogramByCodonReads(codonReadsCutoffs: [16, 32]) ")
			.replace("percentile ", "percentile(p: 50) ");
		ExecutionResult result = graphQL.execute(ExecutionInput.newExecutionInput()
			.query(String.format(query, selection)).variables(variables).build());
		// a rejected input, such as an invalid mutation, would leave all fields untested
		Map<String, Object> data = result.getData();
		if (data == null || data.values().contains(null)) {
			throw new AssertionError("No answer for " + fileName + ": " + result.getErrors());
		}
		assertAnswer(fileName, result);
	}

	private void assertAnswer(String fileName, ExecutionResult result) throws IOException {
		Map<String, Object> answer = new LinkedHashMap<>();
		// fields may fail because the virus doesn't have the data for them
		if (!result.getErrors().isEmpty()) {
			answer.put("errors", result.getErrors().stream().map(GraphQLError::getMessage).toList());
		}
		answer.put("data", result.getData());
		assertExpected(fileName, Json.dumps(answer));
	}

	private void assertExpected(String fileName, String actual) throws IOException {
		String path = folder.isEmpty() ? fileName : folder + "/" + fileName;
		actual = roundDecimals(actual.stripTrailing() + "\n");
		if (System.getenv("UPDATE_EXPECTED") != null) {
			Path file = Path.of("src/test/resources/expected", path);
			Files.createDirectories(file.getParent());
			Files.writeString(file, actual);
			return;
		}
		try (InputStream stream = ApiSnapshot.class.getResourceAsStream("/expected/" + path)) {
			assertNotNull("No such file: " + path, stream);
			assertEquals(path, roundDecimals(new String(stream.readAllBytes(), StandardCharsets.UTF_8)), actual);
		}
	}

	/**
	 * Rounds long decimals to 12 digits. The last digits of a calculation may
	 * not be the same on Intel and ARM: 5.0 or 4.999999999999999.
	 */
	static String roundDecimals(String json) {
		return LONG_DECIMAL.matcher(json).replaceAll(number -> String.valueOf(
			new BigDecimal(number.group()).round(new MathContext(12)).doubleValue()));
	}

	/**
	 * Selects all fields of a type and of the types below it. Where a type
	 * appears again, only its name or text is selected, or else its plain
	 * fields. The same is done for the types in `shortTypes`.
	 */
	private String selectAll(String typeName, String... shortTypes) {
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

}
