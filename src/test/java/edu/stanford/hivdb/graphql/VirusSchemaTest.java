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
import static org.junit.Assert.assertNull;
import static graphql.schema.FieldCoordinates.coordinates;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Proxy;
import java.util.List;
import java.util.Map;

import org.junit.Test;

import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.testutils.TwoStrainVirus;
import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.VirusGraphQLExtension;
import graphql.ExecutionResult;
import graphql.schema.DataFetcher;
import graphql.schema.GraphQLCodeRegistry;
import graphql.schema.GraphQLEnumType;
import graphql.schema.GraphQLSchema;

/** Tests what the schema of a virus depends on */
public class VirusSchemaTest {

	/** Creates a virus which differs from HIV-2 only in these methods */
	@SuppressWarnings({"unchecked", "rawtypes"})
	private static TwoStrainSchema newVirus(Map<String, Object> results) {
		TwoStrainVirus original = TwoStrainVirus.getInstance();
		Virus virus = (Virus) Proxy.newProxyInstance(
			VirusSchemaTest.class.getClassLoader(), new Class<?>[] { Virus.class },
			(proxy, method, args) -> {
				// the schemas are kept in a map
				if (method.getName().equals("hashCode")) {
					return System.identityHashCode(proxy);
				}
				if (method.getName().equals("equals")) {
					return proxy == args[0];
				}
				if (method.getName().equals("getDefaultDrugResistAlgorithm")) {
					return null;
				}
				if (method.getName().equals("getDrugResistAlgorithms")) {
					// sierra-hcv has a list of algorithms, but not their files
					throw new ExceptionInInitializerError("Invalid resource name");
				}
				if (results.containsKey(method.getName())) {
					return results.get(method.getName());
				}
				try {
					return method.invoke(original, args);
				}
				catch (InvocationTargetException e) {
					throw e.getCause();
				}
			});
		return new TwoStrainSchema(SierraSchema.makeSchema(virus), SierraSchema.makeGraphQL(virus));
	}

	private record TwoStrainSchema(GraphQLSchema schema, graphql.GraphQL graphQL) {}

	@Test
	public void testVirusWithoutAlgorithm() {
		TwoStrainSchema virus = newVirus(Map.of());
		assertNull(virus.schema.getObjectType("SequenceAnalysis").getField("drugResistance"));
		assertNull(virus.schema.getObjectType("SequenceReadsAnalysis").getField("algorithmComparison"));
		assertNull(virus.schema.getObjectType("MutationsAnalysis").getField("drugResistance"));
		assertNull(virus.schema.getType("ASIAlgorithm"));
		assertNotNull(virus.schema.getObjectType("SequenceAnalysis").getField("mutations"));

		ExecutionResult result = virus.graphQL.execute("{ currentVersion { text } genes(names: [PR]) { name } }");
		assertEquals(List.of(), result.getErrors());
		assertEquals(null, result.<Map<String, Object>>getData().get("currentVersion"));
	}

	@Test
	public void testEmptyEnum() {
		TwoStrainSchema virus = newVirus(Map.of("getDrugs", List.of(), "getDrugClasses", List.of()));
		for (String name : List.of("DrugEnum", "DrugClassEnum")) {
			GraphQLEnumType type = (GraphQLEnumType) virus.schema.getType(name);
			assertEquals(1, type.getValues().size());
			assertEquals("Placeholder, never returned.", type.getValue("NOT_AVAILABLE").getDescription());
		}
	}

	@Test
	public void testExtension() {
		TwoStrainSchema virus = newVirus(Map.of("getVirusGraphQLExtension", new VirusGraphQLExtension() {
			@Override
			public String getExtendedSchema() {
				return """
					extend type Root {
						"Not in other viruses"
						lineages(names: [String] = ["A"]): [Lineage]
						unchanged(includeGenes: [EnumGene]): [String]
					}
					type Lineage { name: String, text: String }
					""";
			}

			@Override
			public GraphQLCodeRegistry getExtendedCodonRegistry() {
				DataFetcher<?> lineages = env ->
					env.<List<String>>getArgument("names").stream().map(name -> Map.of("name", name)).toList();
				DataFetcher<?> unchanged = env -> env.getArgument("includeGenes");
				return GraphQLCodeRegistry.newCodeRegistry()
					.dataFetcher(coordinates("Root", "lineages"), lineages)
					.dataFetcher(coordinates("Root", "unchanged"), unchanged)
					.build();
			}
		}));
		assertEquals("Not in other viruses", virus.schema.getObjectType("Root").getField("lineages").getDescription());

		ExecutionResult result = virus.graphQL.execute("{ lineages { name text } unchanged }");
		assertEquals(List.of(), result.getErrors());
		assertEquals(Map.of(
			"lineages", List.of(Map.of("name", "A", "text", "{name=A}")),
			// this argument has the same default value as in all other fields
			"unchanged", List.of("PR", "RT", "IN")
		), result.getData());
	}

	@Test
	public void testExtensionWithMutations() {
		TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();
		MutationSet<TwoStrainVirus> mutations = hiv2.newMutationSet("PR:I50V, RT:K65R, RT:V75T, RT:E138K");
		TwoStrainSchema virus = newVirus(Map.of("getVirusGraphQLExtension", new VirusGraphQLExtension() {
			@Override
			public String getExtendedSchema() {
				return """
					extend type Root { comment: Comment }
					type Comment {
						triggeredMutations(filterOptions: [MutationSetFilterOption], mutationType: MutationType): [Mutation]
					}
					""";
			}

			@Override
			public GraphQLCodeRegistry getExtendedCodonRegistry() {
				DataFetcher<?> comment = env -> Map.of("triggeredMutations", mutations);
				return GraphQLCodeRegistry.newCodeRegistry()
					.dataFetcher(coordinates("Root", "comment"), comment)
					.dataFetcher(coordinates("Comment", "triggeredMutations"), new MutationSetFetcher<>(hiv2, "triggeredMutations"))
					.build();
			}
		}));

		ExecutionResult result = virus.graphQL.execute(
			"{ comment { all: triggeredMutations { text } drms: triggeredMutations(filterOptions: [DRM]) { text } } }");
		assertEquals(List.of(), result.getErrors());
		assertEquals(Map.of("comment", Map.of(
			"all", toTexts(mutations),
			"drms", toTexts(mutations.getDRMs())
		)), result.getData());
		assertEquals(2, mutations.getDRMs().size());
	}

	private static List<Map<String, String>> toTexts(MutationSet<?> mutations) {
		return mutations.stream().map(mut -> Map.of("text", mut.getShortText())).toList();
	}

}
