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

import java.util.HashMap;
import java.util.Map;

import edu.stanford.hivdb.viruses.Virus;
import graphql.GraphQL;
import graphql.execution.instrumentation.ChainedInstrumentation;
import graphql.parser.ParserOptions;
import graphql.scalars.ExtendedScalars;
import graphql.schema.DataFetcher;
import graphql.schema.GraphQLSchema;
import graphql.schema.idl.FieldWiringEnvironment;
import graphql.schema.idl.RuntimeWiring;
import graphql.schema.idl.SchemaGenerator;
import graphql.schema.idl.WiringFactory;

/**
 * Creates the schema of a virus.
 *
 * The types and their documentation are in the `.graphqls` files. A field is
 * read from the property of the same name; the `*Fetchers` classes have the
 * code of all other fields.
 */
public class SierraSchema {

	private static final int MAXIMUM_SEQUENCES_PER_PAYLOAD = getEnv("MAXIMUM_SEQUENCES_PER_PAYLOAD", 120);
	private static final int MAXIMUM_FIELDS_PER_QUERY = getEnv("MAXIMUM_FIELDS_PER_QUERY", 500);
	private static final int MAXIMUM_ANALYSES_PER_QUERY = getEnv("MAXIMUM_ANALYSES_PER_QUERY", 5);
	private static final int MAXIMUM_RESPONSE_BASE_SIZE = getEnv("MAXIMUM_RESPONSE_BASE_SIZE", 300000);
	private static final int MAXIMUM_RESPONSE_SIZE_PER_ANALYSIS = getEnv("MAXIMUM_RESPONSE_SIZE_PER_ANALYSIS", 750000);
	private static final int MAXIMUM_RESPONSE_SIZE_PER_REQUEST_CHARACTER = getEnv("MAXIMUM_RESPONSE_SIZE_PER_REQUEST_CHARACTER", 50);
	private static final int MAXIMUM_QUERY_CHARACTERS = 10 * 1024 * 1024;
	private static final int MAXIMUM_QUERY_TOKENS = 100000;

	private static final Map<Virus<?>, GraphQLSchema> schemas = new HashMap<>();

	static {
		// The default limits of graphql-java (1 MB and 15,000 tokens) are too
		// low for clients which write sequences or reads in the query itself
		// instead of sending them as variables.
		ParserOptions.setDefaultOperationParserOptions(
			ParserOptions.getDefaultOperationParserOptions().transform(builder -> builder
				.maxCharacters(MAXIMUM_QUERY_CHARACTERS)
				.maxTokens(MAXIMUM_QUERY_TOKENS)
				.maxWhitespaceTokens(MAXIMUM_QUERY_CHARACTERS)));
	}

	private SierraSchema() {}

	private static int getEnv(String name, int defaultValue) {
		String value = System.getenv(name);
		return value == null ? defaultValue : Integer.parseInt(value);
	}

	/**
	 * Returns the schema of a virus: the shared schema, the extension of the
	 * virus and their data fetchers. The schema is made once per virus.
	 *
	 * @param <T> the virus
	 * @param virus the virus
	 * @return the schema
	 */
	public static synchronized <T extends Virus<T>> GraphQLSchema makeSchema(T virus) {
		GraphQLSchema schema = schemas.get(virus);
		if (schema == null) {
			schema = new SchemaGenerator().makeExecutableSchema(
				SchemaGenerator.Options.defaultOptions().useCommentsAsDescriptions(false),
				SchemaDefinition.load(virus),
				makeWiring(virus));
			schemas.put(virus, schema);
		}
		return schema;
	}

	private static <T extends Virus<T>> RuntimeWiring makeWiring(T virus) {
		RuntimeWiring.Builder wiring = RuntimeWiring.newRuntimeWiring()
			.codeRegistry(virus.getVirusGraphQLExtension().getExtendedCodonRegistry())
			.wiringFactory(new WiringFactory() {
				@Override
				public DataFetcher<?> getDefaultDataFetcher(FieldWiringEnvironment env) {
					return new PropertyFetcher<>(env.getFieldDefinition().getName());
				}
			})
			// the descriptions of graphql-java change with its version
			.scalar(ExtendedScalars.GraphQLLong.transform(scalar -> scalar.description("Long type")))
			.scalar(ExtendedScalars.GraphQLChar.transform(scalar -> scalar.description("Built-in Char as Character")));
		RootFetchers.addTo(wiring, virus, MAXIMUM_SEQUENCES_PER_PAYLOAD);
		VirusFetchers.addTo(wiring, virus);
		MutationFetchers.addTo(wiring, virus);
		MutationsAnalysisFetchers.addTo(wiring, virus);
		SequenceAnalysisFetchers.addTo(wiring, virus);
		SequenceReadsFetchers.addTo(wiring, virus);
		if (virus.getDefaultDrugResistAlgorithm() != null) {
			DrugResistanceFetchers.addTo(wiring, virus);
		}
		return wiring.build();
	}

	/**
	 * Creates the GraphQL executor for public web services.
	 *
	 * Always use this method instead of building one directly from
	 * `makeSchema`, otherwise the query limits are not applied.
	 */
	public static <T extends Virus<T>> GraphQL makeGraphQL(T virus) {
		return GraphQL.newGraphQL(makeSchema(virus))
			.instrumentation(new ChainedInstrumentation(
				new QueryLimitInstrumentation(MAXIMUM_FIELDS_PER_QUERY, MAXIMUM_ANALYSES_PER_QUERY),
				new ResponseLimitInstrumentation(
					MAXIMUM_RESPONSE_BASE_SIZE,
					MAXIMUM_RESPONSE_SIZE_PER_ANALYSIS,
					MAXIMUM_SEQUENCES_PER_PAYLOAD,
					MAXIMUM_RESPONSE_SIZE_PER_REQUEST_CHARACTER)))
			.build();
	}

}
