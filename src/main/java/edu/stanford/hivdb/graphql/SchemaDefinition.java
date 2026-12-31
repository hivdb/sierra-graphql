/*

	Copyright (C) 2017 Stanford HIVDB team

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

import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collection;
import java.util.List;

import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm;
import edu.stanford.hivdb.viruses.Virus;
import graphql.language.ArrayValue;
import graphql.language.AstTransformer;
import graphql.language.Description;
import graphql.language.Document;
import graphql.language.EnumTypeDefinition;
import graphql.language.EnumValue;
import graphql.language.EnumValueDefinition;
import graphql.language.InputValueDefinition;
import graphql.language.Node;
import graphql.language.NodeVisitorStub;
import graphql.language.Value;
import graphql.parser.Parser;
import graphql.parser.ParserEnvironment;
import graphql.parser.ParserOptions;
import graphql.schema.idl.SchemaParser;
import graphql.schema.idl.TypeDefinitionRegistry;
import graphql.util.TraversalControl;
import graphql.util.TraverserContext;
import graphql.util.TreeTransformerUtil;

/**
 * Reads the schema from the resource files (*.graphqls) and adds what depends
 * on the data of a virus: the enums and some default values.
 */
class SchemaDefinition {

	private static final List<String> FILES = List.of(
		"root", "virus", "mutations", "mutations-analysis", "sequence-analysis", "sequence-reads-analysis");
	private static final String DRUG_RESISTANCE_FILE = "drug-resistance";

	private SchemaDefinition() {}

	static TypeDefinitionRegistry load(Virus<?> virus) {
		DrugResistanceAlgorithm<?> algorithm = virus.getDefaultDrugResistAlgorithm();
		StringBuilder schema = new StringBuilder();
		FILES.forEach(name -> schema.append(readFile(name)));
		if (algorithm != null) {
			schema.append(readFile(DRUG_RESISTANCE_FILE));
		}
		schema.append(virus.getVirusGraphQLExtension().getExtendedSchema());

		Document document = Parser.parse(ParserEnvironment.newParserEnvironment()
			.document(schema.toString())
			.parserOptions(ParserOptions.getDefaultSdlParserOptions())
			.build());
		ArrayValue.Builder defaultGenes = ArrayValue.newArrayValue();
		for (String gene : virus.getDefaultIncludedGenes()) {
			defaultGenes.value(EnumValue.of(gene));
		}
		document = setDefaultValue(document, "includeGenes", defaultGenes.build());

		TypeDefinitionRegistry registry;
		if (algorithm != null) {
			document = setDefaultValue(document, "algorithm", EnumValue.of(algorithm.getEnumCompatName()));
			registry = new SchemaParser().buildRegistry(document);
			registry.add(newEnum("ASIAlgorithm", "ASI algorithm.",
				virus.getDrugResistAlgorithms().stream().map(alg -> alg.getEnumCompatName()).toList()));
		}
		else {
			registry = new SchemaParser().buildRegistry(document);
		}
		registry.add(newEnum("EnumGene", null, virus.getAbstractGenes()));
		registry.add(newEnum("StrainEnum", null, toNames(virus.getStrains())));
		registry.add(newEnum("MutationType", "Mutation type.", toNames(virus.getMutationTypes())));
		registry.add(newEnum("DrugClassEnum", null, toNames(virus.getDrugClasses())));
		registry.add(newEnum("DrugEnum", null, toNames(virus.getDrugs())));
		registry.add(newEnum("Subtype", "SubtypeName",
			virus.getGenotypes().stream().map(genotype -> genotype.getIndexName()).toList()));
		return registry;
	}

	private static String readFile(String name) {
		try (InputStream stream = SchemaDefinition.class.getResourceAsStream(name + ".graphqls")) {
			return new String(stream.readAllBytes(), StandardCharsets.UTF_8) + "\n";
		} catch (IOException e) {
			throw new UncheckedIOException(e);
		}
	}

	private static List<String> toNames(Collection<?> objects) {
		return objects.stream().map(object -> object.toString()).toList();
	}

	/**
	 * GraphQL doesn't allow an empty enum, but some viruses have for example no
	 * drugs.
	 */
	private static EnumTypeDefinition newEnum(String name, String description, Collection<String> values) {
		List<EnumValueDefinition> definitions = new ArrayList<>();
		for (String value : values) {
			definitions.add(EnumValueDefinition.newEnumValueDefinition().name(value).build());
		}
		if (definitions.isEmpty()) {
			definitions.add(EnumValueDefinition.newEnumValueDefinition()
				.name("NOT_AVAILABLE")
				.description(newDescription("Placeholder, never returned."))
				.build());
		}
		return EnumTypeDefinition.newEnumTypeDefinition()
			.name(name)
			.description(description == null ? null : newDescription(description))
			.enumValueDefinitions(definitions)
			.build();
	}

	private static Description newDescription(String text) {
		return new Description(text, null, false);
	}

	/** Sets the default value of all arguments with this name */
	private static Document setDefaultValue(Document document, String argument, Value<?> defaultValue) {
		return (Document) new AstTransformer().transform(document, new NodeVisitorStub() {
			@Override
			@SuppressWarnings("rawtypes")
			public TraversalControl visitInputValueDefinition(InputValueDefinition node, TraverserContext<Node> context) {
				if (node.getName().equals(argument)) {
					return TreeTransformerUtil.changeNode(context, node.transform(builder -> builder.defaultValue(defaultValue)));
				}
				return TraversalControl.CONTINUE;
			}
		});
	}

}
