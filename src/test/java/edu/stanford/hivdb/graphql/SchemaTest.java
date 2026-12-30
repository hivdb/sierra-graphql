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

import java.io.IOException;
import java.util.List;
import java.util.Map;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;
import graphql.schema.GraphQLSchema;
import graphql.schema.idl.SchemaPrinter;

/**
 * Guards what API clients see: the schema, and an answer with every field.
 *
 * The other tests check single values. This one finds the changes which nobody
 * thought of, for example after an upgrade of graphql-java.
 */
public class SchemaTest {

	private static final GraphQLSchema schema = SierraSchema.makeSchema(TestVirus.getInstance());

	private static String print(GraphQLSchema schema) {
		return new SchemaPrinter(
			SchemaPrinter.Options.defaultOptions().includeDirectiveDefinitions(false)
		).print(schema);
	}

	@Test
	public void testSchema() throws IOException {
		assertExpected("schema-hiv1.graphqls", print(schema));
	}

	@Test
	public void testSchemaOfOtherVirus() throws IOException {
		assertExpected("schema-hiv2.graphqls", print(SierraSchema.makeSchema(TwoStrainVirus.getInstance())));
	}

	private static String selectAllOf(String type) {
		// these are the same for every request, see testAllFieldsOfGene
		return selectAll(schema, type, "Gene", "DrugClass", "Drug")
			// fields which need arguments, or have too long answers without
			.replace("algorithmComparison ", "algorithmComparison(algorithms: [HIVDB_9_2, ANRS_34]) ")
			.replace("histogramByCodonReads ", "histogramByCodonReads(codonReadsCutoffs: [16, 32]) ")
			.replace(" codonReads ", " codonReads(maxProportion: 1, minProportion: 0) ")
			.replace("internalJsonAllPositionCodonReads ", "internalJsonAllPositionCodonReads(maxProportion: 1, minProportion: 0) ")
			.replace("percentile ", "percentile(p: 50) ");
	}

	@Test
	public void testAllFieldsOfSequence() throws IOException {
		// an insertion, a stop codon, a mixture, a DRM and a frame shift
		String sequence = sequenceWithRT(69, "ACTAGTAGT", 88, "TAG", 100, "HTA", 184, "ATA", 250, "GACA");
		assertExpectedJson("sequence-analysis.json", analyzeSequence(sequence, selectAllOf("SequenceAnalysis")));
	}

	@Test
	public void testAllFieldsOfReads() throws IOException {
		assertExpectedJson("sequence-reads-analysis.json", analyzeReads(List.of(
			reads("PR", 30, "AAT", 900, "GAT", 100),
			reads("PR", 46, "ATG", 1000),
			reads("PR", 88, "TAG", 30, "AAT", 970),
			reads("RT", 184, "ATA", 500, "ATG", 500)
		), selectAllOf("SequenceReadsAnalysis")));
	}

	@Test
	public void testAllFieldsOfMutations() throws IOException {
		assertExpectedJson("mutations-analysis.json", analyzeMutations(
			List.of("PR:M46L", "RT:M184V", "RT:T69TSS", "IN:Q148*"), selectAllOf("MutationsAnalysis")));
	}

	@Test
	public void testAllFieldsOfGene() throws IOException {
		assertExpectedJson("gene.json", get("{ genes(names: [IN]) { " + selectAll(schema, "Gene") + " } }"));
	}

	@Test
	public void testAllFieldsOfVersions() throws IOException {
		assertExpectedJson("versions.json", execute(
			"{ currentVersion { " + selectAll(schema, "DrugResistanceAlgorithm") + " } " +
			"currentProgramVersion { " + selectAll(schema, "SierraVersion") + " } " +
			"mutationPrevalenceSubtypes { " + selectAll(schema, "MutationPrevalenceSubtype", "Gene") + " } }",
			Map.of()).getData());
	}

}
