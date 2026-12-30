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

import java.io.IOException;
import java.util.List;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;

/**
 * Guards what API clients see: the schema, and an answer with every field.
 *
 * The other tests check single values. This one finds the changes which nobody
 * thought of, for example after an upgrade of graphql-java.
 */
public class SchemaTest {

	private static final ApiSnapshot snapshot = new ApiSnapshot(TestVirus.getInstance(), "", "HIVDB_9_2", "ANRS_34");

	@Test
	public void testSchema() throws IOException {
		snapshot.assertSchema("schema-hiv1.graphqls");
	}

	@Test
	public void testSchemaOfOtherVirus() throws IOException {
		new ApiSnapshot(TwoStrainVirus.getInstance(), "").assertSchema("schema-hiv2.graphqls");
	}

	@Test
	public void testAllFieldsOfSequence() throws IOException {
		// an insertion, a stop codon, a mixture, a DRM and a frame shift
		snapshot.assertSequence("sequence-analysis.json",
			sequenceWithRT(69, "ACTAGTAGT", 88, "TAG", 100, "HTA", 184, "ATA", 250, "GACA"));
	}

	@Test
	public void testAllFieldsOfReads() throws IOException {
		snapshot.assertReads("sequence-reads-analysis.json", "HIV1", List.of(
			reads("PR", 30, "AAT", 900, "GAT", 100),
			reads("PR", 46, "ATG", 1000),
			reads("PR", 88, "TAG", 30, "AAT", 970),
			reads("RT", 184, "ATA", 500, "ATG", 500)));
	}

	@Test
	public void testAllFieldsOfMutations() throws IOException {
		snapshot.assertMutations("mutations-analysis.json", List.of("PR:M46L", "RT:M184V", "RT:T69TSS", "IN:Q148*"));
	}

	@Test
	public void testAllFieldsOfGene() throws IOException {
		snapshot.assertGene("gene.json", "IN");
	}

	@Test
	public void testAllFieldsOfVersions() throws IOException {
		snapshot.assertVersions("versions.json");
	}

	@Test
	public void testRoundDecimals() {
		assertEquals("[5.0, 5.0, 20.0]", ApiSnapshot.roundDecimals("[4.999999999999999, 5.0, 20.000000000000004]"));
		assertEquals("3.20821302534E-4, 7", ApiSnapshot.roundDecimals("3.208213025344883E-4, 7"));
	}

}
