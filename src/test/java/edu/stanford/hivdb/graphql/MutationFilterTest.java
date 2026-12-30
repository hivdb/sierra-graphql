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

import java.util.List;

import org.junit.Test;

/** Tests the arguments of the field `mutations` */
public class MutationFilterTest {

	private static final String SEQUENCE = sequenceWithRT(
		41, "TTG", 69, "ACTAGTAGT", 88, "TAG", 100, "TGG", 103, "AAC", 184, "ATA", 250, "VAT");

	private static String join(Object analysis, String alias) {
		return String.join(" ", all(at(analysis, alias), "text").toArray(new String[0]));
	}

	private static void assertFiltered(String expected, String arguments) {
		assertEquals(arguments, expected, join(
			analyzeSequence(SEQUENCE, "mutations" + arguments + " { text }"), "mutations"));
	}

	private static void assertOptions(String expected, String... options) {
		StringBuilder selection = new StringBuilder();
		for (int i = 0; i < options.length; i ++) {
			selection.append("m" + i + ": mutations(filterOptions: [" + options[i] + "]) { text } ");
		}
		Object analysis = analyzeSequence(SEQUENCE, selection.toString());
		for (int i = 0; i < options.length; i ++) {
			assertEquals(options[i], expected, join(analysis, "m" + i));
		}
	}

	@Test
	public void testNoFilter() {
		String everything = "M41L T69T_SS W88* L100W K103N M184I D250DHN";
		assertFiltered(everything, "");
		assertFiltered(everything, "(filterOptions: [])");
		assertOptions(everything, "SEQUENCED_ONLY");
	}

	@Test
	public void testMutationLists() {
		assertOptions("M41L T69ins K103N M184I", "DRM", "SDRM", "TSM");
		assertOptions("W88* L100W D250DHN", "notDRM", "notSDRM", "notTSM");
		// all changes at the positions of DRMs, including the DRMs
		assertOptions("M41L T69ins L100W K103N M184I", "DRP");
		assertOptions("W88*", "APOBEC", "STOPCODON");
		assertOptions("M184I", "APOBEC_DRM");
		assertOptions("T69ins", "INSERTION");
		assertOptions("", "DELETION");
		assertOptions("W88* L100W D250H", "UNUSUAL");
		assertOptions("D250DHN", "AMBIGUOUS");
	}

	@Test
	public void testMutationListsOfOneDrugClass() {
		assertOptions("M41L T69ins M184I", "NRTI_DRM", "NRTI_SDRM", "NRTI_TSM");
		assertOptions("K103N", "NNRTI_DRM", "NNRTI_SDRM", "NNRTI_TSM");
		assertOptions("", "PI_DRM", "PI_SDRM", "PI_TSM", "INSTI_DRM", "INSTI_SDRM", "INSTI_TSM");
	}

	@Test
	public void testGenes() {
		assertOptions("M41L T69ins W88* L100W K103N M184I D250HN", "GENE_RT");
		assertOptions("", "GENE_PR", "GENE_IN");
		assertFiltered("", "(includeGenes: [PR, IN])");
	}

	@Test
	public void testTypes() {
		assertOptions("M41L T69ins M184I", "TYPE_NRTI");
		assertOptions("K103N", "TYPE_NNRTI");
		assertOptions("W88* L100W D250HN", "TYPE_OTHER");
		assertOptions("", "TYPE_MAJOR", "TYPE_ACCESSORY");
		assertFiltered("M41L T69T_SS M184I", "(mutationType: NRTI)");
	}

	@Test
	public void testDrugClass() {
		assertFiltered("K103N", "(drugClass: NNRTI)");
		assertFiltered("", "(drugClass: PI)");
	}

	@Test
	public void testSeveralFilters() {
		assertOptions("M184I", "DRM, APOBEC_DRM");
		assertFiltered("K103N", "(filterOptions: [DRM], drugClass: NNRTI, includeGenes: [RT])");
	}

	@Test
	public void testCustomList() {
		assertFiltered("M41L", "(filterOptions: [CUSTOMLIST], customList: [\"RT:M41L\", \"PR:M46I\"])");
		// the gene can be left out where the field belongs to one gene
		Object analysis = analyzeSequence(SEQUENCE,
			"alignedGeneSequences { mutations(filterOptions: [CUSTOMLIST], customList: [\"M41L\"]) { text } }");
		List<String> genes = List.of("PR", "RT", "IN");
		assertEquals(3, all(at(analysis, "alignedGeneSequences"), "mutations").size());
		assertEquals("M41L", join(at(analysis, "alignedGeneSequences", genes.indexOf("RT")), "mutations"));
		assertEquals("", join(at(analysis, "alignedGeneSequences", genes.indexOf("PR")), "mutations"));
	}

	@Test
	public void testFiltersOfReads() {
		Object analysis = analyzeReads(
			List.of(reads("PR", 46, "ATA", 100), reads("RT", 41, "TTG", 100)),
			"mutations(filterOptions: [SEQUENCED_ONLY]) { text } nrti: mutations(filterOptions: [NRTI_DRM]) { text } " +
			"allGeneSequenceReads { mutations(filterOptions: [CUSTOMLIST], customList: [\"M46I\"]) { text isUnsequenced } }");
		assertEquals("M46I M41L", join(analysis, "mutations"));
		assertEquals("M41L", join(analysis, "nrti"));
		assertEquals("M46I", join(at(analysis, "allGeneSequenceReads", 0), "mutations"));
		assertEquals("", join(at(analysis, "allGeneSequenceReads", 1), "mutations"));
		assertEquals(false, at(analysis, "allGeneSequenceReads", 0, "mutations", 0, "isUnsequenced"));
	}

}
