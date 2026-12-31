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

import java.util.Collections;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.stream.Collectors;

import edu.stanford.hivdb.mutations.PositionCodonReads;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.seqreads.SequenceReadsAssembler;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.UntranslatedRegion;
import edu.stanford.hivdb.viruses.Virus;
import graphql.GraphQLException;

/** Reads the argument `sequenceReads` */
class SequenceReadsInput {

	private SequenceReadsInput() {}

	static <T extends Virus<T>> SequenceReads<T> toSequenceReads(Map<String, Object> input) {
		String name = getRequired(input, "name");
		Strain<T> strain = getRequired(input, "strain");
		List<Map<String, Object>> allReads = getRequired(input, "allReads");
		List<Map<String, Object>> untranslatedRegions = get(input, "untranslatedRegions");
		if (untranslatedRegions == null) {
			untranslatedRegions = Collections.emptyList();
		}

		return SequenceReads.fromCodonReadsTable(
			name,
			strain,
			allReads.stream()
				.map(reads -> toPositionCodonReads(strain, reads))
				// Positions are caller-controlled and used downstream to size the
				// padding around reads, so out-of-range ones must not get through.
				.filter(SequenceReadsInput::isPositionInGene)
				.collect(Collectors.toList()),
			untranslatedRegions.stream()
				.map(utr -> new UntranslatedRegion(
					get(utr, "name"), get(utr, "refStart"), get(utr, "refEnd"), get(utr, "consensus")))
				.filter(utr -> isWithinReference(utr, strain))
				.collect(Collectors.toList()),
			get(input, "maxMixtureRate"),
			get(input, "minPrevalence"),
			get(input, "minCodonReads"),
			get(input, "minPositionReads"));
	}

	@SuppressWarnings("unchecked")
	private static <V> V get(Map<String, Object> input, String field) {
		return (V) input.get(field);
	}

	private static <V> V getRequired(Map<String, Object> input, String field) {
		V value = get(input, field);
		if (value == null) {
			throw new GraphQLException("`" + field + "` is a required field but doesn't have value");
		}
		return value;
	}

	private static <T extends Virus<T>> PositionCodonReads<T> toPositionCodonReads(
		Strain<T> strain, Map<String, Object> input
	) {
		List<Map<String, Object>> codonReads = get(input, "allCodonReads");
		Map<String, Long> allCodonReads = codonReads.stream().collect(Collectors.toMap(
			reads -> toCodon(get(reads, "codon")),
			reads -> reads.containsKey("reads") ? SequenceReadsInput.<Long>get(reads, "reads") : 0L,
			Long::sum));
		Long totalReads = get(input, "totalReads");
		if (totalReads < 0) {
			totalReads = allCodonReads.values().stream().reduce(Long::sum).get();
		}
		return new PositionCodonReads<>(
			strain.getGene(get(input, "gene")), SequenceReadsInput.<Integer>get(input, "position"), totalReads, allCodonReads);
	}

	private static String toCodon(String codon) {
		codon = codon.toUpperCase(Locale.ROOT);
		return codon.length() < 3 ? (codon + "---").substring(0, 3) : codon;
	}

	private static boolean isPositionInGene(PositionCodonReads<?> reads) {
		return reads.getPosition() >= 1 && reads.getPosition() <= reads.getGene().getAASize();
	}

	/**
	 * Tests if an untranslated region stays within the reference genome.
	 *
	 * The assembler pads the consensus by the distance between the submitted
	 * region and the configured one, so this distance must be bounded.
	 */
	private static <T extends Virus<T>> boolean isWithinReference(UntranslatedRegion utr, Strain<T> strain) {
		SequenceReadsAssembler<T> assembler = strain.getSequenceReadsAssembler();
		if (assembler == null || utr.getRefStart() == null || utr.getRefEnd() == null) {
			return true;
		}
		long lastNA = assembler.getRegions().stream()
			.filter(region -> region.getRefEnd() != null)
			.mapToLong(region -> region.getRefEnd())
			.max()
			// no untranslated region is configured, hence none will be assembled
			.orElse(Long.MAX_VALUE);
		return utr.getRefStart() >= 1 && utr.getRefEnd() <= lastNA;
	}

}
