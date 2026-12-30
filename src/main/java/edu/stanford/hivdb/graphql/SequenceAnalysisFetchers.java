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

import static graphql.schema.idl.TypeRuntimeWiring.newTypeWiring;

import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import edu.stanford.hivdb.genotypes.BoundGenotype;
import edu.stanford.hivdb.genotypes.GenotypeClassificationLevel;
import edu.stanford.hivdb.genotypes.GenotypeResult;
import edu.stanford.hivdb.sequences.AlignedGeneSeq;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.DataFetcher;
import graphql.schema.idl.NaturalEnumValuesProvider;
import graphql.schema.idl.RuntimeWiring;

/** Analysis of consensus sequences */
class SequenceAnalysisFetchers {

	private SequenceAnalysisFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus) {
		DataFetcher<List<BoundGenotype<T>>> subtypes = env -> getFirstSubtypes(
			env.<AlignedSequence<T>>getSource().getGenotypeResult(), env.getArgument("first"));
		wiring
			.type(newTypeWiring("HIVClassificationLevel")
				.enumValues(new NaturalEnumValuesProvider<>(GenotypeClassificationLevel.class)))
			.type(newTypeWiring("SequenceAnalysis")
				.dataFetcher("subtypes", env -> subtypes.get(env).stream()
					.map(SequenceAnalysisFetchers::toDeprecatedSubtype)
					.toList())
				.dataFetcher("subtypesV2", subtypes)
				.dataFetcher("genotypes", subtypes)
				.dataFetcher("validationResults", env ->
					env.<AlignedSequence<T>>getSource().getValidationResults(Arguments.getIncludeGenes(env)))
				.dataFetcher("alignedGeneSequences", env ->
					env.<AlignedSequence<T>>getSource().getAlignedGeneSequences(Arguments.getIncludeGenes(env)))
				.dataFetcher("mutations", new MutationSetFetcher<>(virus))
				.dataFetcher("mutationPrevalences", env -> MutationFetchers.getPrevalences(
					env.<AlignedSequence<T>>getSource().getMutations(), Arguments.getIncludeGenes(env)))
				.dataFetcher("frameShifts", env -> {
					Set<String> includeGenes = Arguments.getIncludeGenes(env);
					return env.<AlignedSequence<T>>getSource().getFrameShifts().stream()
						.filter(frameShift -> includeGenes.contains(frameShift.getAbstractGene()))
						.toList();
				}))
			.type(newTypeWiring("AlignedGeneSequence")
				.dataFetcher("mutations", new MutationSetFetcher<>(virus))
				.dataFetcher("adjustedAlignedAAs", env -> {
					AlignedGeneSeq<T> geneSeq = env.getSource();
					String strain = env.getArgument("targetStrain");
					return strain == null ? geneSeq.getAdjustedAlignedAAs() : geneSeq.getAdjustedAlignedAAs(strain);
				})
				.dataFetcher("adjustedAlignedNAs", env -> {
					AlignedGeneSeq<T> geneSeq = env.getSource();
					String strain = env.getArgument("targetStrain");
					return strain == null ? geneSeq.getAdjustedAlignedNAs() : geneSeq.getAdjustedAlignedNAs(strain);
				}));
	}

	static <T extends Virus<T>> List<BoundGenotype<T>> getFirstSubtypes(GenotypeResult<T> result, int first) {
		if (result == null) {
			return Collections.emptyList();
		}
		List<BoundGenotype<T>> matches = result.getAllMatches();
		return matches.subList(0, Math.min(first, matches.size()));
	}

	private static Map<String, Object> toDeprecatedSubtype(BoundGenotype<?> subtype) {
		String distancePcnt = subtype.getDistancePcnt().replace("%", "");
		Map<String, Object> result = new HashMap<>();
		result.put("name", subtype.getGenotype().getIndexName());
		result.put("distancePcnt", Double.parseDouble(distancePcnt));
		result.put("display", subtype.getDisplay());
		return result;
	}

}
