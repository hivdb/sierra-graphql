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

import static graphql.schema.idl.TypeRuntimeWiring.newTypeWiring;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.apache.commons.lang3.tuple.Triple;

import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.DataFetchingEnvironment;
import graphql.schema.idl.RuntimeWiring;

/**
 * Analysis of lists of mutations. The source of its fields is a triple of the
 * genes, the mutations and the name.
 */
class MutationsAnalysisFetchers {

	private MutationsAnalysisFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus) {
		wiring.type(newTypeWiring("MutationsAnalysis")
			.dataFetcher("name", env -> env.<Triple<?, ?, ?>>getSource().getRight())
			.dataFetcher("validationResults", env -> virus.validateMutations(
				MutationSetFetcher.getMutations(env.getSource()), Arguments.getIncludeGenes(env)))
			.dataFetcher("allGeneMutations", env -> {
				Set<String> includeGenes = Arguments.getIncludeGenes(env);
				return MutationsAnalysisFetchers.<T>getMutationsByGene(env).entrySet().stream()
					.filter(entry -> includeGenes.contains(entry.getKey().getAbstractGene()))
					.map(entry -> Map.of("gene", entry.getKey(), "mutations", entry.getValue()))
					.toList();
			})
			.dataFetcher("mutationPrevalences", env -> MutationFetchers.getPrevalences(
				MutationSetFetcher.<T>getMutations(env.getSource()), Arguments.getIncludeGenes(env))))
			.type(newTypeWiring("GeneMutations")
				.dataFetcher("mutations", new MutationSetFetcher<>(virus)));
	}

	static <T extends Virus<T>> Triple<Set<Gene<T>>, MutationSet<T>, String> newSource(
		T virus, List<String> mutations, String name
	) {
		return Triple.of(virus.extractMutationGenes(mutations), virus.newMutationSet(mutations), name);
	}

	static <T extends Virus<T>> List<Triple<Set<Gene<T>>, MutationSet<T>, String>> newSources(
		T virus, List<List<String>> patterns, List<String> names
	) {
		List<Triple<Set<Gene<T>>, MutationSet<T>, String>> results = new ArrayList<>();
		for (int i = 0; i < patterns.size(); i ++) {
			String name = names != null && i < names.size() ? names.get(i) : null;
			results.add(newSource(virus, patterns.get(i), name));
		}
		return results;
	}

	/** Includes the genes for which no mutation is left */
	static <T extends Virus<T>> Map<Gene<T>, MutationSet<T>> getMutationsByGene(DataFetchingEnvironment env) {
		Triple<Set<Gene<T>>, MutationSet<T>, String> source = env.getSource();
		Map<Gene<T>, MutationSet<T>> mutationsByGene = source.getMiddle().groupByGene();
		for (Gene<T> gene : source.getLeft()) {
			mutationsByGene.computeIfAbsent(gene, key -> new MutationSet<>());
		}
		return mutationsByGene;
	}

}
