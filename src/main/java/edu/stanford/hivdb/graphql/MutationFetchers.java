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
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.sequences.GeneRegions;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.DataFetcher;
import graphql.schema.DataFetchingEnvironment;
import graphql.schema.idl.NaturalEnumValuesProvider;
import graphql.schema.idl.RuntimeWiring;

/** Mutations and how frequent they are */
class MutationFetchers {

	private MutationFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus) {
		wiring
			.type(newTypeWiring("MutationSetFilterOption")
				.enumValues(new NaturalEnumValuesProvider<>(MutationSetFetcher.FilterOption.class)))
			.type(newTypeWiring("Mutation")
				.dataFetcher("consensus", new PropertyFetcher<>("reference"))
				.dataFetcher("isUnsequenced", MutationFetchers::isUnsequenced))
			.type(newTypeWiring("MutationPrevalenceSubtype")
				.dataFetcher("name", env -> env.getSource())
				.dataFetcher("stats", subtypeStats(virus)));
	}

	private static <T extends Virus<T>> boolean isUnsequenced(DataFetchingEnvironment env) {
		Mutation<T> mutation = env.getSource();
		GeneRegions<T> unsequenced = UnsequencedRegions.getFromSource(env.getLocalContext(), mutation.getGene());
		return unsequenced == null ? mutation.isUnsequenced() : mutation.isUnsequenced(unsequenced);
	}

	private static <T extends Virus<T>> DataFetcher<List<Map<String, Object>>> subtypeStats(T virus) {
		return env -> {
			String subtype = env.getSource();
			Set<String> includeGenes = Arguments.getIncludeGenes(env);
			return virus.getNumPatientsForAAPercents(virus.getMainStrain())
				.entrySet().stream()
				.filter(entry -> includeGenes.contains(entry.getKey().getAbstractGene()))
				.map(entry -> {
					Integer[] stat = entry.getValue().get(subtype);
					Map<String, Object> result = new HashMap<>();
					result.put("gene", entry.getKey());
					result.put("totalNaive", stat == null ? 0 : stat[0]);
					result.put("totalTreated", stat == null ? 0 : stat[1]);
					return result;
				})
				.collect(Collectors.toList());
		};
	}

	/** Creates the value of the fields `mutationPrevalences` */
	static List<Map<String, Object>> getPrevalences(MutationSet<?> mutations, Set<String> includeGenes) {
		return mutations
			.filterByNoSplit(mut -> includeGenes.contains(mut.getAbstractGene()))
			.getPrevalences()
			.entrySet().stream()
			.map(entry -> {
				Mutation<?> mutation = entry.getKey();
				Map<Mutation<?>, Map<String, Object>> others = entry.getValue().stream()
					.collect(Collectors.groupingBy(prevalence -> prevalence.getMutation()))
					.entrySet().stream()
					.collect(Collectors.toMap(
						group -> group.getKey(),
						group -> newPrevalenceByAA(group.getKey().getDisplayAAs(), group.getValue())));

				List<Map<String, Object>> matched = new ArrayList<>();
				for (Mutation<?> singleAA : mutation.split()) {
					Map<String, Object> result = others.remove(singleAA);
					matched.add(result != null ? result : newPrevalenceByAA(singleAA.getAAs(), Collections.emptyList()));
				}

				Map<String, Object> result = new HashMap<>();
				result.put("boundMutation", mutation);
				result.put("matched", matched);
				result.put("others", new ArrayList<>(others.values()));
				return result;
			})
			.collect(Collectors.toList());
	}

	private static Map<String, Object> newPrevalenceByAA(String aas, List<?> subtypes) {
		Map<String, Object> result = new HashMap<>();
		result.put("AA", aas);
		result.put("subtypes", subtypes);
		return result;
	}

}
