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

import java.util.Map;
import java.util.stream.Collectors;

import edu.stanford.hivdb.comments.CommentType;
import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.mutations.MutationType;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.idl.NaturalEnumValuesProvider;
import graphql.schema.idl.RuntimeWiring;

/** Strains, genes, drugs and the enums whose values are Java objects */
class VirusFetchers {

	private VirusFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus) {
		Map<String, Strain<T>> strains = virus.getStrains().stream()
			.collect(Collectors.toMap(strain -> strain.toString(), strain -> strain));
		Map<String, MutationType<T>> mutationTypes = virus.getMutationTypes().stream()
			.collect(Collectors.toMap(type -> type.toString(), type -> type));
		wiring
			.type(newTypeWiring("StrainEnum").enumValues(strains::get))
			.type(newTypeWiring("MutationType").enumValues(mutationTypes::get))
			.type(newTypeWiring("CommentType").enumValues(new NaturalEnumValuesProvider<>(CommentType.class)))
			.type(newTypeWiring("Strain")
				.dataFetcher("display", new PropertyFetcher<>("displayText")))
			.type(newTypeWiring("Gene")
				.dataFetcher("name", new PropertyFetcher<>("abstractGene"))
				.dataFetcher("nameWithStrain", new PropertyFetcher<>("name"))
				.dataFetcher("reference", new PropertyFetcher<>("refSequence"))
				.dataFetcher("consensus", new PropertyFetcher<>("refSequence"))
				.dataFetcher("AASize", new PropertyFetcher<>("getAASize"))
				.dataFetcher("NASize", new PropertyFetcher<>("getNASize")))
			.type(newTypeWiring("DrugClass")
				.dataFetcher("gene", env -> getGene(virus, env.<DrugClass<T>>getSource()))
				.dataFetcher("drugResistMutations", new MutationSetFetcher<>(virus, "drugResistMutations"))
				.dataFetcher("surveilDrugResistMutations", new MutationSetFetcher<>(virus, "surveilDrugResistMutations"))
				.dataFetcher("rxSelectedMutations", new MutationSetFetcher<>(virus, "rxSelectedMutations")));
	}

	/** The gene of a drug class in the main strain, or else in the first strain of the drug class */
	static <T extends Virus<T>> Gene<T> getGene(T virus, DrugClass<T> drugClass) {
		Strain<T> strain = virus.getMainStrain();
		if (!drugClass.supportStrain(strain)) {
			strain = drugClass.getStrains().stream().sorted().findFirst().orElse(null);
		}
		return strain == null ? null : strain.getGene(drugClass.getAbstractGene());
	}

}
