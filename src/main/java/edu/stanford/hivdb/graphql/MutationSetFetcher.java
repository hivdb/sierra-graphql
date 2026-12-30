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

import java.util.Collection;
import java.util.Collections;
import java.util.List;

import org.apache.commons.lang3.tuple.Triple;

import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.mutations.MutationType;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.WithGene;
import graphql.execution.DataFetcherResult;
import graphql.schema.DataFetcher;
import graphql.schema.DataFetchingEnvironment;

/**
 * Gets a set of mutations, by default the property `mutations`, and applies
 * the filters in the arguments of its field.
 */
public class MutationSetFetcher<T extends Virus<T>> implements DataFetcher<DataFetcherResult<MutationSet<T>>> {

	/** The descriptions are in the schema */
	enum FilterOption {
		APOBEC, APOBEC_DRM, DRM, DRP, notDRM, SEQUENCED_ONLY,
		PI_DRM, NRTI_DRM, NNRTI_DRM, INSTI_DRM,
		SDRM, notSDRM, PI_SDRM, NRTI_SDRM, NNRTI_SDRM, INSTI_SDRM,
		TSM, notTSM, PI_TSM, NRTI_TSM, NNRTI_TSM, INSTI_TSM,
		GENE_PR, GENE_RT, GENE_IN,
		TYPE_MAJOR, TYPE_ACCESSORY, TYPE_NRTI, TYPE_NNRTI, TYPE_OTHER,
		INSERTION, DELETION, UNUSUAL, AMBIGUOUS, STOPCODON, CUSTOMLIST
	}

	private final T virus;
	private final String propertyName;

	MutationSetFetcher(T virus) {
		this(virus, "mutations");
	}

	/** For fields which a virus adds with a VirusGraphQLExtension */
	public MutationSetFetcher(T virus, String propertyName) {
		this.virus = virus;
		this.propertyName = propertyName;
	}

	@Override
	public DataFetcherResult<MutationSet<T>> get(DataFetchingEnvironment env) {
		Object source = env.getSource();
		@SuppressWarnings("unchecked")
		MutationSet<T> mutations = (MutationSet<T>) PropertyFetcher.getProperty(propertyName, source, env);
		return DataFetcherResult.<MutationSet<T>>newResult()
			.data(filter(mutations, env))
			// tells the fields of a mutation which regions were sequenced
			.localContext(source)
			.build();
	}

	private MutationSet<T> filter(MutationSet<T> mutations, DataFetchingEnvironment env) {
		List<FilterOption> options = env.getArgument("filterOptions");
		for (FilterOption option : options == null ? Collections.<FilterOption>emptyList() : options) {
			mutations = filter(mutations, option, env);
		}

		Collection<String> includeGenes = env.getArgument("includeGenes");
		if (includeGenes != null) {
			mutations = mutations.filterByNoSplit(mut -> includeGenes.contains(mut.getAbstractGene()));
		}
		DrugClass<T> drugClass = virus.getDrugClass(env.getArgument("drugClass"));
		if (drugClass != null) {
			mutations = mutations.filterBy(mut ->
				mut.getDRMDrugClass() == drugClass ||
				mut.getSDRMDrugClass() == drugClass ||
				mut.getTSMDrugClass() == drugClass);
		}
		MutationType<T> mutationType = env.getArgument("mutationType");
		if (mutationType != null) {
			mutations = mutations.filterByNoSplit(mut -> mut.getPrimaryType() == mutationType);
		}
		return mutations;
	}

	private MutationSet<T> filter(MutationSet<T> mutations, FilterOption option, DataFetchingEnvironment env) {
		return switch (option) {
			case APOBEC -> mutations.getApobecMutations();
			case APOBEC_DRM -> mutations.getApobecDRMs();
			case DRM -> mutations.getDRMs();
			case DRP -> mutations.getAtDRPMutations();
			case notDRM -> mutations.subtractsBy(mutations.getDRMs());
			case SEQUENCED_ONLY -> mutations.filterByNoSplit(mut -> !mut.isUnsequenced(
				UnsequencedRegions.getFromSource(env.getLocalContext(), mut.getGene())));
			case PI_DRM -> mutations.getDRMs(virus.getDrugClass("PI"));
			case NRTI_DRM -> mutations.getDRMs(virus.getDrugClass("NRTI"));
			case NNRTI_DRM -> mutations.getDRMs(virus.getDrugClass("NNRTI"));
			case INSTI_DRM -> mutations.getDRMs(virus.getDrugClass("INSTI"));
			case SDRM -> mutations.getSDRMs();
			case notSDRM -> mutations.subtractsBy(mutations.getSDRMs());
			case PI_SDRM -> mutations.getSDRMs(virus.getDrugClass("PI"));
			case NRTI_SDRM -> mutations.getSDRMs(virus.getDrugClass("NRTI"));
			case NNRTI_SDRM -> mutations.getSDRMs(virus.getDrugClass("NNRTI"));
			case INSTI_SDRM -> mutations.getSDRMs(virus.getDrugClass("INSTI"));
			case TSM -> mutations.getTSMs();
			case notTSM -> mutations.subtractsBy(mutations.getTSMs());
			case PI_TSM -> mutations.getTSMs(virus.getDrugClass("PI"));
			case NRTI_TSM -> mutations.getTSMs(virus.getDrugClass("NRTI"));
			case NNRTI_TSM -> mutations.getTSMs(virus.getDrugClass("NNRTI"));
			case INSTI_TSM -> mutations.getTSMs(virus.getDrugClass("INSTI"));
			// TODO: HIV2 support
			case GENE_PR -> mutations.getGeneMutations(virus.getGene("HIV1PR"));
			case GENE_RT -> mutations.getGeneMutations(virus.getGene("HIV1RT"));
			case GENE_IN -> mutations.getGeneMutations(virus.getGene("HIV1IN"));
			case TYPE_MAJOR -> mutations.getByMutType(virus.getMutationType("Major"));
			case TYPE_ACCESSORY -> mutations.getByMutType(virus.getMutationType("Accessory"));
			case TYPE_NRTI -> mutations.getByMutType(virus.getMutationType("NRTI"));
			case TYPE_NNRTI -> mutations.getByMutType(virus.getMutationType("NNRTI"));
			case TYPE_OTHER -> mutations.getByMutType(virus.getMutationType("Other"));
			case INSERTION -> mutations.getInsertions();
			case DELETION -> mutations.getDeletions();
			case UNUSUAL -> mutations.getUnusualMutations();
			case AMBIGUOUS -> mutations.getAmbiguousCodons();
			case STOPCODON -> mutations.getStopCodons();
			case CUSTOMLIST -> mutations.intersectsWith(getCustomList(env));
		};
	}

	private MutationSet<T> getCustomList(DataFetchingEnvironment env) {
		Object source = env.getSource();
		Gene<T> gene = null;
		if (source instanceof WithGene) {
			@SuppressWarnings("unchecked")
			WithGene<T> withGene = (WithGene<T>) source;
			gene = withGene.getGene();
		}
		List<String> customList = env.getArgument("customList");
		return virus.newMutationSet(gene, customList);
	}

	/** Returns all mutations of an analyzed sequence, of analyzed reads, or of a list of mutations */
	@SuppressWarnings("unchecked")
	public static <T extends Virus<T>> MutationSet<T> getMutations(Object source) {
		if (source instanceof AlignedSequence) {
			return ((AlignedSequence<T>) source).getMutations();
		}
		if (source instanceof SequenceReads) {
			return ((SequenceReads<T>) source).getMutations();
		}
		if (source instanceof Triple) {
			return (MutationSet<T>) ((Triple<?, ?, ?>) source).getMiddle();
		}
		throw new UnsupportedOperationException();
	}

}
