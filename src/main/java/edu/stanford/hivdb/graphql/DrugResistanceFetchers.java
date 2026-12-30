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
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.function.BiFunction;
import java.util.function.Function;
import java.util.stream.Collectors;

import edu.stanford.hivdb.drugresistance.GeneDR;
import edu.stanford.hivdb.drugresistance.algorithm.ASIDrugSusc;
import edu.stanford.hivdb.drugresistance.algorithm.AlgorithmComparison;
import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm;
import edu.stanford.hivdb.drugresistance.algorithm.SIREnum;
import edu.stanford.hivdb.drugs.Drug;
import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.mutations.MutationType;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.DataFetcher;
import graphql.schema.DataFetchingEnvironment;
import graphql.schema.idl.NaturalEnumValuesProvider;
import graphql.schema.idl.RuntimeWiring;

/** Drug resistance and the comparison of algorithms; only for viruses with an algorithm */
class DrugResistanceFetchers {

	private DrugResistanceFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus) {
		Map<String, String> algorithms = virus.getDrugResistAlgorithms().stream()
			.collect(Collectors.toMap(DrugResistanceAlgorithm::getEnumCompatName, DrugResistanceAlgorithm::getName));
		wiring
			.type(newTypeWiring("ASIAlgorithm").enumValues(algorithms::get))
			.type(newTypeWiring("SIR").enumValues(new NaturalEnumValuesProvider<>(SIREnum.class)))
			.type(newTypeWiring("DrugResistance")
				.dataFetcher("drugScores", env -> getDrugScores(virus, env))
				.dataFetcher("mutationsByTypes", env -> getMutationsByTypes(env.<GeneDR<T>>getSource()))
				.dataFetcher("commentsByTypes", env -> getCommentsByTypes(env.<GeneDR<T>>getSource())))

			.type(newTypeWiring("SequenceAnalysis")
				.dataFetcher("drugResistance", drugResistance(virus, (env, algorithm) -> {
					AlignedSequence<T> sequence = env.getSource();
					return GeneDR.newFromAlignedGeneSeqs(
						sequence.getAlignedGeneSequences(Arguments.getIncludeGenes(env)), algorithm).values();
				}))
				.dataFetcher("algorithmComparison", algorithmComparison(virus, env -> {
					AlignedSequence<T> sequence = env.getSource();
					return sequence.getSequencedMutations();
				})))

			.type(newTypeWiring("SequenceReadsAnalysis")
				.dataFetcher("drugResistance", drugResistance(virus, (env, algorithm) -> {
					SequenceReads<T> reads = env.getSource();
					return GeneDR.newFromGeneSequenceReads(
						reads.getAllGeneSequenceReads(Arguments.getIncludeGenes(env)), algorithm).values();
				}))
				.dataFetcher("algorithmComparison", algorithmComparison(virus, env ->
					MutationSetFetcher.getMutations(env.getSource()))))

			.type(newTypeWiring("MutationsAnalysis")
				.dataFetcher("drugResistance", drugResistance(virus, (env, algorithm) ->
					MutationsAnalysisFetchers.<T>getMutationsByGene(env).entrySet().stream()
						.map(entry -> new GeneDR<>(entry.getKey(), entry.getValue(), algorithm))
						.toList()))
				.dataFetcher("algorithmComparison", algorithmComparison(virus, env ->
					MutationSetFetcher.getMutations(env.getSource()))));
	}

	private static <T extends Virus<T>> DataFetcher<List<GeneDR<T>>> drugResistance(
		T virus, BiFunction<DataFetchingEnvironment, DrugResistanceAlgorithm<T>, Collection<GeneDR<T>>> function
	) {
		return env -> {
			DrugResistanceAlgorithm<T> algorithm = virus.getDrugResistAlgorithm(env.<String>getArgument("algorithm"));
			Collection<String> includeGenes = Arguments.getIncludeGenes(env);
			return function.apply(env, algorithm).stream()
				.filter(geneDR -> includeGenes.contains(geneDR.getAbstractGene()))
				.toList();
		};
	}

	private static <T extends Virus<T>> List<Map<String, Object>> getDrugScores(T virus, DataFetchingEnvironment env) {
		GeneDR<T> geneDR = env.getSource();
		// the values of this enum are names, not objects
		DrugClass<T> onlyClass = virus.getDrugClass(env.getArgument("drugClass"));
		Collection<DrugClass<T>> drugClasses = onlyClass == null ?
			geneDR.getGene().getDrugClasses() : List.of(onlyClass);
		List<Map<String, Object>> results = new ArrayList<>();
		for (DrugClass<T> drugClass : drugClasses) {
			for (Drug<T> drug : drugClass.getDrugs()) {
				results.add(getDrugScore(geneDR, drugClass, drug));
			}
		}
		return results;
	}

	private static <T extends Virus<T>> Map<String, Object> getDrugScore(
		GeneDR<T> geneDR, DrugClass<T> drugClass, Drug<T> drug
	) {
		ASIDrugSusc<T> drugSusc = geneDR.getDrugSusc(drug);
		Map<String, Object> result = new HashMap<>();
		result.put("drug", drug);
		result.put("drugClass", drugClass);
		if (drugSusc == null) {
			result.put("SIR", SIREnum.U);
			result.put("score", .0);
			result.put("level", 0);
			result.put("text", "Undetermined");
			result.put("partialScores", Collections.emptyList());
		}
		else {
			result.put("SIR", drugSusc.getSIR());
			result.put("score", drugSusc.getScore());
			result.put("level", drugSusc.getLevel());
			result.put("text", drugSusc.getLevelText());
			result.put("partialScores", drugSusc.getParialScorePairs().stream()
				.map(pair -> {
					Map<String, Object> partialScore = new HashMap<>();
					partialScore.put("mutations", pair.getLeft());
					partialScore.put("score", pair.getRight());
					return partialScore;
				})
				.toList());
		}
		return result;
	}

	private static <T extends Virus<T>> List<Map<String, Object>> getMutationsByTypes(GeneDR<T> geneDR) {
		Gene<T> gene = geneDR.getGene();
		List<Map<String, Object>> results = new ArrayList<>();
		for (DrugClass<T> drugClass : gene.getDrugClasses()) {
			for (MutationType<T> type : drugClass.getMutationTypes()) {
				if (!type.isOther()) {
					results.add(newMutationsByType(geneDR, drugClass, type));
				}
			}
		}
		results.add(newMutationsByType(geneDR, null, gene.getOtherMutationType()));
		return results;
	}

	private static <T extends Virus<T>> Map<String, Object> newMutationsByType(
		GeneDR<T> geneDR, DrugClass<T> drugClass, MutationType<T> type
	) {
		Map<String, Object> result = new HashMap<>();
		result.put("mutationType", type);
		result.put("drugClass", drugClass);
		result.put("mutations", geneDR.getMutations(type));
		return result;
	}

	private static <T extends Virus<T>> List<Map<String, Object>> getCommentsByTypes(GeneDR<T> geneDR) {
		return geneDR.groupCommentsByTypes().entrySet().stream()
			.map(entry -> Map.<String, Object>of(
				"commentType", entry.getKey(),
				"mutationType", entry.getKey(),
				"comments", entry.getValue()))
			.toList();
	}

	private static <T extends Virus<T>> DataFetcher<List<Map<String, Object>>> algorithmComparison(
		T virus, Function<DataFetchingEnvironment, MutationSet<T>> getMutations
	) {
		return env -> {
			List<DrugResistanceAlgorithm<T>> algorithms = getAlgorithms(virus, env);
			if (algorithms.isEmpty()) {
				return Collections.emptyList();
			}
			return new AlgorithmComparison<>(getMutations.apply(env), algorithms)
				.getComparisonResults().stream()
				.collect(Collectors.groupingBy(score -> score.getDrug().getDrugClass()))
				.entrySet().stream()
				.map(entry -> Map.<String, Object>of("drugClass", entry.getKey(), "drugScores", entry.getValue()))
				.toList();
		};
	}

	private static <T extends Virus<T>> List<DrugResistanceAlgorithm<T>> getAlgorithms(T virus, DataFetchingEnvironment env) {
		List<DrugResistanceAlgorithm<T>> algorithms = new ArrayList<>();
		List<String> names = env.getArgument("algorithms");
		if (names != null) {
			algorithms.addAll(virus.getDrugResistAlgorithms(names.stream().filter(Objects::nonNull).toList()));
		}
		List<Map<String, String>> customAlgorithms = env.getArgument("customAlgorithms");
		if (customAlgorithms != null) {
			// of two with the same name, the last one is used
			Map<String, String> xmlByName = new LinkedHashMap<>();
			customAlgorithms.stream().filter(Objects::nonNull)
				.forEach(algorithm -> xmlByName.put(algorithm.get("name"), algorithm.get("xml")));
			xmlByName.forEach((name, xml) -> algorithms.add(new DrugResistanceAlgorithm<>(name, virus, xml)));
		}
		return algorithms;
	}

}
