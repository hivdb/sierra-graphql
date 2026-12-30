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

import java.io.IOException;
import java.io.InputStream;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Properties;
import java.util.concurrent.atomic.AtomicInteger;

import edu.stanford.hivdb.graphql.Exceptions.NumSequencesLimitExceededException;
import edu.stanford.hivdb.graphql.Exceptions.SequenceSizeLimitExceededException;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.sequences.Aligner;
import edu.stanford.hivdb.sequences.Sequence;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.DataFetchingEnvironment;
import graphql.schema.idl.RuntimeWiring;

/** The entry points of a query */
class RootFetchers {

	private static final int MAXIMUM_SEQUENCE_SIZE = 100000;
	private static final String NUM_SEQUENCES_KEY = RootFetchers.class.getName() + ".numSequences";

	private RootFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus, int maximumSequences) {
		for (String typeName : List.of("Root", "Viewer")) {
			wiring.type(newTypeWiring(typeName)
				.dataFetcher("currentVersion", env -> virus.getDefaultDrugResistAlgorithm())
				.dataFetcher("currentProgramVersion", env -> getProgramVersion())
				.dataFetcher("sequenceAnalysis", env -> alignSequences(virus, env, maximumSequences))
				.dataFetcher("sequenceReadsAnalysis", RootFetchers::<T>getSequenceReads)
				.dataFetcher("mutationsAnalysis", env ->
					MutationsAnalysisFetchers.newSource(virus, env.getArgument("mutations"), null))
				.dataFetcher("patternAnalysis", env ->
					MutationsAnalysisFetchers.newSources(virus, env.getArgument("patterns"), env.getArgument("patternNames")))
				.dataFetcher("genes", env -> getGenes(virus, env.getArgument("names")))
				.dataFetcher("mutationPrevalenceSubtypes", env -> virus.getStrains().stream()
					.flatMap(strain -> virus.getMainSubtypes(strain).stream())
					.toList()));
		}
		wiring.type(newTypeWiring("Root")
			.dataFetcher("viewer", env -> Collections.emptyMap()));
	}

	private static Map<String, String> getProgramVersion() throws IOException {
		Properties properties = new Properties();
		try (InputStream stream = Thread.currentThread().getContextClassLoader().getResourceAsStream("version.properties")) {
			properties.load(stream);
		}
		Map<String, String> result = new HashMap<>();
		result.put("text", properties.getProperty("version"));
		result.put("publishDate", properties.getProperty("versionDate"));
		return result;
	}

	private static <T extends Virus<T>> List<AlignedSequence<T>> alignSequences(
		T virus, DataFetchingEnvironment env, int maximumSequences
	) {
		List<Map<String, String>> inputs = env.getArgument("sequences");
		int numSequences = countSequences(env, inputs.size());
		if (numSequences > maximumSequences) {
			throw new NumSequencesLimitExceededException(String.format(
				"Too many sequences submitted in one request. (%d > %d)",
				numSequences, maximumSequences));
		}
		List<Sequence> sequences = inputs.stream()
			.filter(input -> input != null && input.get("header") != null && input.get("sequence") != null)
			.map(input -> new Sequence(input.get("header"), input.get("sequence")))
			.toList();
		for (Sequence sequence : sequences) {
			if (sequence.getLength() > MAXIMUM_SEQUENCE_SIZE) {
				throw new SequenceSizeLimitExceededException(String.format(
					"The length of sequence '%s' exceeded the maximum limitation. (%d > %d)",
					sequence.getHeader(), sequence.getLength(), MAXIMUM_SEQUENCE_SIZE));
			}
		}
		return Aligner.getInstance(virus).parallelAlign(sequences);
	}

	/**
	 * Adds the sequences of this field to those of the other `sequenceAnalysis`
	 * fields in the same request, so that aliases don't multiply the limit.
	 */
	private static int countSequences(DataFetchingEnvironment env, int numSequences) {
		AtomicInteger total = env.getGraphQlContext()
			.computeIfAbsent(NUM_SEQUENCES_KEY, key -> new AtomicInteger());
		return total.addAndGet(numSequences);
	}

	private static <T extends Virus<T>> List<SequenceReads<T>> getSequenceReads(DataFetchingEnvironment env) {
		List<Map<String, Object>> inputs = env.getArgument("sequenceReads");
		return inputs.stream()
			.map(input -> SequenceReadsInput.<T>toSequenceReads(input))
			.toList();
	}

	private static <T extends Virus<T>> List<Gene<T>> getGenes(T virus, Collection<String> names) {
		if (names == null || names.isEmpty()) {
			return virus.getStrains().stream()
				.flatMap(strain -> strain.getGenes().stream())
				.toList();
		}
		return names.stream()
			.map(name -> {
				try {
					return virus.getGene(name);
				}
				catch (IllegalArgumentException e) {
					return virus.getMainStrain().getGene(name);
				}
			})
			.toList();
	}

}
