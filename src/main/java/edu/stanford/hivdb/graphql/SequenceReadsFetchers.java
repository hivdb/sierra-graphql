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

import java.util.List;

import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;

import edu.stanford.hivdb.graphql.Exceptions.HistogramBinsLimitExceededException;
import edu.stanford.hivdb.mutations.PositionCodonReads;
import edu.stanford.hivdb.seqreads.GeneSequenceReads;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.seqreads.SequenceReadsHistogram;
import edu.stanford.hivdb.seqreads.SequenceReadsHistogram.AggregationOption;
import edu.stanford.hivdb.seqreads.SequenceReadsHistogram.WithSequenceReadsHistogram;
import edu.stanford.hivdb.seqreads.SequenceReadsHistogramByCodonReads;
import edu.stanford.hivdb.seqreads.SequenceReadsHistogramByCodonReads.WithSequenceReadsHistogramByCodonReads;
import edu.stanford.hivdb.utilities.Json;
import edu.stanford.hivdb.viruses.Virus;
import graphql.schema.DataFetchingEnvironment;
import graphql.schema.idl.NaturalEnumValuesProvider;
import graphql.schema.idl.RuntimeWiring;

/** Analysis of deep sequencing reads */
class SequenceReadsFetchers {

	private static final int MAXIMUM_HISTOGRAM_BINS = 200;

	private SequenceReadsFetchers() {}

	static <T extends Virus<T>> void addTo(RuntimeWiring.Builder wiring, T virus) {
		wiring
			.type(newTypeWiring("EnumSequenceReadsHistogramAggregatesOption")
				.enumValues(new NaturalEnumValuesProvider<>(AggregationOption.class)))
			.type(newTypeWiring("SequenceReadsAnalysis")
				.dataFetcher("subtypes", env -> SequenceAnalysisFetchers.getFirstSubtypes(
					env.<SequenceReads<T>>getSource().getSubtypeResult(), env.getArgument("first")))
				.dataFetcher("validationResults", env ->
					env.<SequenceReads<T>>getSource().getValidationResults(Arguments.getIncludeGenes(env)))
				.dataFetcher("allGeneSequenceReads", env ->
					env.<SequenceReads<T>>getSource().getAllGeneSequenceReads(Arguments.getIncludeGenes(env)))
				.dataFetcher("codonReadsCoverage", env ->
					env.<SequenceReads<T>>getSource().getCodonReadsCoverage(Arguments.getIncludeGenes(env)))
				.dataFetcher("internalJsonCodonReadsCoverage", env -> Json.dumpsUgly(
					env.<SequenceReads<T>>getSource().getCodonReadsCoverage(Arguments.getIncludeGenes(env)).stream()
						.map(coverage -> coverage.extMap())
						.toList()))
				.dataFetcher("histogram", SequenceReadsFetchers::getHistogram)
				.dataFetcher("histogramByCodonReads", SequenceReadsFetchers::getHistogramByCodonReads)
				.dataFetcher("mutations", new MutationSetFetcher<>(virus))
				.dataFetcher("mutationPrevalences", env -> MutationFetchers.getPrevalences(
					env.<SequenceReads<T>>getSource().getMutations(), Arguments.getIncludeGenes(env))))
			.type(newTypeWiring("GeneSequenceReads")
				.dataFetcher("internalJsonAllPositionCodonReads", env -> Json.dumpsUgly(
					env.<GeneSequenceReads<T>>getSource().getAllPositionCodonReads().stream()
						.map(reads -> reads.extMap(
							env.<Boolean>getArgument("mutationOnly"),
							Arguments.getNumber(env, "maxProportion", 1.),
							Arguments.getNumber(env, "minProportion", 0.)))
						.toList()))
				.dataFetcher("histogram", SequenceReadsFetchers::getHistogram)
				.dataFetcher("mutations", new MutationSetFetcher<>(virus)))
			.type(newTypeWiring("PositionCodonReads")
				.dataFetcher("codonReads", env -> env.<PositionCodonReads<T>>getSource().getCodonReads(
					env.<Boolean>getArgument("mutationOnly"),
					Arguments.getNumber(env, "maxProportion", 1.),
					Arguments.getNumber(env, "minProportion", 0.))))
			.type(newTypeWiring("OneCodonReads")
				.dataFetcher("aaPercent", new PropertyFetcher<>("getAAPercent")))
			.type(newTypeWiring("SequenceReadsHistogram")
				.dataFetcher("usualSitesBy", env -> env.<SequenceReadsHistogram<T>>getSource()
					.getUsualSites(env.getArgument("treatment"), env.getArgument("subtype"))))
			.type(newTypeWiring("DescriptiveStatistics")
				.dataFetcher("percentile", SequenceReadsFetchers::getPercentile));
	}

	private static SequenceReadsHistogram<?> getHistogram(DataFetchingEnvironment env) {
		WithSequenceReadsHistogram<?> reads = env.getSource();
		double lowerLimit = env.getArgument("pcntLowerLimit");
		double upperLimit = env.getArgument("pcntUpperLimit");
		boolean cumulative = env.getArgument("cumulative");
		AggregationOption aggregatesBy = env.getArgument("aggregatesBy");
		Integer numBins = env.getArgument("numBins");
		if (numBins != null) {
			checkNumBins(numBins);
			return reads.getHistogram(lowerLimit, upperLimit, numBins, cumulative, aggregatesBy);
		}
		List<Double> binTicks = env.getArgument("binTicks");
		checkNumBins(binTicks.size());
		return reads.getHistogram(
			lowerLimit, upperLimit, binTicks.toArray(Double[]::new), cumulative, aggregatesBy);
	}

	private static SequenceReadsHistogramByCodonReads<?> getHistogramByCodonReads(DataFetchingEnvironment env) {
		WithSequenceReadsHistogramByCodonReads<?> reads = env.getSource();
		List<Long> cutoffs = env.getArgument("codonReadsCutoffs");
		checkNumBins(cutoffs.size());
		return reads.getHistogramByCodonReads(cutoffs.toArray(Long[]::new), env.getArgument("aggregatesBy"));
	}

	/**
	 * The bin number decides both the response size and the counting time, so
	 * it must be checked before the histogram is created.
	 */
	private static void checkNumBins(int numBins) {
		if (numBins < 0 || numBins > MAXIMUM_HISTOGRAM_BINS) {
			throw new HistogramBinsLimitExceededException(String.format(
				"Number of histogram bins must be between 0 and %d, but %d requested.",
				MAXIMUM_HISTOGRAM_BINS, numBins));
		}
	}

	/** Returns null if there are no values */
	private static Double getPercentile(DataFetchingEnvironment env) {
		DescriptiveStatistics statistics = env.getSource();
		double result = statistics.getPercentile(env.<Double>getArgument("p"));
		return Double.isNaN(result) ? null : result;
	}

}
