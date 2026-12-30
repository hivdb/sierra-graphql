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

import java.util.Collection;
import java.util.Map;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.atomic.AtomicLong;

import graphql.ExecutionInput;
import graphql.ExecutionResult;
import graphql.ExecutionResultImpl;
import graphql.execution.AbortExecutionException;
import graphql.execution.instrumentation.InstrumentationContext;
import graphql.execution.instrumentation.InstrumentationState;
import graphql.execution.instrumentation.SimplePerformantInstrumentation;
import graphql.execution.instrumentation.parameters.InstrumentationCreateStateParameters;
import graphql.execution.instrumentation.parameters.InstrumentationExecutionParameters;
import graphql.execution.instrumentation.parameters.InstrumentationFieldCompleteParameters;
import graphql.schema.GraphQLNamedType;
import graphql.schema.GraphQLTypeUtil;
import graphql.schema.GraphQLUnmodifiedType;

/**
 * Stops an operation when its response becomes too large for the request.
 *
 * `QueryLimitInstrumentation` only checks the query and cannot tell how long
 * the lists and texts of the response will be. This class counts the size
 * while the response is made. The limit is the sum of:
 *
 * - `baseSize`, which is enough for the reference data that clients read;
 * - `sizePerAnalysis` for each sequence, pattern etc. which was analyzed, up
 *   to `maxAnalyses`;
 * - `sizePerRequestCharacter` for each character of the query and variables,
 *   because the report of sequence reads repeats all the reads.
 *
 * All sizes are estimated numbers of characters in the compact JSON format.
 */
public class ResponseLimitInstrumentation extends SimplePerformantInstrumentation {

	// Quotes, colon and comma
	private static final int FIELD_OVERHEAD = 4;
	// Braces and comma
	private static final int OBJECT_OVERHEAD = 3;

	private final long baseSize;
	private final long sizePerAnalysis;
	private final long maxAnalyses;
	private final long sizePerRequestCharacter;

	public ResponseLimitInstrumentation(
		long baseSize, long sizePerAnalysis, long maxAnalyses, long sizePerRequestCharacter
	) {
		this.baseSize = baseSize;
		this.sizePerAnalysis = sizePerAnalysis;
		this.maxAnalyses = maxAnalyses;
		this.sizePerRequestCharacter = sizePerRequestCharacter;
	}

	private class ResponseSize implements InstrumentationState {

		private final long requestSize;
		private final AtomicLong size = new AtomicLong();
		private final AtomicLong numAnalyses = new AtomicLong();

		private ResponseSize(long requestSize) {
			this.requestSize = requestSize;
		}

		private long getLimit() {
			return baseSize +
				sizePerAnalysis * Math.min(numAnalyses.get(), maxAnalyses) +
				sizePerRequestCharacter * requestSize;
		}

		private boolean isTooLarge() {
			return size.get() > getLimit();
		}
	}

	@Override
	public InstrumentationState createState(InstrumentationCreateStateParameters parameters) {
		ExecutionInput input = parameters.getExecutionInput();
		return new ResponseSize(input.getQuery().length() + getSize(input.getRawVariables().toMap()));
	}

	@Override
	public InstrumentationContext<Object> beginFieldCompletion(
		InstrumentationFieldCompleteParameters parameters,
		InstrumentationState state
	) {
		ResponseSize response = (ResponseSize) state;
		Object value = parameters.getFetchedObject();
		GraphQLUnmodifiedType type = GraphQLTypeUtil.unwrapAll(parameters.getField().getType());
		boolean isLeaf = GraphQLTypeUtil.isLeaf(type);
		if (isAnalysis(parameters, type)) {
			response.numAnalyses.addAndGet(countObjects(value));
		}
		response.size.addAndGet(
			parameters.getExecutionStepInfo().getResultKey().length() + FIELD_OVERHEAD +
			(isLeaf ? getSize(value) : OBJECT_OVERHEAD * countObjects(value)));
		if (response.isTooLarge()) {
			// An exception would only remove this field; the other fields
			// would still be added to the response
			parameters.getExecutionContext().getExecutionInput().cancel();
		}
		return super.beginFieldCompletion(parameters, state);
	}

	@Override
	public CompletableFuture<ExecutionResult> instrumentExecutionResult(
		ExecutionResult result,
		InstrumentationExecutionParameters parameters,
		InstrumentationState state
	) {
		ResponseSize response = (ResponseSize) state;
		if (response.isTooLarge()) {
			result = new ExecutionResultImpl(new AbortExecutionException(String.format(
				"The response is too large for this request (limit: %d characters). " +
				"Please select fewer fields.", response.getLimit())));
		}
		return CompletableFuture.completedFuture(result);
	}

	/** Only the fields which clients call to analyze their input, not the fields inside of an analysis */
	private static boolean isAnalysis(InstrumentationFieldCompleteParameters parameters, GraphQLNamedType type) {
		String parentName = parameters.getExecutionStepInfo().getObjectType().getName();
		return (parentName.equals("Root") || parentName.equals("Viewer")) && type.getName().endsWith("Analysis");
	}

	private static long countObjects(Object value) {
		if (value instanceof Collection) {
			return ((Collection<?>) value).size();
		}
		return value == null ? 0 : 1;
	}

	private static long getSize(Object value) {
		long size = 0;
		if (value instanceof Map) {
			for (Map.Entry<?, ?> entry : ((Map<?, ?>) value).entrySet()) {
				size += getSize(entry.getKey()) + FIELD_OVERHEAD + getSize(entry.getValue());
			}
		}
		else if (value instanceof Collection) {
			for (Object item : (Collection<?>) value) {
				size += FIELD_OVERHEAD + getSize(item);
			}
		}
		else {
			size = String.valueOf(value).length();
		}
		return size;
	}

}
