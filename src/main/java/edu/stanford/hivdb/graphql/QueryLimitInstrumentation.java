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
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import graphql.ExecutionResult;
import graphql.execution.AbortExecutionException;
import graphql.execution.ExecutionContext;
import graphql.execution.instrumentation.InstrumentationContext;
import graphql.execution.instrumentation.InstrumentationState;
import graphql.execution.instrumentation.SimplePerformantInstrumentation;
import graphql.execution.instrumentation.parameters.InstrumentationExecuteOperationParameters;
import graphql.execution.instrumentation.parameters.InstrumentationValidationParameters;
import graphql.introspection.Introspection;
import graphql.language.Document;
import graphql.language.Field;
import graphql.language.FragmentDefinition;
import graphql.language.FragmentSpread;
import graphql.language.InlineFragment;
import graphql.language.OperationDefinition;
import graphql.language.Selection;
import graphql.language.SelectionSet;
import graphql.language.TypeName;
import graphql.schema.GraphQLCompositeType;
import graphql.schema.GraphQLFieldDefinition;
import graphql.schema.GraphQLList;
import graphql.schema.GraphQLNonNull;
import graphql.schema.GraphQLSchema;
import graphql.schema.GraphQLType;
import graphql.validation.ValidationError;

/**
 * Rejects operations whose response could be far larger than the request,
 * before any data fetcher runs.
 *
 * Three rules are applied:
 *
 * 1. The number of selected fields, counted after fragments are expanded, is
 *    limited. This stops the same list from being repeated through aliases or
 *    nested fragments. It runs before the standard validation, because that
 *    validation also expands the fragments and has no limit by itself.
 *
 * 2. A list of objects cannot be selected on a type which was already
 *    traversed by an outer field. The schema has cyclic references, such as
 *    `DrugClass.drugs` and `Drug.drugClass`; every trip around a cycle
 *    multiplies the response size but only returns data that the outer
 *    selection already has. Selecting other fields of the repeated type,
 *    e.g. `drugs { drugClass { name } }`, is still allowed.
 *
 * 3. The number of analyses, such as `sequenceAnalysis`, is limited. Each of
 *    them aligns or scores its own input, so repeating them through aliases
 *    makes one small request as expensive as many. The input of one analysis
 *    can be a list, clients don't need more than one for the same query.
 */
public class QueryLimitInstrumentation extends SimplePerformantInstrumentation {

	private static final Set<String> ANALYSIS_FIELDS = Set.of(
		"sequenceAnalysis", "sequenceReadsAnalysis", "mutationsAnalysis", "patternAnalysis");

	private final int maxFields;
	private final int maxAnalyses;

	public QueryLimitInstrumentation(int maxFields, int maxAnalyses) {
		this.maxFields = maxFields;
		this.maxAnalyses = maxAnalyses;
	}

	@Override
	public InstrumentationContext<List<ValidationError>> beginValidation(
		InstrumentationValidationParameters parameters,
		InstrumentationState state
	) {
		new FieldCounter(parameters.getDocument()).count();
		return super.beginValidation(parameters, state);
	}

	@Override
	public InstrumentationContext<ExecutionResult> beginExecuteOperation(
		InstrumentationExecuteOperationParameters parameters,
		InstrumentationState state
	) {
		ExecutionContext context = parameters.getExecutionContext();
		new AnalysisCounter(context.getFragmentsByName())
			.count(context.getOperationDefinition().getSelectionSet());
		new CycleChecker(context.getGraphQLSchema(), context.getFragmentsByName())
			.check(
				context.getOperationDefinition().getSelectionSet(),
				// Sierra doesn't have mutations nor subscriptions
				context.getGraphQLSchema().getQueryType(),
				Collections.emptySet()
			);
		return super.beginExecuteOperation(parameters, state);
	}

	/**
	 * The document is not validated yet: fragments can be missing (skipped
	 * here, reported by the standard validation) or recursive (stopped by the
	 * limit).
	 */
	private class FieldCounter {

		private final Document document;
		private final Map<String, FragmentDefinition> fragments = new HashMap<>();
		private int numFields = 0;

		private FieldCounter(Document document) {
			this.document = document;
			for (FragmentDefinition fragment : document.getDefinitionsOfType(FragmentDefinition.class)) {
				fragments.put(fragment.getName(), fragment);
			}
		}

		private void count() {
			for (OperationDefinition operation : document.getDefinitionsOfType(OperationDefinition.class)) {
				count(operation.getSelectionSet());
			}
			// Fragments which are not used by any operation are validated too
			for (FragmentDefinition fragment : fragments.values()) {
				numFields = 0;
				count(fragment.getSelectionSet());
			}
		}

		private void count(SelectionSet selectionSet) {
			if (selectionSet == null) {
				return;
			}
			for (Selection<?> selection : selectionSet.getSelections()) {
				// Fragments count too, otherwise nested fragments without
				// fields can be expanded without a limit
				numFields ++;
				if (numFields > maxFields) {
					throw new AbortExecutionException(String.format(
						"Too many fields selected in one request (limit: %d).", maxFields));
				}
				if (selection instanceof Field) {
					count(((Field) selection).getSelectionSet());
				}
				else if (selection instanceof InlineFragment) {
					count(((InlineFragment) selection).getSelectionSet());
				}
				else if (selection instanceof FragmentSpread) {
					FragmentDefinition fragment = fragments.get(((FragmentSpread) selection).getName());
					if (fragment != null) {
						count(fragment.getSelectionSet());
					}
				}
			}
		}
	}

	/**
	 * Counts the analyses of the operation which is going to be executed. They
	 * are only available at the top level: in `Root`, or in its field `viewer`.
	 */
	private class AnalysisCounter {

		private final Map<String, FragmentDefinition> fragments;
		private int numAnalyses = 0;

		private AnalysisCounter(Map<String, FragmentDefinition> fragments) {
			this.fragments = fragments;
		}

		private void count(SelectionSet selectionSet) {
			for (Selection<?> selection : selectionSet.getSelections()) {
				if (selection instanceof Field) {
					countField((Field) selection);
				}
				else if (selection instanceof InlineFragment) {
					count(((InlineFragment) selection).getSelectionSet());
				}
				else if (selection instanceof FragmentSpread) {
					count(fragments.get(((FragmentSpread) selection).getName()).getSelectionSet());
				}
			}
		}

		private void countField(Field field) {
			if (field.getName().equals("viewer")) {
				count(field.getSelectionSet());
			}
			else if (ANALYSIS_FIELDS.contains(field.getName())) {
				numAnalyses ++;
				if (numAnalyses > maxAnalyses) {
					throw new AbortExecutionException(String.format(
						"Too many analyses in one request (limit: %d). " +
						"Submit the inputs as one list or in separate requests.", maxAnalyses));
				}
			}
		}
	}

	private static class CycleChecker {

		private final GraphQLSchema schema;
		private final Map<String, FragmentDefinition> fragments;

		private CycleChecker(GraphQLSchema schema, Map<String, FragmentDefinition> fragments) {
			this.schema = schema;
			this.fragments = fragments;
		}

		/**
		 * The operation has passed the standard validation at this point, so
		 * all fields and fragments exist and fragments are not recursive.
		 *
		 * @param selectionSet Selections to be checked
		 * @param parentType   Type the selections are applied to
		 * @param outerTypes   Names of types traversed by the outer fields
		 */
		private void check(SelectionSet selectionSet, GraphQLCompositeType parentType, Set<String> outerTypes) {
			for (Selection<?> selection : selectionSet.getSelections()) {
				if (selection instanceof Field) {
					checkField((Field) selection, parentType, outerTypes);
				}
				else if (selection instanceof InlineFragment) {
					InlineFragment fragment = (InlineFragment) selection;
					check(
						fragment.getSelectionSet(),
						narrowType(parentType, fragment.getTypeCondition()),
						outerTypes);
				}
				else if (selection instanceof FragmentSpread) {
					FragmentDefinition fragment = fragments.get(((FragmentSpread) selection).getName());
					check(
						fragment.getSelectionSet(),
						narrowType(parentType, fragment.getTypeCondition()),
						outerTypes);
				}
			}
		}

		private void checkField(Field field, GraphQLCompositeType parentType, Set<String> outerTypes) {
			if (field.getSelectionSet() == null) {
				return;
			}
			GraphQLFieldDefinition fieldDef = Introspection.getFieldDef(schema, parentType, field.getName());
			GraphQLType fieldType = fieldDef.getType();
			boolean isList = false;
			while (fieldType instanceof GraphQLList || fieldType instanceof GraphQLNonNull) {
				if (fieldType instanceof GraphQLList) {
					isList = true;
					fieldType = ((GraphQLList) fieldType).getWrappedType();
				}
				else {
					fieldType = ((GraphQLNonNull) fieldType).getWrappedType();
				}
			}
			String parentName = parentType.getName();
			if (isList && outerTypes.contains(parentName)) {
				throw new AbortExecutionException(String.format(
					"Cyclic selection is not allowed: list field '%s' is selected on type '%s', " +
					"which was already traversed by an outer field.",
					field.getName(), parentName));
			}
			Set<String> innerOuterTypes = new HashSet<>(outerTypes);
			innerOuterTypes.add(parentName);
			check(field.getSelectionSet(), (GraphQLCompositeType) fieldType, innerOuterTypes);
		}

		private GraphQLCompositeType narrowType(GraphQLCompositeType parentType, TypeName typeCondition) {
			if (typeCondition == null) {
				return parentType;
			}
			return (GraphQLCompositeType) schema.getType(typeCondition.getName());
		}
	}

}
