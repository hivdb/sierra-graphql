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

import java.lang.reflect.InvocationTargetException;
import java.util.ArrayList;
import java.util.Set;

import graphql.schema.DataFetcher;
import graphql.schema.DataFetchingEnvironment;
import graphql.schema.PropertyDataFetcherHelper;

/**
 * The default way to get a field: from a getter, a map entry, or else from a
 * method with just the name of the field, such as `text()`.
 *
 * Doesn't extend PropertyDataFetcher: since version 20, graphql-java calls
 * another method of that class, which would bypass `get` below.
 */
public class PropertyFetcher<T> implements DataFetcher<T> {

	private final String propertyName;

	public PropertyFetcher(String propertyName) {
		this.propertyName = propertyName;
	}

	@SuppressWarnings("unchecked")
	@Override
	public T get(DataFetchingEnvironment env) {
		Object source = env.getSource();
		if (source == null) {
			return null;
		}
		Object result = getProperty(propertyName, source, env);
		if (result instanceof Set) {
			result = new ArrayList<>((Set<?>) result);
		}
		return (T) result;
	}

	static Object getProperty(String propertyName, Object source, DataFetchingEnvironment env) {
		Object result = PropertyDataFetcherHelper.getPropertyValue(
			propertyName, source, env.getFieldType(), () -> env);
		if (result != null) {
			return result;
		}
		try {
			return source.getClass().getMethod(propertyName).invoke(source);
		} catch (NoSuchMethodException e) {
			return propertyName.equals("text") ? source.toString() : null;
		} catch (IllegalAccessException | InvocationTargetException e) {
			throw new RuntimeException(e);
		}
	}

}
