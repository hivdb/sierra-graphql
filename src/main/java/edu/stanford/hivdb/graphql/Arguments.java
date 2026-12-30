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
import java.util.LinkedHashSet;
import java.util.Set;

import graphql.schema.DataFetchingEnvironment;

/** Reads arguments which several fields have */
class Arguments {

	private Arguments() {}

	static Set<String> getIncludeGenes(DataFetchingEnvironment env) {
		Collection<String> includeGenes = env.getArgument("includeGenes");
		return new LinkedHashSet<>(includeGenes);
	}

	/** For numbers which are optional and have no default value in the schema */
	static double getNumber(DataFetchingEnvironment env, String name, double defaultValue) {
		Double value = env.getArgument(name);
		return value == null ? defaultValue : value;
	}

}
