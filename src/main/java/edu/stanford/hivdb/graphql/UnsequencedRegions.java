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

import edu.stanford.hivdb.seqreads.GeneSequenceReads;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.sequences.AlignedGeneSeq;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.sequences.GeneRegions;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;

/** Finds the unsequenced regions of a gene in the source of a field. */
public class UnsequencedRegions {

	private UnsequencedRegions() {}

	/** Returns null when the source, such as a list of mutations, doesn't tell what was sequenced */
	@SuppressWarnings("unchecked")
	public static <T extends Virus<T>> GeneRegions<T> getFromSource(Object source, Gene<T> gene) {
		if (source instanceof AlignedSequence) {
			source = ((AlignedSequence<T>) source).getAlignedGeneSequence(gene);
		}
		else if (source instanceof SequenceReads) {
			source = ((SequenceReads<T>) source).getGeneSequenceReads(gene);
		}

		if (source instanceof AlignedGeneSeq) {
			return ((AlignedGeneSeq<T>) source).getUnsequencedRegions();
		}
		if (source instanceof GeneSequenceReads) {
			return ((GeneSequenceReads<T>) source).getUnsequencedRegions();
		}
		if (source instanceof GeneRegions) {
			return (GeneRegions<T>) source;
		}
		return null;
	}

}
