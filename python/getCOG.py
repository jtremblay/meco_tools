#!/usr/bin/env python3

"""Takes the parsed rpsblast output of genes against the COG database and a gene abundance
table (genes x samples), and writes a COG abundance table: for each COG, the sum of the
abundances of its genes.

The abundance table is read one line at a time: only the gene to COG assignment and one row of
sums per COG are kept in memory, whatever the number of samples.

A gene listed under several COGs counts for the first of them, in the order in which COGs first
appear in the rpsblast table, and COGs are written in that order. Sums use the compensated
summation of Python's sum() (Python 3.12 and later), so the values are those of the previous
version of this script, which kept the row of every annotated gene in memory.
Julien Tremblay - jtremblay514@gmail.com
"""

import argparse
import csv
import re
import sys

import numpy as np


def sum_by_annotation(annotation_rows, abundance, first_column, out):
    """Writes the abundance table of `abundance` (an open genes x samples table) summed by
    annotation. annotation_rows yields (annotation, gene_id) in the order of the annotation file.
    """
    order = {}      # annotation -> index, in order of first appearance
    owner = {}      # gene_id -> index of the first annotation listing it
    for annotation, gene_id in annotation_rows:
        index = order.setdefault(annotation, len(order))
        previous = owner.get(gene_id)
        if previous is None or index < previous:
            owner[gene_id] = index
    sys.stderr.write("Completed hashing the annotation table: {0} annotations, {1} genes\n".format(len(order), len(owner)))

    header = abundance.readline().rstrip("\n").split("\t")
    header[0] = first_column
    n_samples = len(header) - 1
    sums = np.zeros((len(order), n_samples))
    compensations = np.zeros((len(order), n_samples))
    found = np.zeros(len(order), dtype=bool)

    for line_number, line in enumerate(abundance, 2):
        gene_id, _, values = line.rstrip("\n").partition("\t")
        index = owner.get(gene_id)
        if index is None:
            continue
        if index < 0:
            sys.exit("ERROR: gene {0} is found more than once in the abundance table (line {1})".format(gene_id, line_number))
        owner[gene_id] = -1
        values = np.array([float(value) for value in values.split("\t")])
        if len(values) != n_samples:
            sys.exit("ERROR: line {0} of the abundance table has {1} values for {2} samples".format(line_number, len(values), n_samples))
        # Neumaier summation, as Python's sum() does for floats.
        total = sums[index] + values
        compensations[index] += np.where(np.abs(sums[index]) >= np.abs(values),
                                         (sums[index] - total) + values,
                                         (values - total) + sums[index])
        sums[index] = total
        found[index] = True
    sys.stderr.write("Completed summing the gene abundance table\n")

    out.write("\t".join(header) + "\n")
    finite = np.isfinite(compensations) & (compensations != 0)
    for index, annotation in enumerate(order):
        if found[index]:
            row = np.where(finite[index], sums[index] + compensations[index], sums[index])
            out.write(annotation + "\t" + "\t".join(map(str, row.tolist())) + "\n")


def cog_rows(handle):
    """(COG, gene_id) of each line of the parsed rpsblast table."""
    pattern = re.compile(r"^.*(COG\d+),.*")
    for row in csv.reader(handle, delimiter="\t"):
        yield pattern.search(row[12]).group(1), row[0]


def main(arguments):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-b', '--infile-blastp', help="Parsed rpsblast output against COG", type=argparse.FileType('r'))
    parser.add_argument('-g', '--infile-gene-abundance', help="Gene abundance table (genes x samples)", type=argparse.FileType('r'))
    args = parser.parse_args(arguments)
    sys.stderr.write(str(args) + "\n")

    sum_by_annotation(cog_rows(args.infile_blastp), args.infile_gene_abundance, "COG", sys.stdout)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
