#!/usr/bin/env python3

"""Takes the parsed hmmsearch output of genes against Pfam-A and a gene abundance table
(genes x samples), and writes a Pfam domain abundance table: for each domain, the sum of the
abundances of its genes.

The abundance table is read one line at a time: only the gene to domain assignment and one row
of sums per domain are kept in memory, whatever the number of samples.

A gene listed under several domains counts for the first of them, in the order in which domains
first appear in the hmmsearch table, and domains are written in that order. Sums use the
compensated summation of Python's sum() (Python 3.12 and later), so the values are those of the
previous version of this script, which kept the row of every annotated gene in memory.
Julien Tremblay - jtremblay514@gmail.com
"""

import argparse
import csv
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


def pfam_rows(handle):
    """(Pfam accession, gene_id) of each line of the parsed hmmsearch table (space-delimited)."""
    for row in csv.reader(handle, delimiter=" "):
        if "#" not in row:
            yield row[1], row[2]


def main(arguments):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-b', '--infile-pfam', help="Parsed hmmsearch output against Pfam-A", type=argparse.FileType('r'))
    parser.add_argument('-g', '--infile-gene-abundance', help="Gene abundance table (genes x samples)", type=argparse.FileType('r'))
    args = parser.parse_args(arguments)
    sys.stderr.write(str(args) + "\n")

    sum_by_annotation(pfam_rows(args.infile_pfam), args.infile_gene_abundance, "PFAM", sys.stdout)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
