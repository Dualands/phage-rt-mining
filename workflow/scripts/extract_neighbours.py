"""Genes within WINDOW either side of each RT (same logic as scripts/extract_neighbours.py).

INPHARED protein ids are <genome>_<gene number, 5 digits>, numbered along the genome,
so neighbours are found by adding and subtracting from the RT's gene number.
"""
import csv
from Bio import SeqIO

window = snakemake.params.window
idx = SeqIO.index(snakemake.input.faa, "fasta")
rts = list(csv.reader(open(snakemake.input.csv)))

found = 0
with open(snakemake.output.faa, "w") as faa, open(snakemake.output.tsv, "w") as tsv:
    tsv.write("rt_id\tgenome\tneighbour_id\toffset\n")
    for rt_id, genome in rts:
        n = int(rt_id.rsplit("_", 1)[1])
        for off in range(-window, window + 1):
            if off == 0 or n + off < 1:
                continue
            nid = f"{genome}_{n + off:05d}"
            if nid in idx:
                faa.write(f">{nid}\n{idx[nid].seq}\n")
                tsv.write(f"{rt_id}\t{genome}\t{nid}\t{off}\n")
                found += 1
print(f"RT loci: {len(rts)}, neighbour proteins extracted: {found}")
