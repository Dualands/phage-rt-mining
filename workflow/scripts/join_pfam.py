"""Add Pfam hits and lengths to the candidate table (COMMANDS.md section 6).
Usage: join_pfam.py candidates.tsv candidates_pfam.tbl candidates.faa out.tsv"""
import sys
import pandas as pd
from Bio import SeqIO

tsv, tbl, faa, out = sys.argv[1:]
c = pd.read_csv(tsv, sep="\t")
hits = {}
for line in open(tbl):
    if line.startswith("#"):
        continue
    p = line.split()
    hits.setdefault(p[2], []).append(p[0])    # hmmscan: col 1 = Pfam name, col 3 = protein
lens = {r.id: len(r.seq) for r in SeqIO.parse(faa, "fasta")}
c["length"] = c.cluster.map(lens)
c["pfam"] = c.cluster.map(lambda x: ",".join(hits.get(x, ["UNKNOWN"])))
c.to_csv(out, sep="\t", index=False)
