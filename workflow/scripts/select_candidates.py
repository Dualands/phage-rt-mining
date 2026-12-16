"""Pick candidate families (>= min lineages, >= min host genera) and write their
representative sequences (COMMANDS.md section 6)."""
import pandas as pd
from Bio import SeqIO

s = pd.read_csv(snakemake.input.scores, sep="\t")
c = s[(s.lineages >= snakemake.params.min_lin) & (s.host_genera >= snakemake.params.min_host)]
seqs = {}
for r in SeqIO.parse(snakemake.input.faa, "fasta"):
    seqs.setdefault(r.id, str(r.seq))     # genomes with two nearby RTs repeat ids
with open(snakemake.output.faa, "w") as f:
    for cid in c.cluster:
        f.write(f">{cid}\n{seqs[cid]}\n")
c.to_csv(snakemake.output.tsv, sep="\t", index=False)
print(len(c), "candidate families")
