"""Write the RT protein sequences to their own FASTA (COMMANDS.md section 4)."""
from Bio import SeqIO

ids = [line.split(",")[0] for line in open(snakemake.input.csv)]
idx = SeqIO.index(snakemake.input.faa, "fasta")
with open(snakemake.output[0], "w") as out:
    for i in dict.fromkeys(ids):          # keeps order, drops repeats
        out.write(f">{i}\n{idx[i].seq}\n")
print(len(set(ids)), "RTs written")
