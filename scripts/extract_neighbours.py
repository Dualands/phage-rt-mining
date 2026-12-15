from Bio import SeqIO
import csv

FAA = "../data/14Apr2025_vConTACT2_proteins.faa"
RTS = "../results/rt_to_genome.csv"
WINDOW = 10  # genes either side

print("Indexing proteins (takes ~1 min)...")
idx = SeqIO.index(FAA, "fasta")

rts = [row for row in csv.reader(open(RTS))]
found = 0
with open("../results/neighbours.faa", "w") as faa, open("../results/neighbours.tsv", "w") as tsv:
    tsv.write("rt_id\tgenome\tneighbour_id\toffset\n")
    for rt_id, genome in rts:
        n = int(rt_id.rsplit("_", 1)[1])
        for off in range(-WINDOW, WINDOW + 1):
            if off == 0 or n + off < 1:
                continue
            nid = f"{genome}_{n + off:05d}"
            if nid in idx:
                rec = idx[nid]
                faa.write(f">{nid}\n{str(rec.seq)}\n")
                tsv.write(f"{rt_id}\t{genome}\t{nid}\t{off}\n")
                found += 1
print(f"RT loci: {len(rts)}, neighbour proteins extracted: {found}")
