"""Score each neighbour family by how many RT lineages and host genera it spans
(same logic as scripts/score_clusters.py)."""
import pandas as pd

meta = pd.read_csv(snakemake.input.meta, sep="\t")
meta = meta[["Accession", "Description", "Host"]].set_index("Accession")
meta["host_genus"] = meta["Host"].astype(str).str.split().str[0]

rt = pd.read_csv(snakemake.input.rt, sep="\t", names=["lineage", "rt_id"])
clu = pd.read_csv(snakemake.input.clu, sep="\t", names=["cluster", "member"])
nbr = pd.read_csv(snakemake.input.nbr, sep="\t")

df = clu.merge(nbr, left_on="member", right_on="neighbour_id")
df = df.merge(rt, on="rt_id").join(meta, on="genome")

out = df.groupby("cluster").agg(
    lineages=("lineage", "nunique"),
    host_genera=("host_genus", "nunique"),
    genomes=("genome", "nunique"),
    mean_offset=("offset", "mean"),
    example=("Description", "first"),
).sort_values(["lineages", "host_genera"], ascending=False)
out.to_csv(snakemake.output[0], sep="\t")
