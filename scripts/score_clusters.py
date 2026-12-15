import pandas as pd

meta = pd.read_csv("../data/14Apr2025_data_excluding_refseq.tsv", sep="\t")
meta = meta[["Accession", "Description", "Host"]].set_index("Accession")
meta["host_genus"] = meta["Host"].astype(str).str.split().str[0]

rt = pd.read_csv("rtclu_cluster.tsv", sep="\t", names=["lineage", "rt_id"])
clu = pd.read_csv("nbr_cluster.tsv", sep="\t", names=["cluster", "member"])
nbr = pd.read_csv("neighbours.tsv", sep="\t")

df = clu.merge(nbr, left_on="member", right_on="neighbour_id")
df = df.merge(rt, on="rt_id").join(meta, on="genome")

out = df.groupby("cluster").agg(
    lineages=("lineage", "nunique"),
    host_genera=("host_genus", "nunique"),
    genomes=("genome", "nunique"),
    mean_offset=("offset", "mean"),
    example=("Description", "first"),
).sort_values(["lineages", "host_genera"], ascending=False)
out.to_csv("cluster_scores.tsv", sep="\t")
pd.set_option("display.width", 200, "display.max_colwidth", 40)
print(out.head(20))
