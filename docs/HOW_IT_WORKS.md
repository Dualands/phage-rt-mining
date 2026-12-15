# How it works

Written so you can explain any part of this out loud. The run order and the exact
commands are in `../COMMANDS.md`; this file explains why each step
does what it does, and walks through the two scripts line by line.

Most stages are single shell commands. Only two steps needed real code, because they
join tables rather than search sequences.

## The shape of the pipeline

1. **Find the RTs.** A profile hidden Markov model for the reverse transcriptase
   domain (Pfam PF00078, RVT_1) is searched against every protein in INPHARED. A
   profile HMM scores a position at a time, so it catches homologues too diverged for
   a straight sequence match. `--cut_ga` uses Pfam's own curated gathering cutoff
   rather than an E-value you pick yourself, which is the honest default: the
   threshold came from Pfam's curators, not from you looking at the answer.
2. **Collapse near-identical RTs.** 147 hits are not 147 independent observations,
   because phage genomes in a database are redundant. Clustering at 90% identity
   gives 76 lineages, and "how many lineages" is the number that matters when you ask
   whether a neighbouring gene is conserved.
3. **Pull out the neighbourhoods.** Everything within ten genes either side of each RT
   (`extract_neighbours.py`).
4. **Cluster the neighbours and score them** (`score_clusters.py`). A family that
   appears beside many different RT lineages, in many different host genera, is a
   candidate partner gene.
5. **Annotate the candidates.** `hmmscan` against all of Pfam-A says which candidates
   are already known. bAvd, the known DGR accessory protein, came back here without
   being looked for, which is the single best sign the pipeline works.
6. **Check for the repeats.** A DGR is defined by a template repeat and a variable
   repeat, so a self-alignment of the window around each RT should find a near-identical
   pair about 100-120 bp long.
7. **Try to break the candidate.** The step that decides the project.

## `scripts/extract_neighbours.py`

Input: `results/rt_to_genome.csv` (each RT protein id with its genome accession) and
the 592 MB INPHARED protein FASTA. Output: `results/neighbours.faa` and
`results/neighbours.tsv`.

The whole script rests on one fact about the INPHARED identifiers: a protein is named
`<genome accession>_<5-digit gene number>`, and the numbers run in gene order along the
genome. So the gene three positions upstream of `AY133112_00045` is
`AY133112_00042`. No coordinate file is needed; arithmetic on the identifier is enough.

```python
idx = SeqIO.index(FAA, "fasta")
```

`SeqIO.index` builds an index of byte offsets instead of loading the file into memory.
2.5 million proteins will not fit in RAM on a laptop; this makes `idx[some_id]` a seek
and a read. It costs about a minute to build.

```python
n = int(rt_id.rsplit("_", 1)[1])
```

Split the id on the last underscore and read the gene number. `rsplit` rather than
`split`, because accessions can contain underscores.

```python
for off in range(-WINDOW, WINDOW + 1):
    if off == 0 or n + off < 1:
        continue
```

Walk from ten genes before to ten after. Skip offset 0, which is the RT itself, and
skip anything below gene 1, which is off the start of the genome.

```python
nid = f"{genome}_{n + off:05d}"
if nid in idx:
```

Rebuild the neighbour's id with the same five-digit zero padding, then check it exists.
That `if` is also the end-of-genome guard: past the last gene the id simply is not in
the index, so no coordinates are needed at either end.

```python
tsv.write(f"{rt_id}\t{genome}\t{nid}\t{off}\n")
```

Keeping the offset is what makes the later test possible. Offset is how you show that
the candidate stays beside the tail genes rather than beside the RT.

A caveat worth saying out loud: a window of ten genes either side is a choice, not a
measurement, and gene numbering runs off the end of a linear genome without warning.

## `scripts/score_clusters.py`

Run from inside `results/`. Input: the two MMseqs2 cluster tables, `neighbours.tsv`,
and INPHARED's metadata. Output: `results/cluster_scores.tsv`.

This is a join of four tables, and its only real idea is what to count.

```python
meta["host_genus"] = meta["Host"].astype(str).str.split().str[0]
```

Take the first word of the host name as the genus. Crude, and it is why the README
claims host genera rather than species.

```python
rt  = pd.read_csv("rtclu_cluster.tsv", sep="\t", names=["lineage", "rt_id"])
clu = pd.read_csv("nbr_cluster.tsv",   sep="\t", names=["cluster", "member"])
```

MMseqs2 writes two columns with no header: the cluster representative, then a member.
Naming the representative `lineage` for RTs and `cluster` for neighbours is the whole
reason the join below reads clearly.

```python
df = clu.merge(nbr, left_on="member", right_on="neighbour_id")
df = df.merge(rt, on="rt_id").join(meta, on="genome")
```

Three joins: every neighbour protein gets its family, the RT it sits beside, that RT's
lineage, and that genome's host. One row per (neighbour protein, RT) pair.

```python
out = df.groupby("cluster").agg(
    lineages=("lineage", "nunique"),
    host_genera=("host_genus", "nunique"),
    ...
```

`nunique`, not `count`, is the point of the script. A family found 50 times beside 50
near-identical RTs from one sequencing project is one observation. Counting distinct
RT lineages and distinct host genera is what makes "conserved" mean conserved across
evolution rather than across database entries.

```python
mean_offset=("offset", "mean"),
```

Mean offset is a hint about architecture: a family that always sits at +1 is in a fixed
position relative to the RT. For candidate #1 this was the clue that later became the
falsification, once the same mean offset showed up in genomes with no RT at all.

```python
).sort_values(["lineages", "host_genera"], ascending=False)
```

Sorting by lineages then host genera puts the best candidates at the top. The 91 aa ORF
was the top row.

## The test that decided the project

The candidate looked like a new DGR accessory factor: a 91 aa uncharacterised protein
at offset +1 from the RT in every DGR locus. Four checks, in order of how badly each
could have gone:

1. **Presence/absence across INPHARED.** Search the candidate family across all 30,000
   genomes and count the 2x2 table: candidate with RT, candidate without RT, RT without
   candidate, neither. The candidate turned up in 29 genomes with no RT. A genuine
   accessory factor should not.
2. **Was the RT just missed?** Re-search those 29 genomes at `-E 1`, far more permissive
   than the gathering cutoff. Zero RTs in 2,057 proteins. The RT is genuinely absent,
   so the first result is not a detection failure.
3. **Is it one clade?** The RT-free genomes are different phage genera, so this is not
   one odd lineage dragging the result.
4. **What is it actually next to?** In the RT-free genomes the candidate keeps its
   position beside the tail/receptor-binding module. So its RT adjacency follows from
   where DGR cassettes insert, upstream of the tail genes they diversify, rather than
   from any partnership with the RT.

The general lesson, which is the part worth keeping: positional conservation beside a
gene is weak evidence of function in phage genomes, because those genomes are built from
operon modules that move as units. A second candidate (`KP063903_00049`) failed the
same way.

## What would have to change to make this a real pipeline

Honest answer for an interview: the hand-run steps have no saved commands, so the run
is not reproducible end to end today. Writing out the MMseqs2, extraction and repeat
steps as scripts, and pinning the tool versions, is the work left.
