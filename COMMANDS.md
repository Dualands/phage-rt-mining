# Commands

Most of this project was run by hand at the shell, with two Python scripts for the
steps that needed them. This file is the run order.

Lines marked **recorded** are copied from the `# Option settings:` footer that HMMER
writes into its own output tables, so they are exactly what ran. Lines marked
**[RECONSTRUCT]** are the tool and inputs as far as the output files show them; the
exact flags were not saved. Fill those in from your shell history
(`history | grep mmseqs`) or re-run them and keep the output.

Paths assume the project root `~/phage-rt`, with `data/`, `results/` and `scripts/`
inside it. The working directory for each block is given, because some commands used
relative paths.

```bash
mamba env create -f environment.yml
mamba activate phage
```

## 1. Data

Working directory: `data/`

* INPHARED 14 April 2025 release, RefSeq excluded: `14Apr2025_vConTACT2_proteins.faa`
  (2,484,471 proteins), `14Apr2025_data_excluding_refseq.tsv`,
  `14Apr2025_vConTACT2_gene_to_genome.csv`. Source:
  https://github.com/RyanCook94/inphared
* Pfam: `PF00078.hmm` (RVT_1) and `Pfam-A.hmm` (30,134 models), pressed with `hmmpress`.
* Control genomes fetched with Entrez Direct, then proteins called with Prodigal:
  Bordetella phage BPP-1 (positive) and phage T4 (negative).

**[RECONSTRUCT]** the exact `esearch`/`efetch` and `prodigal` calls for the controls.

## 2. Controls

Working directory: `data/`

```bash
# recorded
hmmsearch --tblout ../results/bpp1_rt.tbl --cut_ga PF00078.hmm bpp1_proteins.faa
hmmsearch --tblout ../results/t4_rt.tbl --cut_ga PF00078.hmm t4_proteins.faa
```

Expect 1 hit in BPP-1 (`brt`, E = 1.1e-16) and 0 in T4.

## 3. RT search across INPHARED

Working directory: `data/`

```bash
# recorded
hmmsearch --tblout ../results/inphared_rt.tbl --domtblout ../results/inphared_rt.domtbl \
  --cut_ga --cpu 8 PF00078.hmm 14Apr2025_vConTACT2_proteins.faa

# recorded - sensitivity check at a fixed E-value instead of the gathering cutoff
hmmsearch --tblout ../results/inphared_rt_E5.tbl -E 1e-5 --cpu 8 \
  PF00078.hmm 14Apr2025_vConTACT2_proteins.faa
```

147 RTs in 144 genomes; the `-E 1e-5` run adds none.

**[RECONSTRUCT]** the step that turned `inphared_rt.tbl` into `rt_protein_ids.txt`,
`rts.faa` and `rt_to_genome.csv` (probably `awk` plus `seqkit grep`).

## 4. RT lineages

**[RECONSTRUCT]** MMseqs2 clustering of `rts.faa` at 90% identity, giving
`results/rtclu_cluster.tsv`, `rtclu_rep_seq.fasta`, `rtclu_all_seqs.fasta`.
Most likely shape:

```bash
mmseqs easy-cluster results/rts.faa results/rtclu tmp --min-seq-id 0.9 -c 0.8
```

76 lineages.

## 5. Neighbourhoods

Working directory: `scripts/`

```bash
python extract_neighbours.py
```

Takes `results/rt_to_genome.csv`, pulls every protein within 10 genes either side of
each RT out of the INPHARED protein file, and writes `results/neighbours.faa` and
`results/neighbours.tsv`.

**[RECONSTRUCT]** MMseqs2 clustering of `neighbours.faa`, giving `results/nbr_cluster.tsv`.

Working directory: `results/`

```bash
python ../scripts/score_clusters.py
```

Scores each neighbour cluster by how many RT lineages and host genera it spans, and
writes `results/cluster_scores.tsv`. This is the step that nominates candidate
"conserved neighbour" families.

## 6. Annotating candidates

Working directory: `results/`

```bash
# recorded
hmmscan --tblout candidates_pfam.tbl --cut_ga --cpu 8 ../data/Pfam-A.hmm candidates.faa
hmmscan --tblout neighbours_pfam.tbl --cut_ga --cpu 8 ../data/Pfam-A.hmm neighbours.faa
```

This is where bAvd, the known DGR partner, came back unprompted.

Structure and remote-homology checks for the top leads were run on the public web
servers, not locally: HHpred (MPI Bioinformatics Toolkit), ESMFold and Foldseek.
Nothing to re-run from the shell; the results are in the lab notebook.

## 7. TR/VR repeat check

Working directory: `results/tr_check/`

**[RECONSTRUCT]** the exact calls. From the output files: `seqkit subseq` cut a ~6 kb
window around each RT, then `blastn` aligned that window against itself with relaxed
scoring, with `dc-megablast` as a second opinion (`*_dc.tsv`). BLAST+ 2.17.0 wrote the
`*_aln.txt` files. Typical shape:

```bash
blastn -query AY133112_wide.fna -subject AY133112_wide.fna \
  -word_size 7 -evalue 1e-3 -dust no -outfmt 6 > AY133112_wide.tsv
```

Five DGR loci with a template/variable repeat pair.

## 8. Testing candidate #1

Working directory: `~/phage-rt`

**[RECONSTRUCT]** the MMseqs2 search that found the candidate family across all of
INPHARED (`mmseqs createdb`, `createindex`, `search` or `easy-search -s 7.5 -e 1e-5 --max-seqs 5000`), giving `results/family/inphared_db*` and `cand1_hits.tsv`.

```bash
# recorded - is there any RT at all in the genomes that carry the candidate but no RT?
hmmsearch --tblout results/family/cand1_only_rt.tbl -E 1 \
  data/PF00078.hmm results/family/cand1_only.faa

# recorded
hmmsearch --tblout results/family/cand1_only_pfam.tbl --cut_ga --cpu 8 \
  data/Pfam-A.hmm results/family/cand1_only.faa
```

Zero RTs in 2,057 proteins at `-E 1`. That is the result that rejected the candidate.

**[RECONSTRUCT]** the presence/absence count (the 2x2 table) and the re-annotation of
loci with Prodigal into `results/loci_gff/`.
