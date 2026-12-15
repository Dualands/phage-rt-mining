# Methods

Parameters below are taken from the project report (6 Oct 2026), from the run settings HMMER writes into its own output tables, and from the shell history of the original run. `../COMMANDS.md` holds those commands; the one step missing from the history is marked [NOT RECORDED] there.

**Data.** INPHARED, 14 April 2025 release, RefSeq excluded: 2,484,471 proteins across ~30,000 genomes, with the metadata and gene-to-genome tables.

**RT detection.** HMMER 3.4 `hmmsearch --cut_ga` with Pfam PF00078 (RVT_1). Positive control Bordetella phage BPP-1 (NC_005357): 1 hit, brt (NP_958675.1), E = 1.1e-16, bit score 52.9. Negative control phage T4 (NC_000866): 0 hits. Both control protein sets are NCBI's own CDS translations (`rettype=fasta_cds_aa`), not Prodigal calls. Sensitivity re-checked at `-E 1e-5`: no extra hits.

**Lineage definition.** MMseqs2 clustering of the 147 recovered RT proteins at 90% identity, giving 76 lineages. This replaced host-genus counting, which inflated families because unclassified near-identical genomes counted as separate genera.

**Neighbourhood annotation.** ±10 genes around each RT, clustered into families with MMseqs2 `easy-cluster --min-seq-id 0.3 -c 0.8` (30% identity, loose enough to group a family, in contrast to the 90% used to collapse the RTs), then annotated against Pfam-A (30,134 HMMs) with `hmmscan --cut_ga` (candidates and all neighbours). The proteins of the candidate-only genomes were later annotated with `hmmsearch --cut_ga` against Pfam-A.

**Repeat detection (DGR TR/VR pairs).** `blastn` self-alignment of windowed loci:
`-word_size 7 -dust no -evalue 10 -reward 1 -penalty -1 -gapopen 2 -gapextend 2`, corroborated with `-task dc-megablast`. Mismatches inspected base by base.

| Genome | Host | VR | TR | Length | % identity | Mismatches |
|---|---|---|---|---|---|---|
| AY133112 | Vibrio | 28260–28375 | 28835–28950 | 116 bp | 94.0 | 7 |
| FN297812 | Vibrio | window 1690–1805 | window 2244–2359 | 116 bp | 89.7 | 12 |
| KT898134 | Aeromonas | window 1685–1804 | window 2234–2353 | 120 bp | 89.2 | 13 |
| LC778250 | Aeromonas | window 1687–1806 | window 2235–2354 | 120 bp | 90.0 | 12 |
| OR438928 | Pseudoalteromonas | 30503–30619 | 31054–31170 | 117 bp | 85.5 | 17 |

FN297812's 91 aa ORF is 100% identical to AY133112's, so the conservative count of independent loci is four.

What "DGR locus" means here is a TR/VR repeat pair with an RT beside it; all five meet that. The rest of the cassette is annotated in only three of them. bAvd is called at RT−1 in four: AY133112's copy carries two stop codons (noted by Wu et al. 2018 for VHML) and is not called. A CLec target (FGE-sulfatase) is called at RT−2 in three; in KT898134 and LC778250 no target is annotated anywhere in the ±10-gene window, so for those two the architecture rests on the repeats and the RT alone. `../figures/dgr_loci.svg` shows this gene by gene.

**Family search for the candidate.** MMseqs2 `easy-search -s 7.5 -e 1e-5 --max-seqs 5000` against all proteins, with a persistent index. 36 hits in 36 genomes.

| | Candidate present | Candidate absent |
|---|---|---|
| RT present | 7 | 137 |
| RT absent | 29 | ~29,700 |

RT absence in the 29 genomes re-checked with PF00078 at `-E 1` over all 2,057 of their proteins: 0 hits.

**Remote homology and structure.** HHpred (profile–profile); ESMFold (candidate mean pLDDT 91); Foldseek against BFVD and PDB. All three ran on their public web servers; none is installed locally, so no result files were kept beyond what the lab notebook records. [CHECK] that this matches what you remember doing.

**Gene coordinates.** Prodigal 2.6.3 re-annotation. Homologues matched across genomes by blastp, since Prodigal and INPHARED protein IDs don't correspond.

**Environment.** macOS, conda environment `phage`: HMMER 3.4, MMseqs2 18.8cc5c, Prodigal 2.6.3, BLAST+, seqkit, Entrez Direct, Python 3.11, pandas, Biopython.
