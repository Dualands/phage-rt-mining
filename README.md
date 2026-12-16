# Mining 30,000 phage genomes for reverse transcriptase neighbourhoods

A small, laptop-scale genome-mining pipeline that finds reverse transcriptases (RTs) in public bacteriophage genomes, characterises the genes and repeats around them, and tests whether "conserved neighbour" candidates survive falsification.

Self-directed, unsupervised project. Started October 2026. Everything here is computational; no wet-lab validation has been done.

What prompted it: the reference DGR survey catalogued a curated set of over 350 of them from the GenBank data available at the time, classified their cassette architectures, and required an accessory gene to turn up in several DGRs before counting it as a class (Wu et al., 2018, *Nucleic Acids Research* 46(1):11–24, doi:10.1093/nar/gkx1150). Phage genome databases have grown a great deal since. So a cheap question is worth asking: re-run a small version of that search on current data, and see whether anything sitting beside a phage RT was too rare to make the cut then and is common enough now.

## Question

Phage RTs power diversity-generating retroelements (DGRs), retrons and other defence or diversification systems. Large-scale searches have recovered RTs nobody had described. Two questions:

1. Does a small version of that search, run on a laptop with free tools, recover known RT systems correctly?
2. Do any genes sitting consistently beside phage RTs look like unrecognised RT partners, and do they hold up under testing?

## First results

| Result | Value |
|---|---|
| Proteins searched | 2,484,471 (INPHARED, ~30,000 genomes) |
| RTs found (Pfam PF00078, gathering cutoff) | 147 in 144 genomes |
| Distinct RT lineages (MMseqs2, 90% identity) | 76 |
| DGR loci with a TR/VR repeat pair | 5 (conservatively 4 independent), across Vibrio, Aeromonas, Pseudoalteromonas |
| Of those, loci with the whole cassette annotated | 3 (see `figures/dgr_loci.svg`) |
| Adenine-specific mutagenesis confirmed base by base | 2 loci: 7/7 and 17/17 template-repeat mismatches on adenines |
| Candidate DGR accessory protein (91 aa ORF) | Rejected after four tests |

**Main finding: a negative result.** A 91 aa uncharacterised protein sits directly downstream of the RT in all five DGR loci. It looked like a new DGR accessory factor. It isn't:

* It occurs in 29 genomes with no RT (re-checked at a permissive cutoff: still zero RTs).
* The RT-free genomes are different phage genera, so this isn't a single-clade artefact.
* In those genomes it stays beside the tail/receptor-binding module, not the retroelement.

Conclusion: its RT adjacency follows from where DGR cassettes insert (upstream of the tail genes they diversify). Positional conservation next to an RT is weak evidence of function, because phage genomes are built from operon modules. A second candidate (`KP063903_00049`) failed the same way.

![Candidate #1 against RT across ~30,000 phage genomes](figures/presence_absence.svg)

The candidate's position is conserved, and that turns out to be the problem:

![Gene order around candidate #1](figures/dgr_loci.svg)

Both figures are drawn from the result tables by `scripts/make_figures.py`.

## Method

```
INPHARED proteins ──► hmmsearch PF00078 ──► 147 RTs ──► MMseqs2 cluster (90%) ──► 76 lineages
                                              │
                                              ├─► ±10 genes ──► Pfam-A annotation ──► candidate neighbours
                                              ├─► blastn self-alignment ──► TR/VR repeat pairs (DGRs)
                                              └─► candidate ──► MMseqs2 family search ──► presence/absence + neighbourhood tests
```

Every stage was checked against a known answer before being trusted:

| Stage | Check | Outcome |
|---|---|---|
| RT detection | Bordetella phage BPP-1 (known DGR RT) | 1 hit, brt, E = 1.1e-16 |
| RT detection | Phage T4 (no RT) | 0 hits |
| RT detection | Re-run at `-E 1e-5` | 0 extra hits |
| Neighbourhood annotation | Known DGR partner bAvd | Recovered unprompted |
| Remote homology (HHpred) | Top lead | Correctly resolved to a known DGR target (CLec fold) |

Full methods and parameters: `docs/METHODS.md`. Commands in run order: `COMMANDS.md`. Line-by-line walkthrough of the code: `docs/HOW_IT_WORKS.md`.

## Repository layout

```
phage-rt-mining/
├── README.md
├── COMMANDS.md              # the run order, command by command
├── LICENSE
├── environment.yml          # conda environment (bioconda + conda-forge)
├── config/config.yaml       # pipeline settings and thresholds
├── workflow/
│   ├── Snakefile            # sections 2-6 as a re-runnable pipeline
│   └── scripts/             # one small script per pipeline step
├── .gitignore               # keeps raw data and large outputs out of git
├── scripts/
│   ├── extract_neighbours.py    # genes within 10 either side of each RT
│   ├── score_clusters.py        # score neighbour families by RT lineages and hosts
│   └── make_figures.py          # redraws the two README figures from the tables
├── results/                 # small summary tables only (CSVs, TSVs); no raw search output
├── figures/                 # dgr_loci.svg, presence_absence.svg
├── notes/
│   └── lab-notebook.md      # dated log of what was run and what it showed
└── docs/
    ├── METHODS.md
    └── HOW_IT_WORKS.md
```

## Reproduce

Sections 2-6 of the analysis (controls, RT search, lineages, neighbourhoods, scoring,
candidates, Pfam annotation) now re-run end to end as a Snakemake pipeline:

```bash
mamba env create -f environment.yml
mamba activate phage
# put the INPHARED files, PF00078.hmm and a hmmpress-ed Pfam-A.hmm in data/ (see COMMANDS.md section 1)
snakemake -s workflow/Snakefile --cores 8
```

Output goes to `rerun/`, leaving `results/` untouched. Thresholds live in
`config/config.yaml`. A full run takes about 2 minutes on a laptop.

**Check against the original hand run** (16 Dec 2026, HMMER 3.4, MMseqs2 18.8cc5c):

| Output | Hand run | Pipeline |
|---|---|---|
| Controls (BPP-1 / T4) | 1 / 0 hits | 1 / 0 hits |
| Extra RTs at `-E 1e-5` | 0 | 0 |
| RT proteins, genomes | 147 in 144 | 147 in 144 (identical ids) |
| RT lineages (90%) | 76 | 76 (identical clusters) |
| Neighbour entries | 2,519 | 2,519 (identical) |
| Neighbour families | 1,196 | 1,195 (1,194 identical; one pair merged) |
| Candidate families | 34 | 34 (same scores and Pfam labels) |

Eight candidate families carry a different representative id in the re-run (candidate #1's
family appears as `OR438930_00045` rather than `AY133112_00045`), because MMseqs2 picked
another member to name the cluster; their lineage, host and genome counts are unchanged.
With MMseqs2 20.ae60e instead, the RTs form 75 lineages, so the version is pinned in
`environment.yml`.

The pipeline also fills the one gap in the hand run: the step that built
`rt_to_genome.csv` from the HMMER table (rule `rt_table`) reproduces the original file
exactly.

Sections 7-9 (locus re-annotation, the TR/VR repeat check and the candidate
presence/absence tests) are still hand-run and documented in `COMMANDS.md`.

Raw data is not stored here. INPHARED: https://github.com/RyanCook94/inphared
(14 April 2025 release, RefSeq excluded). Pfam: PF00078 and Pfam-A.

## Limitations

* RT search used PF00078 only; other RT families (RVT_2, RVT_3, group II intron maturases) weren't searched genome-wide.
* Gene coordinates come from a Prodigal re-annotation (Pharokka wasn't available); homologues matched by blastp.
* Neighbourhoods were read off INPHARED's sequential gene numbering rather than coordinates, with a fixed window of 10 genes either side.
* Adenine specificity checked base by base in 2 of 5 loci.
* "DGR locus" here means a TR/VR repeat pair with an RT beside it. The surrounding cassette is fully annotated in only 3 of the 5: bAvd is called in 4 (AY133112's copy carries stop codons, so Pfam misses it) and a CLec target in 3, with none annotated anywhere in the 21-gene window of the two Aeromonas loci.
* Repeat search used relaxed `blastn` scoring, corroborated with `dc-megablast` but not a dedicated repeat finder.
* No systematic literature review; novelty claims rest on database searches.

## Next step

Apply the same presence/absence test to RT-associated accessory genes reported in the published DGR literature, to see how many survive it.

## Data and tools

INPHARED (Cook et al., 2021, PHAGE) and Pfam, searched with HMMER 3.4, MMseqs2 18.8cc5c,
Prodigal 2.6.3, BLAST+ 2.17.0, seqkit 2.14.0, Snakemake 9.27.2 (pipeline re-run), Entrez Direct, Biopython 1.88 and pandas 3.0.6
under Python 3.11.16, on a macOS laptop.

Remote homology and structure checks ran on the public web servers (HHpred at the MPI
Bioinformatics Toolkit, ESMFold, Foldseek); none of the three is installed locally.
