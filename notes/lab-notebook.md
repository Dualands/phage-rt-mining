
## 2 Oct 2026 — Controls
- Positive: BPP-1 (NC_005357) → 1 hit, brt NP_958675.1, E=1.1e-16, score 52.9 ✅
- Negative: T4 (NC_000866) → 0 hits ✅

## 2 Oct 2026 — INPHARED RT search
- Data: INPHARED 14Apr2025, 2,484,471 proteins (excl. RefSeq)
- PF00078 --cut_ga: 147 RT proteins in 144 genomes
- BPP-1 (AY029185_00005) recovered ✅
- Sensitivity check (-E 1e-5): 147 hits, 0 extra → strict set is complete
- Genus-based scoring failed: unclassified near-identical genomes counted as separate genera
- Fix: RT lineages = MMseqs2 clusters of RT proteins at 90% id → 76 lineages from 147 RTs
- Top families by lineages/host genera: PP511443_00028 (9/7), LR596903_00020 (7/4), PQ189384_00049 (7/4), AY133112_00045 (6/3)
- Staph families (5 lineages, 1 host) likely shared backbone — deprioritised
- Duplicate neighbour entries (genomes with 2 nearby RTs) → fixed by keeping first copy
- Pfam-A (30,134 HMMs) scan of 34 candidate families (≥3 lineages, ≥2 host genera):
  - Known DGR partner recovered: bAvd (PQ189384_00049, MT121966_00017) ✅ positive control
  - Structural/tail genes common (expected: DGRs target tail proteins)
  - Unknown leads: PP511443_00028 (9/7, 359 aa) TOP; AY133112_00045 (6/3, 91 aa); KP063903_00049 (4/4, 112 aa); MZ422438_00210 (7/2, 472 aa); PP511443_00034 (3/3, 174 aa)
  - Small unknowns (~90–120 aa) may be divergent Avd — check by structure
- HHpred PP511443_00028: 5VF4 TaqVP (Thermus DGR target, CLec fold) 99.88%, E=2.8e-19; also Mtd (1YU0) 98.2%, TvpA (2Y3C) 97.7%
  → known DGR variable target protein. Explained, not novel. Confirms DGR loci dominate the dataset.
- HHpred AY133112_00045 (91 aa, 6 lineages/3 hosts, offset +1): top hit 48% (Toxoplasma mito-ribosome, 34 cols — spurious). Not Avd.
  → GENUINE UNKNOWN, RT-adjacent. CANDIDATE #1. Caveat: low Neff (5.7) — test by structure.
- ESMFold AY133112_00045: mean pLDDT 91 (high confidence), mostly helical. Saved as AY133112_00045_esmfold.pdb

## 6 Oct 2026
- Foldseek AY133112_00045: top hit = itself (BFVD Q8H9M8, VHML ORF38, 100% id) — self-hit, uninformative.
- Foldseek AY133112_00045 (non-self hits): ~100 hits, all uncharacterised phage/prophage proteins from marine Gammaproteobacteria (Vibrio, Pseudoalteromonas, Marinomonas, Shewanella, Aeromonas, Pseudomonas), 35–70% id, prob 1.0. No PDB hits. Weak labels (TubC docking, UBA, DUF4376) likely spurious helical matches.
  → Known-but-uncharacterised family. Novel claim = conserved RT association, not a new fold.
- Neighbours Pfam-annotated (neighbours_pfam.tbl). Locus map of candidate #1 → candidate1_loci.txt
  - 7 loci, ~5 independent (OR438928/29/30 near-identical)
  - Conserved order in all: CLec target (FGE-sulfatase) at −2 | bAvd at −1 | RT | AY133112_00045 at +1 | tail genes
  - → Candidate #1 = conserved 4th gene of a DGR cassette, always immediately downstream of RT. Hypothesis: novel DGR accessory protein.
  - TODO: literature check for known DGR accessory genes downstream of RT; check for TR/VR repeats
- Locus map candidate #1 (candidate1_loci.txt): 7 loci (~5 independent). Order in all: CLec target (FGE-sulfatase) −2 | bAvd −1 | RT 0 | AY133112_00045 +1 | tail genes.
  → Conserved 4th gene of DGR cassette, always directly after RT. Hypothesis: novel DGR accessory protein.
- HHpred PP511443_00034: no significant hits; N-term hydrophobic segment → likely membrane-anchored. CANDIDATE #3.
- HHpred KP063903_00049: no significant hits; β-rich (not Avd); acidic C-term tail. CANDIDATE #2.
- HHpred MZ422438_00210: uninformative low-complexity hits. DEPRIORITISED.
- Foldseek KP063903_00049: only self-hit (BalMu-1, 100%). Next best prob 0.51 (E=7.6); all others <0.35. ESMFold mean pLDDT = 43 (LOW) → structure unreliable, so "no structural relatives" is NOT strong evidence. Acidic tail likely disordered.
  → Candidate #2 remains BACKUP; candidate #1 is the main report.
- Locus map candidate #2 (candidate2_loci.txt): 5 loci (~4 independent; KP063902/03 near-identical). Always adjacent to the CLec target: baseplate | CAND #2 (−3) | target (−2) | bAvd (−1) | RT. ON453901 same cassette reversed (+3).
  → Target-associated rather than RT-adjacent. Possible target chaperone/adaptor. BACKUP to candidate #1.
- LIT CHECK (Wu et al. 2018 NAR, 372 DGRs): accessory classes = Avd, HRDC, MSL (112–283 aa, neutral), CH1 (160–169 aa, acidic pI 4.7, only in avd-LESS DGRs), PAG1–4 (each in 3–4 DGRs, "tenuous").
  - Cand #1 pI 4.7, 91 aa, co-occurs with Avd → not Avd/HRDC/MSL/CH1. MIGHT be one of PAG1–4 → check Supp Table S1/Data 5.
  - Cand #2 pI 4.1. Benler 2018 (Bacteroides DGR): no conflict.
- Wu 2018 SUPP TABLE S1 CHECK: VHML (NC_004456, #180) and VP58.5 (FN297812, #179) both included. Recorded cassette TG-AVD-TR-RT (B1); HRDC/MSL/CH1/PAG1–4 columns EMPTY. PAG1–4 seqs from unrelated taxa, no similarity to cand #1. Not in nested-gene table (ST2).
  → Cand #1 NOT in 2018 catalogue. Missed because only 2 related examples existed (below their 3–4 DGR threshold). We now have ~5 independent lineages / 3 host genera.
  - Bonus: Wu notes VHML avd has 2 stop codons (inactive) → explains unannotated AY133112_00043 at −1.
  - TODO: check post-2018 DGR surveys (e.g. Roux et al. 2021 Nat Commun); TR/VR repeat check; write report.
