# Before you push

Things only you can fill in. Nothing here blocks reading the repo; it blocks calling it finished.

## Needed

* ☑︎ Put your name in `LICENSE` (now "Oliver"; add a surname if you want one), or pick a different licence.
* ☑︎ Copy `notes/lab-notebook.md` across from the laptop (the dated log; it is the most
  convincing file in the repo).
* ☑︎ Copy the small result tables into `results/`: `rt_to_genome.csv`, `rtclu_cluster.tsv`,
  `nbr_cluster.tsv`, `neighbours.tsv`, `cluster_scores.tsv`, `candidates.tsv`,
  `candidates_annotated.tsv`, `cand1_hits.tsv`, the `tr_check/*.tsv` files.
  Leave out anything over a few MB; `.gitignore` already blocks the big ones.
* ☑︎ Check nothing large slipped in: `find . -size +10M` before the first commit.

## Worth doing

* ☐︎ Fill the [RECONSTRUCT] lines in `COMMANDS.md` from `history | grep mmseqs`
  (and `grep seqkit`, `grep blastn`) while that history still exists.
* ☐︎ Two figures: a gene-order diagram of the five DGR loci, and the 2x2 presence/absence
  table. Then drop the `[GAP]` markers for them in the README.
* ☐︎ One line in the README on what prompted the project, with a citation.
* ☑︎ Decide what the repo is called and whether it is public or private (`Dualands/phage-rt-mining`, private for now).

## Known gaps left in the text on purpose

* `[GAP]` markers in `README.md` are placeholders, not oversights. Remove each as you fill it.
* `[CHECK]` in `docs/METHODS.md`: confirm HHpred, ESMFold and Foldseek were the web servers.
