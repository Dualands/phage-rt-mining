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

* ☑︎ Fill the [RECONSTRUCT] lines in `COMMANDS.md` from the shell history. Done: almost
  every command was recovered from `~/.zsh_history` and `COMMANDS.md` now holds the real
  ones. One step is still missing (the `awk`/`cut` that built `rt_to_genome.csv`); it is
  marked [NOT RECORDED].
* ☑︎ Two figures: a gene-order diagram of the five DGR loci, and the 2x2 presence/absence
  table. Both are in `figures/`, drawn by `scripts/make_figures.py`, and in the README.
  The `[GAP]` marker for them is gone.
* ☐︎ One line in the README on what prompted the project, with a citation.
* ☑︎ Decide what the repo is called and whether it is public or private (`Dualands/phage-rt-mining`, private for now).

## Known gaps left in the text on purpose

* One `[GAP]` marker is left in `README.md`, for the opening line on what prompted the
  project and its citation. It is a placeholder, not an oversight. Remove it as you fill it.
* `[CHECK]` in `docs/METHODS.md`: confirm HHpred, ESMFold and Foldseek were the web servers.
  The history supports this: none of the three was ever installed, and the ESMFold PDBs
  were moved in from `~/Downloads`. Worth confirming from memory before the repo is public.
