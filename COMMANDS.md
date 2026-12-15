# Commands

The run order, command by command. Most of this project was run by hand at the shell,
with two Python scripts for the steps that needed them.

Almost every command here is **recovered from the shell history of the original run**,
so it is what actually ran, not a reconstruction. Two kinds of exception are marked:

* **[NOT RECORDED]** — the command is missing from the history and the output file is
  all that survives. Only one step is in this state.
* Short `python -c` snippets are given as they were typed, including their quoting.

Paths assume the project root `~/phage-rt`, with `data/`, `results/` and `scripts/`
inside it. The working directory for each block is given, because many commands used
relative paths.

```bash
mamba env create -f environment.yml
mamba activate phage
```

The environment was originally built by hand, which is worth knowing because `blast`,
`seqkit`, `prodigal` and `mafft` were added later, partway through the project:

```bash
mamba create -n phage -c conda-forge -c bioconda hmmer mmseqs2 minced python=3.11 pandas biopython
mamba install -y -c bioconda blast seqkit     # added before the repeat check
mamba install -y -c bioconda prodigal mafft   # added before the re-annotation
```

## 1. Data

Working directory: `data/`

INPHARED 14 April 2025 release, RefSeq excluded: `14Apr2025_vConTACT2_proteins.faa`
(2,484,471 proteins), `14Apr2025_data_excluding_refseq.tsv`,
`14Apr2025_vConTACT2_gene_to_genome.csv`. Source: https://github.com/RyanCook94/inphared

Pfam:

```bash
curl -L -O https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gunzip Pfam-A.hmm.gz
hmmpress Pfam-A.hmm
```

`PF00078.hmm` (RVT_1) was fetched separately from Pfam.

Control proteins came straight from NCBI's own CDS translations, not from Prodigal:

```bash
curl -L -o t4_proteins.faa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000866&rettype=fasta_cds_aa&retmode=text"
curl -L -o bpp1_proteins.faa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_005357&rettype=fasta_cds_aa&retmode=text"
```

## 2. Controls

Working directory: `data/`

```bash
hmmsearch --cut_ga --tblout ../results/bpp1_rt.tbl PF00078.hmm bpp1_proteins.faa > /dev/null
hmmsearch --cut_ga --tblout ../results/t4_rt.tbl   PF00078.hmm t4_proteins.faa   > /dev/null
grep -v "^#" ../results/bpp1_rt.tbl
```

1 hit in BPP-1 (`brt`, E = 1.1e-16) and 0 in T4.

## 3. RT search across INPHARED

Working directory: `data/`

```bash
hmmsearch --cut_ga --cpu 8 \
  --tblout ../results/inphared_rt.tbl \
  --domtblout ../results/inphared_rt.domtbl \
  PF00078.hmm 14Apr2025_vConTACT2_proteins.faa > /dev/null
```

147 RTs in 144 genomes. Sensitivity check at a fixed E-value instead of the gathering
cutoff, with the comparison that showed the strict set was complete:

```bash
hmmsearch -E 1e-5 --cpu 8 \
  --tblout ../results/inphared_rt_E5.tbl \
  PF00078.hmm 14Apr2025_vConTACT2_proteins.faa > /dev/null

grep -v "^#" ../results/inphared_rt_E5.tbl | wc -l
grep -v "^#" ../results/inphared_rt_E5.tbl | awk '{print $1}' | sort -u > ../results/rt_ids_E5.txt
comm -13 ../results/rt_protein_ids.txt ../results/rt_ids_E5.txt | wc -l
```

147 hits, 0 extra.

**[NOT RECORDED]** the step that turned `inphared_rt.tbl` into `rt_protein_ids.txt` and
`rt_to_genome.csv`. From the file contents it was an `awk`/`cut` over the table,
splitting each protein id on its last underscore to get the genome accession.

## 4. RT lineages

Working directory: `results/`

The RT proteins were pulled out of the big FASTA with Biopython rather than seqkit:

```bash
python -c "
from Bio import SeqIO
ids=set(l.split(',')[0] for l in open('rt_to_genome.csv'))
idx=SeqIO.index('../data/14Apr2025_vConTACT2_proteins.faa','fasta')
with open('rts.faa','w') as f:
    for i in ids: f.write(f'>{i}\n{idx[i].seq}\n')
print(len(ids),'RTs written')
"

mmseqs easy-cluster rts.faa rtclu tmp --min-seq-id 0.9 -c 0.8 > /dev/null
cut -f1 rtclu_cluster.tsv | sort -u | wc -l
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

Working directory: `results/`

```bash
mmseqs easy-cluster neighbours.faa nbr tmp --min-seq-id 0.3 -c 0.8 > /dev/null
```

Note the threshold: neighbours are clustered at **30%** identity, loosely enough to
group a protein family, while the RTs above are clustered at **90%** to collapse
near-identical database entries. Then:

```bash
python ../scripts/score_clusters.py
```

Scores each neighbour cluster by how many RT lineages and host genera it spans, and
writes `results/cluster_scores.tsv`. This is the step that nominates candidate
"conserved neighbour" families.

An earlier version of this script counted INPHARED's `Genus` column instead of RT
lineages. It was replaced because unclassified near-identical genomes each counted as
their own genus, which inflated every family. The notebook records that change.

## 6. Annotating candidates

Working directory: `results/`

Pick the candidate families (≥3 lineages, ≥2 host genera) and write their
representative sequences:

```bash
python -c "
import pandas as pd
from Bio import SeqIO
s=pd.read_csv('cluster_scores.tsv',sep='\t')
c=s[(s.lineages>=3)&(s.host_genera>=2)]
seqs={}
for r in SeqIO.parse('neighbours.faa','fasta'):
    seqs.setdefault(r.id,str(r.seq))
with open('candidates.faa','w') as f:
    for cid in c.cluster: f.write(f'>{cid}\n{seqs[cid]}\n')
c.to_csv('candidates.tsv',sep='\t',index=False)
print(len(c),'candidate families')
"
```

(`setdefault` is the fix for genomes with two nearby RTs, which otherwise appear twice.)

Annotate against all of Pfam-A:

```bash
hmmscan --cut_ga --cpu 8 --tblout candidates_pfam.tbl ../data/Pfam-A.hmm candidates.faa > /dev/null
hmmscan --cut_ga --cpu 8 --tblout neighbours_pfam.tbl ../data/Pfam-A.hmm neighbours.faa > /dev/null
```

Then join the Pfam hits and sequence lengths onto the candidate table:

```bash
python -c "
import pandas as pd
from Bio import SeqIO
c=pd.read_csv('candidates.tsv',sep='\t')
hits={}
for l in open('candidates_pfam.tbl'):
    if l.startswith('#'): continue
    p=l.split()
    hits.setdefault(p[2],[]).append(p[0])
lens={r.id:len(r.seq) for r in SeqIO.parse('candidates.faa','fasta')}
c['length']=c.cluster.map(lens)
c['pfam']=c.cluster.map(lambda x: ','.join(hits.get(x,['UNKNOWN'])))
c.to_csv('candidates_annotated.tsv',sep='\t',index=False)
"
```

This is where bAvd, the known DGR partner, came back unprompted.

The five unknown leads were written out for structure work:

```bash
python -c "
from Bio import SeqIO
want=['PP511443_00028','AY133112_00045','KP063903_00049','MZ422438_00210','PP511443_00034']
s={r.id:r for r in SeqIO.parse('candidates.faa','fasta')}
SeqIO.write([s[w] for w in want],'leads.faa','fasta')
"
```

HHpred, ESMFold and Foldseek were then run on their public web servers; nothing to
re-run from the shell. The ESMFold PDBs were downloaded by hand and renamed. Mean
pLDDT was read straight off the B-factor column:

```bash
awk '$1=="ATOM" && $3=="CA"{s+=$11;n++} END{printf "mean pLDDT %.0f\n", s/n*100}' \
  results/KP063903_00049_esmfold.pdb
```

## 7. Locus re-annotation and the TR/VR repeat check

Working directory: `~/phage-rt`

Fetch the DGR-locus genomes and re-call their genes, since INPHARED protein ids carry no
coordinates:

```bash
mkdir -p data/genomes results/loci_gff results/tr_check
for acc in AY133112 FN297812 KT898134 LC778250 OR438928 OR438929 OR438930; do
  efetch -db nuccore -id $acc -format fasta > data/genomes/${acc}.fna
done

for acc in AY133112 FN297812 KT898134 LC778250 OR438928 OR438929 OR438930; do
  prodigal -i data/genomes/${acc}.fna \
           -a results/loci_gff/${acc}.faa \
           -f gff -o results/loci_gff/${acc}.gff -q
done
```

Match the INPHARED candidate and RT onto those Prodigal calls with blastp, which is how
the locus coordinates were found:

```bash
seqkit grep -n -p "AY133112_00045" results/neighbours.faa > results/tr_check/cand1_query.faa
makeblastdb -in results/loci_gff/AY133112.faa -dbtype prot -out results/tr_check/AY133112_db
blastp -query results/tr_check/cand1_query.faa -db results/tr_check/AY133112_db \
       -outfmt "6 sseqid pident length evalue" -max_target_seqs 5
```

The repeat search itself is a self-alignment of a ~6 kb window with relaxed scoring. The
first attempt used a 2.7 kb cassette window and found nothing; widening the window to
6 kb is what found the TR/VR pair:

```bash
seqkit subseq -r 26500:32500 data/genomes/AY133112.fna > results/tr_check/AY133112_wide.fna

blastn -query results/tr_check/AY133112_wide.fna \
       -subject results/tr_check/AY133112_wide.fna \
       -word_size 7 -dust no -evalue 10 \
       -reward 1 -penalty -1 -gapopen 2 -gapextend 2 \
       -outfmt "6 qstart qend sstart send length pident mismatch" \
  | awk '$1 != $3 && $5 >= 50' > results/tr_check/AY133112_wide.tsv
```

Second opinion with a different algorithm:

```bash
blastn -task dc-megablast \
       -query results/tr_check/AY133112_wide.fna \
       -subject results/tr_check/AY133112_wide.fna \
       -evalue 10 -dust no \
       -outfmt "6 qstart qend sstart send length pident mismatch" \
  | awk '$1 != $3 && $5 >= 50' > results/tr_check/AY133112_dc.tsv
```

Full pairwise alignment, which is what the base-by-base adenine check was read from:

```bash
blastn -query results/tr_check/AY133112_wide.fna \
       -subject results/tr_check/AY133112_wide.fna \
       -word_size 7 -dust no -evalue 10 \
       -reward 1 -penalty -1 -gapopen 2 -gapextend 2 \
       -outfmt 0 > results/tr_check/AY133112_aln.txt
```

The same window and search over the other four loci:

```bash
accs=(FN297812 KT898134 LC778250 OR438928)
starts=(11087 35101 32901 28812)
ends=(15862 39882 37676 33587)
for i in 1 2 3 4; do
  acc=${accs[$i]}; s=${starts[$i]}; e=${ends[$i]}
  echo "=== $acc  window ${s}-${e}"
  seqkit subseq -r ${s}:${e} data/genomes/${acc}.fna > results/tr_check/${acc}_wide.fna
  blastn -query results/tr_check/${acc}_wide.fna \
         -subject results/tr_check/${acc}_wide.fna \
         -word_size 7 -dust no -evalue 10 \
         -reward 1 -penalty -1 -gapopen 2 -gapextend 2 \
         -outfmt "6 qstart qend sstart send length pident mismatch" \
    | awk '$1 != $3 && $5 >= 50'
done
```

Five DGR loci with a template/variable repeat pair.

## 8. Testing candidate #1

Working directory: `~/phage-rt`

Search the candidate family across all of INPHARED:

```bash
seqkit grep -rp "AY133112_00045" results/neighbours.faa > results/cand1_query.faa

mkdir -p results/family
mmseqs easy-search results/cand1_query.faa data/14Apr2025_vConTACT2_proteins.faa \
  results/family/cand1_hits.tsv results/family/tmp \
  -s 7.5 -e 1e-5 --max-seqs 5000 \
  --format-output "query,target,pident,alnlen,evalue,bits"
```

A persistent index was built as well, for repeat searching (this is the 4.7 GB file that
`.gitignore` keeps out):

```bash
mmseqs createdb data/14Apr2025_vConTACT2_proteins.faa results/family/inphared_db
mmseqs createindex results/family/inphared_db results/family/idx_tmp
```

Which genomes carry the candidate, and which of those have no RT:

```bash
cut -f2 results/family/cand1_hits.tsv | cut -d_ -f1 | sort -u > results/family/cand1_genomes.txt
```

Then pull every protein from the candidate-only genomes and ask whether any RT is there
at all, at a cutoff far more permissive than the gathering threshold:

```bash
awk -F, 'NR==FNR{g[$1];next} $2 in g {print $1}' \
  results/family/cand1_only.txt data/14Apr2025_vConTACT2_gene_to_genome.csv \
  > results/family/cand1_only_proteins.txt

seqkit grep -f results/family/cand1_only_proteins.txt \
  data/14Apr2025_vConTACT2_proteins.faa > results/family/cand1_only.faa

hmmsearch -E 1 --tblout results/family/cand1_only_rt.tbl \
  data/PF00078.hmm results/family/cand1_only.faa > /dev/null
grep -v "^#" results/family/cand1_only_rt.tbl | awk '{print $1, $5, $6}' | column -t
```

**Zero RTs in 2,057 proteins at `-E 1`. That is the result that rejected the candidate.**

Annotate those genomes and print the gene neighbourhood around the candidate in each,
which is the check that showed it stays beside the tail module:

```bash
hmmsearch --cut_ga --cpu 8 --tblout results/family/cand1_only_pfam.tbl \
  data/Pfam-A.hmm results/family/cand1_only.faa > /dev/null

for spec in MG592494:40 MG592501:42 MG592508:36 MG592514:40 MG592595:40 \
            PQ189333:46 PQ189357:7 PQ189364:45 PQ189375:7 PQ189377:45 PQ189381:46; do
  acc=${spec%%:*}; n=${spec##*:}
  printf "=== %s  cand#1 = %s_%05d ===\n" $acc $acc $n
  for i in $(seq $((n-4)) $((n+4))); do
    id=$(printf "%s_%05d" $acc $i)
    hit=$(awk -v q="$id" '$1==q {print $3; exit}' results/family/cand1_only_pfam.tbl)
    [ -z "$hit" ] && hit="(no Pfam hit)"
    if [ $i -eq $n ]; then printf "  %s  %s   <<< CAND#1\n" $id "$hit"
    else printf "  %s  %s\n" $id "$hit"; fi
  done
  echo
done
```

## 9. Strand and repeat check in the RT-free genomes

Working directory: `~/phage-rt`

The last check: are the RT-free genomes really the same architecture minus the RT, and do
they lack the TR/VR repeats too?

```bash
mkdir -p results/stranded
cd results/stranded
for acc in MG592494 MG592501 MG592508 MG592514 MG592595; do
  efetch -db nuccore -id $acc -format fasta > ${acc}.fna
done
seqkit stats *.fna
cd ~/phage-rt

# three of the five are the same sequence
seqkit seq -s results/stranded/MG592494.fna | md5
seqkit seq -s results/stranded/MG592514.fna | md5
seqkit seq -s results/stranded/MG592595.fna | md5

for acc in MG592494 MG592501 MG592508 MG592514 MG592595; do
  prodigal -i results/stranded/${acc}.fna \
           -a results/stranded/${acc}_prot.faa \
           -d results/stranded/${acc}_nuc.fna \
           -p meta -q
done

seqkit grep -rp "MG592494_00039" data/14Apr2025_vConTACT2_proteins.faa > results/stranded/q_target.faa
seqkit grep -rp "MG592494_00040" data/14Apr2025_vConTACT2_proteins.faa > results/stranded/q_cand.faa

makeblastdb -in results/stranded/MG592494_prot.faa -dbtype prot \
            -out results/stranded/MG592494_db > /dev/null
blastp -query results/stranded/q_cand.faa -db results/stranded/MG592494_db \
       -outfmt "6 qseqid sseqid pident length evalue" -max_target_seqs 3

seqkit subseq -r 25000:31000 results/stranded/MG592494.fna > results/stranded/MG592494_win.fna
blastn -query results/stranded/MG592494_win.fna -subject results/stranded/MG592494_win.fna \
  -word_size 7 -dust no -evalue 10 -reward 1 -penalty -1 -gapopen 2 -gapextend 2 \
  -outfmt "6 qstart qend sstart send length pident mismatch evalue" \
  | awk '$6 < 99.9' | sort -k8,8g | head -20
```

The `awk '$6 < 99.9'` drops the self-match, leaving only genuine repeat pairs.
