"""Draw the two README figures from the result tables.

Writes:
  figures/dgr_loci.svg          gene order around candidate #1, DGR loci vs RT-free genomes
  figures/presence_absence.svg  the 2x2 table that rejected the candidate

Run from the project root:  python scripts/make_figures.py
Inputs: results/candidate1_loci.txt and results/family/cand1_only_pfam.tbl
"""

import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOCI = os.path.join(ROOT, "results", "candidate1_loci.txt")
PFAM = os.path.join(ROOT, "results", "family", "cand1_only_pfam.tbl")
FIGS = os.path.join(ROOT, "figures")

# Candidate #1 gene number in each RT-free genome, as used in COMMANDS.md section 8.
RT_FREE = [("MG592494", 40), ("PQ189333", 46)]

# One representative per independent DGR locus. OR438928/29/30 are near-identical,
# and FN297812's candidate is 100% identical to AY133112's, so both are labelled.
DGR_ORDER = ["AY133112", "FN297812", "KT898134", "LC778250", "OR438928"]
DGR_NOTE = {
    "AY133112": "Vibrio phage VHML",
    "FN297812": "Vibrio phage VP58.5",
    "KT898134": "Aeromonas phage",
    "LC778250": "Aeromonas phage",
    "OR438928": "Pseudoalteromonas phage (+2 near-identical)",
}
RT_FREE_NOTE = {
    "MG592494": "no RT anywhere in the genome (+4 near-identical)",
    "PQ189333": "no RT anywhere in the genome",
}

# Colour by role. Anything structural or tail-related is one colour, because the
# point of the figure is that the candidate travels with that module.
COL_TARGET = "#e08a2e"   # CLec target (FGE-sulfatase)
COL_AVD = "#8d6fc4"      # bAvd accessory protein
COL_RT = "#cc3b3b"       # the reverse transcriptase
COL_CAND = "#2e9e5b"     # candidate #1
COL_STRUCT = "#4a7fb5"   # tail / baseplate / capsid / portal
COL_OTHER = "#c9ccd1"    # annotated, but not one of the above
COL_NONE = "#eceef1"     # no Pfam hit

STRUCTURAL = re.compile(
    r"tail|baseplate|capsid|portal|sheath|tube|TMP|tape_measure|GPW|GPD|Phage_base|"
    r"Tail_P2|HP1_Orf24|HP1_ORF34|TAC|Ig_J|SU10|P22_portal|gp49_66|Minor_tail|"
    r"BR0599|phiJL001",
    re.I,
)


def classify(pfam, is_rt, is_cand):
    if is_cand:
        return COL_CAND, "cand #1"
    if is_rt:
        return COL_RT, "RT"
    if pfam in ("", "-"):
        return COL_NONE, ""
    if "FGE-sulfatase" in pfam:
        return COL_TARGET, "target"
    if "bAvd" in pfam:
        return COL_AVD, "bAvd"
    if STRUCTURAL.search(pfam):
        return COL_STRUCT, "tail/struct"
    return COL_OTHER, ""


def parse_loci():
    """candidate1_loci.txt -> {accession: {offset_from_candidate: (pfam, is_rt)}}"""
    out = {}
    acc = None
    for line in open(LOCI):
        line = line.rstrip("\n")
        m = re.match(r"^=== RT (\w+)_(\d+)", line)
        if m:
            acc = m.group(1)
            out[acc] = {-1: ("", True)}  # RT sits one gene before the candidate
            continue
        m = re.match(r"^\s*([+-]\d+)\s+\S+\s+(.*?)(\s*<== CANDIDATE)?$", line)
        if m and acc:
            off_rt = int(m.group(1))
            pfam = m.group(2).strip()
            # re-base: offsets in the file are relative to the RT, the figure is
            # relative to the candidate, which is at RT+1
            out[acc][off_rt - 1] = (pfam, False)
    return out


def parse_rt_free():
    """cand1_only_pfam.tbl -> {accession: {offset_from_candidate: (pfam, False)}}"""
    best = {}
    for line in open(PFAM):
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) > 2:
            best.setdefault(p[0], p[2])  # first (best-scoring) hit per protein
    out = {}
    for acc, n in RT_FREE:
        row = {}
        for off in range(-5, 6):
            pid = f"{acc}_{n + off:05d}"
            row[off] = (best.get(pid, ""), False)
        out[acc] = row
    return out


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def gene_figure():
    dgr = parse_loci()
    free = parse_rt_free()
    offs = list(range(-5, 6))

    gw, gh, gap = 86, 34, 6           # gene box width, height, gap
    left, top = 300, 96               # room for row labels and the header
    rowgap = 46
    width = left + len(offs) * (gw + gap) + 40
    rows = len(DGR_ORDER) + len(RT_FREE)
    height = top + rows * rowgap + 150

    s = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Helvetica,Arial,sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="24" y="34" font-size="19" font-weight="600" fill="#1a1d21">'
        f'Gene order around candidate #1</text>',
        f'<text x="24" y="58" font-size="13" fill="#5b6168">'
        f'Each row is one genome, aligned on the candidate gene. '
        f'Boxes are consecutive genes; labels are the best Pfam hit.</text>',
    ]

    # offset scale
    for i, off in enumerate(offs):
        x = left + i * (gw + gap) + gw / 2
        lab = "cand" if off == 0 else f"{off:+d}"
        s.append(
            f'<text x="{x:.0f}" y="{top - 10}" font-size="11" fill="#8a9099" '
            f'text-anchor="middle">{lab}</text>'
        )

    y = top
    for group, accs, src in (
        ("DGR loci (RT present)", DGR_ORDER, dgr),
        ("Same family, no RT", [a for a, _ in RT_FREE], free),
    ):
        s.append(
            f'<text x="24" y="{y + 4}" font-size="12" font-weight="600" '
            f'fill="#1a1d21">{esc(group)}</text>'
        )
        y += 18
        for acc in accs:
            row = src.get(acc, {})
            note = DGR_NOTE.get(acc) or RT_FREE_NOTE.get(acc, "")
            s.append(
                f'<text x="36" y="{y + gh / 2 + 4:.0f}" font-size="13" '
                f'font-weight="600" fill="#1a1d21">{esc(acc)}</text>'
            )
            s.append(
                f'<text x="124" y="{y + gh / 2 + 4:.0f}" font-size="10.5" '
                f'fill="#8a9099">{esc(note)}</text>'
            )
            for i, off in enumerate(offs):
                x = left + i * (gw + gap)
                pfam, is_rt = row.get(off, ("", False))
                fill, short = classify(pfam, is_rt, off == 0)
                stroke = "#1a1d21" if off == 0 else "none"
                sw = 1.6 if off == 0 else 0
                s.append(
                    f'<rect x="{x}" y="{y}" width="{gw}" height="{gh}" rx="4" '
                    f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
                )
                text = short or (pfam.split(",")[0] if pfam not in ("", "-") else "")
                if text:
                    dark = fill in (COL_OTHER, COL_NONE)
                    colr = "#5b6168" if dark else "#ffffff"
                    fs = 9 if len(text) > 11 else 10
                    s.append(
                        f'<text x="{x + gw / 2}" y="{y + gh / 2 + 3.5:.0f}" '
                        f'font-size="{fs}" fill="{colr}" text-anchor="middle">'
                        f'{esc(text[:14])}</text>'
                    )
            y += rowgap
        y += 10

    # legend
    y += 2
    legend = [
        (COL_TARGET, "CLec target (FGE-sulfatase)"),
        (COL_AVD, "bAvd accessory"),
        (COL_RT, "reverse transcriptase"),
        (COL_CAND, "candidate #1 (91 aa)"),
        (COL_STRUCT, "tail / baseplate / capsid"),
        (COL_NONE, "no Pfam hit"),
    ]
    x = 24
    for fill, lab in legend:
        s.append(f'<rect x="{x}" y="{y - 10}" width="13" height="13" rx="3" fill="{fill}"/>')
        s.append(
            f'<text x="{x + 19}" y="{y}" font-size="11.5" fill="#5b6168">{esc(lab)}</text>'
        )
        x += 24 + len(lab) * 6.3
        if x > width - 260:
            x = 24
            y += 22
    y += 30

    for line in (
        "The candidate sits at 0 and the RT at -1 in all five DGR loci. bAvd is annotated "
        "at -2 in four of them; in AY133112 that gene",
        "carries stop codons and goes unannotated. A CLec target is annotated at -3 in "
        "three of the five; in the two Aeromonas loci",
        "none is annotated anywhere in the 21-gene window. The cassette order is conserved, "
        "but not every part of it is called in",
        "every genome.",
        "In genomes with no RT the candidate keeps its place beside the same structural "
        "genes. Its RT adjacency follows from where",
        "the cassette inserts, not from any partnership with the RT.",
    ):
        s.append(f'<text x="24" y="{y}" font-size="12" fill="#3c4147">{esc(line)}</text>')
        y += 19

    s.append("</svg>")
    return "\n".join(s)


def presence_figure():
    width, height = 660, 430
    cw, ch = 190, 96
    x0, y0 = 250, 150

    cells = [
        (0, 0, "7", "#2e9e5b", "DGR loci"),
        (1, 0, "137", "#8a9099", "RT, no candidate"),
        (0, 1, "29", "#cc3b3b", "candidate, no RT"),
        (1, 1, "~29,700", "#c9ccd1", "neither"),
    ]

    s = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Helvetica,Arial,sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="24" y="34" font-size="19" font-weight="600" fill="#1a1d21">'
        f'Candidate #1 against RT, across ~30,000 phage genomes</text>',
        f'<text x="24" y="58" font-size="13" fill="#5b6168">'
        f'Genome counts. A genuine RT accessory protein should leave the red cell empty.'
        f'</text>',
        f'<text x="{x0 + cw:.0f}" y="{y0 - 42}" font-size="13" font-weight="600" '
        f'fill="#1a1d21" text-anchor="middle">Candidate #1</text>',
    ]
    for j, lab in enumerate(("present", "absent")):
        s.append(
            f'<text x="{x0 + j * cw + cw / 2:.0f}" y="{y0 - 16}" font-size="12" '
            f'fill="#5b6168" text-anchor="middle">{lab}</text>'
        )
    for i, lab in enumerate(("RT present", "RT absent")):
        s.append(
            f'<text x="{x0 - 20}" y="{y0 + i * ch + ch / 2 + 4:.0f}" font-size="12.5" '
            f'font-weight="600" fill="#1a1d21" text-anchor="end">{lab}</text>'
        )

    for j, i, val, colr, note in cells:
        x = x0 + j * cw
        y = y0 + i * ch
        hot = colr in ("#2e9e5b", "#cc3b3b")
        s.append(
            f'<rect x="{x}" y="{y}" width="{cw - 8}" height="{ch - 8}" rx="6" '
            f'fill="{"#ffffff" if not hot else colr}" fill-opacity="{1 if hot else 1}" '
            f'stroke="{colr}" stroke-width="{2 if hot else 1.2}"/>'
        )
        s.append(
            f'<text x="{x + (cw - 8) / 2:.0f}" y="{y + 44}" font-size="27" '
            f'font-weight="600" fill="{"#ffffff" if hot else "#3c4147"}" '
            f'text-anchor="middle">{val}</text>'
        )
        s.append(
            f'<text x="{x + (cw - 8) / 2:.0f}" y="{y + 66}" font-size="11" '
            f'fill="{"#ffffff" if hot else "#8a9099"}" text-anchor="middle">'
            f'{esc(note)}</text>'
        )

    y = y0 + 2 * ch + 44
    for line in (
        "The 29 genomes in red carry the candidate with no RT beside it. Re-searched with "
        "PF00078 at -E 1, far more permissive",
        "than the gathering cutoff, all 2,057 of their proteins returned 0 RT hits, so the "
        "RT is genuinely absent rather than missed.",
        "They are different phage genera, so this is not one odd clade. The candidate is "
        "rejected as an RT accessory protein.",
    ):
        s.append(f'<text x="24" y="{y}" font-size="12" fill="#3c4147">{esc(line)}</text>')
        y += 19

    s.append("</svg>")
    return "\n".join(s)


if __name__ == "__main__":
    os.makedirs(FIGS, exist_ok=True)
    for name, svg in (("dgr_loci", gene_figure()), ("presence_absence", presence_figure())):
        path = os.path.join(FIGS, name + ".svg")
        with open(path, "w") as f:
            f.write(svg + "\n")
        print("wrote", os.path.relpath(path, ROOT))
