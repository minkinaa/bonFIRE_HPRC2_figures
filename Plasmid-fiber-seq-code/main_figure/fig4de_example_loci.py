"""Fig. 4d, e: FIRE and TF-footprint profiles at two example peaks, in the genome and on the plasmid.

Genomic tracks: HPRC reads carrying the exact driver (+) or non-driver (-) haplotype sequence of the peak.
Plasmid tracks: the four alleles (driver / non-driver haplotype, with / without the driver variant); dotted grey line
= FIRE in a length-matched plasmid backbone window. Each track shows the percentage of reads with a FIRE element
(red) or a 20-60 bp TF footprint (blue) over each base. Dotted vertical lines: sequence differences between the two
haplotypes, drawn in the tracks that carry the allele rarer among HPRC haplotypes (driver variant: the tracks that
carry it), coloured by that allele's base (grey = deletion). Grey band: the motif shown below as a JASPAR logo.
The haplotype tree, alignment and %FIRE heatmap above the tracks come from the HPRC haplotype analysis and are not
drawn here.
Inputs  data/example_loci.tsv, data/example_loci_tracks.tsv, data/example_loci_variants.tsv, data/MA*.meme
Outputs output/main_figure/fig4d.pdf, fig4e.pdf (+ .png)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import locus_tracks as lt  # noqa: E402
from plotstyle import COLORS, figure, overlay, save  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
ALLELE = {"genomic_driver": "driver_plus", "genomic_nondriver": "nondriver_minus", "plasmid_driver_plus": "driver_plus",
          "plasmid_driver_minus": "driver_minus", "plasmid_nondriver_plus": "nondriver_plus",
          "plasmid_nondriver_minus": "nondriver_minus"}
GENOMIC, PLASMID = list(ALLELE)[:2], list(ALLELE)[2:]

# panel d geometry in page points (from the final figure); panel e is the same, 229.03 pt to the right
TX0, TX1, FR_R = 101.75, 288.95, 291.91        # track x range, right edge of the frames
INS0, INS1 = 128.92, 278.92                    # the inserted peak sequence spans this x range
TOP = 523.46                                   # top of the first genomic track


def panel(locus, tracks, variants):
    dx = 0 if locus.panel == "d" else 229.03
    fig = figure(234, 228)
    ov = overlay(fig, 76 + dx, 504)
    tx0, tx1, fr_r, ins0, ins1 = TX0 + dx, TX1 + dx, FR_R + dx, INS0 + dx, INS1 + dx
    sc = (ins1 - ins0) / locus.insert_length_bp
    X = lambda bp: (ins0 + ins1) / 2 + np.asarray(bp) * sc       # bp from the insert centre -> page x
    band = (X(locus.band_from_bp), X(locus.band_to_bp))

    def vlines(name):
        """Variant lines in this track: the driver variant where the track carries it; a background difference
        where the track's haplotype carries the allele rarer among HPRC haplotypes."""
        hap = "driver" if "_driver" in name else "nondriver"
        plus = ALLELE[name].endswith("_plus")
        out = []
        for v in variants.itertuples():
            if v.driver_variant:
                show, base = plus, v.driver_hap_allele
            else:
                show = v.rarer_on == hap
                base = v.driver_hap_allele if hap == "driver" else v.nondriver_hap_allele
            if show:
                out.append((X(v.bp), lt.BASE[base]))
        return out

    def draw(top, name):
        t = tracks[tracks.track == name]
        lt.track(ov, top, tx0, tx1, X(t.bp), t.fire_pct, t.footprint_pct, locus.y_max_pct, [band], vlines(name),
                 t.backbone_fire_pct.iloc[0] if name.startswith("plasmid") else None, ALLELE[name])

    for k, name in enumerate(GENOMIC):
        draw(TOP + k * lt.TRACK_DY, name)
    g_bot = TOP + lt.TRACK_DY + lt.TRACK_H
    lt.frame(ov, "Genomic", tx0, fr_r, TOP - lt.FR_TOP, g_bot + lt.FR_BOT_G)
    lt.key(ov, 160.25 + dx, 187.75 + dx, TOP - lt.FR_TOP)
    a = g_bot + lt.FR_BOT_G + 2
    lt.arrow(ov, ins0, ins1, a, "Inserted FIRE peak sequence")
    p_top = a + 8 + 4.7 + lt.FR_TOP
    for k, name in enumerate(PLASMID):
        draw(p_top + k * lt.TRACK_DY, name)
    p_bot = p_top + 3 * lt.TRACK_DY + lt.TRACK_H
    lt.frame(ov, "Plasmid", tx0, fr_r, p_top - lt.FR_TOP, p_bot + lt.FR_BOT_P)
    ov.text(86.17 + dx, (TOP + p_bot) / 2, "Reads with FIRE / TF footprint (%)", fontsize=5.5, rotation=90,
            rotation_mode="anchor", ha="center", va="baseline")
    ay = p_bot + lt.FR_BOT_P + 3.0             # bp axis, 0 = centre of the inserted peak sequence
    lt.axis(ov, ay, tx0, tx1, [(X(v), v) for v in (-100, 0, 100)], unit_x=tx1 + 6)

    # motif logo (JASPAR) over the driver (+) and non-driver (-) sequences
    m = lt.read_meme(DATA / f"{locus.jaspar_id}.meme")
    if locus.motif_strand == "-":
        m = m[::-1, ::-1]                      # reverse complement: ACGT columns reversed = TGCA
    rows = [locus.logo_driver_plus, locus.logo_nondriver_minus]
    n = len(rows[0])
    cols = [c for c in range(locus.logo_first_motif_column, n) if rows[0][c] != "-"][:len(m)]
    diff = [c for c in range(n) if rows[0][c] != rows[1][c]]
    fx0 = (tx0 + fr_r) / 2 - lt.box_width(n, icons=True) / 2
    top = ay + 14
    xr, _ = lt.motif_box(ov, top, fx0, rows, m, cols, locus.motif, icons=["driver_plus", "nondriver_minus"],
                         vbox=diff)
    lt.wedge(ov, band, p_bot, xr, top)
    save(fig, "main_figure", f"fig4{locus.panel}")


loci = pd.read_csv(DATA / "example_loci.tsv", sep="\t")
tr = pd.read_csv(DATA / "example_loci_tracks.tsv", sep="\t")
va = pd.read_csv(DATA / "example_loci_variants.tsv", sep="\t")
for locus in loci.itertuples():
    panel(locus, tr[tr.panel == locus.panel], va[va.panel == locus.panel])
