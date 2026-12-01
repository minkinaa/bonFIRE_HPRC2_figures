#!/usr/bin/env python3
"""Motif databases and motif-dependent output folders for the plasmid Fiber-seq motif analyses: the one place to
change the database version (user 2026-11-19: "replace the klone version of v12 with v14 moving forward").

Default (from 2026-11-19): HOCOMOCO v14 H14CORE (primary) + JASPAR 2026 CORE vertebrates non-redundant (cross-check),
installed with SOURCE.txt and md5s under /gscratch/stergachislab/bmallo/large_home/data/annotations/motifs/.
The previous databases (HOCOMOCO v12 H12CORE + JASPAR 2024) stay in archive/2026-09-29_pre_realign/output/motifs/db/.

Every motif-dependent output goes to a folder with the version tag (motif_screen_v14, motif_footprint_v14, ...), so a
version change never overwrites earlier outputs. Inputs that do not depend on the motif database (FiberHMM BAMs,
HEK293T TPM, GTEx, the HPRC slices) are read from where they already are.

Set MOTIF_DB_VERSION=v12 only to check that the scripts reproduce the logged v12 numbers; it writes to *_v12check
folders, never to the original v12 outputs.

Usage in a script:  import motif_db as mdb;  mdb.DBS["HOCOMOCO"], mdb.MOTIF_SCREEN, mdb.model("CTCF"), ...
"""
from __future__ import annotations

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PB = ROOT / "output/plasmid_background"
MOTIF_ROOT = Path("/gscratch/stergachislab/bmallo/large_home/data/annotations/motifs")
ARCHIVE_DB = ROOT / "archive/2026-09-29_pre_realign/output/motifs/db"

RELEASES = {
    "v14": {"label": "HOCOMOCO v14 (H14CORE) + JASPAR 2026", "collection": "H14CORE", "hocomoco": "v14",
            "jaspar": "2026", "tag": "_v14",
            "hocomoco_meme": MOTIF_ROOT / "hocomoco_v14/H14CORE.meme",
            "hocomoco_annotation": MOTIF_ROOT / "hocomoco_v14/H14CORE_annotation.jsonl",
            "jaspar_meme": MOTIF_ROOT / "jaspar_2026/JASPAR2026_CORE_vertebrates_non-redundant.meme"},
    "v12": {"label": "HOCOMOCO v12 (H12CORE) + JASPAR 2024", "collection": "H12CORE", "hocomoco": "v12",
            "jaspar": "2024", "tag": "_v12check",
            "hocomoco_meme": ARCHIVE_DB / "H12CORE.meme",
            "hocomoco_annotation": ARCHIVE_DB / "H12CORE_annotation.jsonl",
            "jaspar_meme": ARCHIVE_DB / "JASPAR2024_CORE_vertebrates_non-redundant.meme"},
}
VERSION = os.environ.get("MOTIF_DB_VERSION", "v14")
assert VERSION in RELEASES, VERSION
_R = RELEASES[VERSION]
LABEL, COLLECTION, TAG = _R["label"], _R["collection"], _R["tag"]
HOCOMOCO_MEME, HOCOMOCO_ANNOTATION, JASPAR_MEME = _R["hocomoco_meme"], _R["hocomoco_annotation"], _R["jaspar_meme"]
DBS = {"HOCOMOCO": HOCOMOCO_MEME, "JASPAR": JASPAR_MEME}

# motif-independent inputs (unchanged by a database switch)
GTEX = ARCHIVE_DB / "GTEx_v8_gene_median_tpm.gct.gz"
FP_INPUT = PB / "motif_footprint"            # reads.*.fp.bam (s60 / s61), hek293t_tpm.tsv (s81)

# motif-dependent outputs (version-tagged folders)
MOTIF_SCREEN = PB / f"motif_screen{TAG}"          # s23
MOTIF_FOOTPRINT = PB / f"motif_footprint{TAG}"    # s62-s65, s74, s75, s77, s78 (+ figure/), s82, s83
MOTIF_NULL = PB / f"motif_null{TAG}"              # s84, s85
PANEL_H = PB / f"panel_h{TAG}"                    # s102
CTCF_CLEAN = PB / f"ctcf_clean_sites{TAG}"        # s98, s99
EXAMPLES = PB / f"examples{TAG}"                  # s11, s32
SUPP_HEK = PB / f"supplement_hek{TAG}"            # s24 (v12 original: figure/supplement_hek)
FIGURE = MOTIF_FOOTPRINT / "figure"               # figures and their tables
WALKTHROUGH = FIGURE / "walkthrough"              # previews that went to output/walkthrough/ under v12


def model(tf: str, subtype: int = 0) -> str:
    """HOCOMOCO model name of this release for a TF and subtype, e.g. model('CTCF') -> 'CTCF.H14CORE.0.P.B'."""
    pre = f"{tf}.{COLLECTION}.{subtype}."
    hits = [line.split()[1] for line in open(HOCOMOCO_MEME) if line.startswith("MOTIF") and line.split()[1].startswith(pre)]
    assert len(hits) == 1, (tf, subtype, hits)
    return hits[0]


def annotation():
    """Yield the parsed HOCOMOCO annotation records of this release (same schema in v12 and v14)."""
    with open(HOCOMOCO_ANNOTATION) as f:
        for line in f:
            yield json.loads(line)


def v12_check(label: str, value, v12_value) -> None:
    """Numbers asserted against the logged v12 run: asserted under v12, printed (old -> new) under any other release."""
    if VERSION == "v12":
        assert value == v12_value, (label, value, v12_value)
    elif value != v12_value:
        print(f"[motif_db] {label}: v12 {v12_value} -> {VERSION} {value}", flush=True)


def ensure_dirs() -> None:
    for d in (MOTIF_SCREEN, MOTIF_FOOTPRINT, FIGURE, WALKTHROUGH, MOTIF_NULL, PANEL_H, CTCF_CLEAN, EXAMPLES, SUPP_HEK):
        assert d.name.endswith(TAG) or d.parent.name.endswith(TAG) or d.parent.parent.name.endswith(TAG), d
    for d in (MOTIF_SCREEN, MOTIF_FOOTPRINT, FIGURE, WALKTHROUGH, MOTIF_NULL, PANEL_H):
        d.mkdir(parents=True, exist_ok=True)


if __name__ == "__main__":
    print(f"motif database release {VERSION}: {LABEL}")
    for k, v in DBS.items():
        print(f"  {k}: {v}")
    print(f"  annotation: {HOCOMOCO_ANNOTATION}\n  outputs tagged '{TAG}', e.g. {MOTIF_SCREEN}")
    print(f"  CTCF model: {model('CTCF')}; CTCFL model: {model('CTCFL')}")
