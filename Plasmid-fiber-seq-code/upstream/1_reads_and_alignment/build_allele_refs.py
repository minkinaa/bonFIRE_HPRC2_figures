#!/usr/bin/env python3
"""Realign step 1: one full-plasmid reference per designed allele (oligo).

Contig = corrected backbone + the oligo's insert, opened at the NotI cut. Same construction and rotation as
the per-locus superset contigs (scripts/build_superset_refs.py): the corrected backbone
(output/refs/corrected_backbone.fasta) ends with ARM_LEFT and starts with ARM_RIGHT, so backbone + insert is
the circular construct; the plasmid is linearized at NotI, so reads start and end at the contig ends.
Contig name = the oligo order_name. Byte-identical constructs would be collapsed into one contig (none exist
in this library; the script checks).

Also writes a near-neighbour table: for each allele, alleles of OTHER loci whose inserts align to it
(minimap2 all-vs-all of the designed inserts), used as extra candidates when scoring an assignment.

Outputs output/realign/refs/{alleles.fa, allele_index.tsv, inserts.fa, neighbours.tsv}
"""
from __future__ import annotations

import collections
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as cfg  # noqa: E402
import stage0_triage as T  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/realign/refs"
MM2 = "/gscratch/stergachislab/install_dir/smrtlink/smrtcmds/bin/minimap2"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    bb = T.read_fasta(cfg.REFS / "corrected_backbone.fasta")["backbone_corrected"].upper()
    cut = json.loads((cfg.REFS / "corrected_backbone.json").read_text())["noti_cut_0based"]
    al, ar = cfg.SELECTED_ARM_LEFT, cfg.SELECTED_ARM_RIGHT
    assert bb.endswith(al) and bb.startswith(ar)
    pool = {n: s.upper() for n, s in T.read_fasta(cfg.POOL_AMPLICON_FASTA).items()}
    names = pd.read_csv(cfg.LOCUS_MAP_TSV, sep="\t").set_index("order_name")
    excl = json.load(open(ROOT / "output/refs/excluded_loci.json"))

    by_seq: dict[str, list[str]] = collections.defaultdict(list)
    for n, s in pool.items():
        assert s.startswith(al) and s.endswith(ar), n
        by_seq[s[len(al):len(s) - len(ar)]].append(n)
    rows = []
    with open(OUT / "alleles.fa", "w") as fa, open(OUT / "inserts.fa", "w") as fi:
        for ins, members in sorted(by_seq.items(), key=lambda kv: sorted(kv[1])[0]):
            members = sorted(members)
            contig = members[0] if len(members) == 1 else "IDENT__" + "__".join(members)
            construct = bb + ins
            rot = construct[cut:] + construct[:cut]
            start = len(bb) - cut
            assert rot[start - len(al):start] == al and rot[start + len(ins):start + len(ins) + len(ar)] == ar
            fa.write(f">{contig}\n" + "\n".join(rot[i:i + 80] for i in range(0, len(rot), 80)) + "\n")
            fi.write(f">{contig}\n{ins}\n")
            m = names.loc[members[0]]
            rows.append(dict(contig=contig, oligos=",".join(members), n_oligos=len(members), peak_id=m.peak_id,
                             role=m.role, insert_start=start, insert_end=start + len(ins), insert_len=len(ins),
                             contig_len=len(rot), arm_l_start=start - len(al), arm_r_end=start + len(ins) + len(ar),
                             blocklisted=m.peak_id in excl["excluded_blocklist"],
                             low_comparable=m.peak_id in excl["excluded_low_comparable"]))
    idx = pd.DataFrame(rows)
    idx.to_csv(OUT / "allele_index.tsv", sep="\t", index=False)

    # near neighbours among inserts (other loci only)
    paf = OUT / "inserts_all_vs_all.paf"
    with open(paf, "w") as fh:
        subprocess.run([MM2, "-x", "sr", "-c", "--secondary=yes", "-N", "200", "-p", "0.3", "-t", "4",
                        str(OUT / "inserts.fa"), str(OUT / "inserts.fa")], stdout=fh, stderr=subprocess.DEVNULL,
                       check=True)
    locus = idx.set_index("contig").peak_id
    nb = collections.defaultdict(set)
    for line in open(paf):
        f = line.split("\t")
        q, t, alen = f[0], f[5], int(f[10])
        if alen >= 40 and locus[q] != locus[t]:
            nb[q].add(t)
            nb[t].add(q)
    with open(OUT / "neighbours.tsv", "w") as fh:
        fh.write("contig\tn_neighbours\tneighbours\n")
        for c in idx.contig:
            fh.write(f"{c}\t{len(nb[c])}\t{','.join(sorted(nb[c]))}\n")
    n_nb = pd.Series({c: len(nb[c]) for c in idx.contig})
    print(f"contigs {len(idx):,} (identical-design groups {int((idx.n_oligos > 1).sum())}), "
          f"loci {idx.peak_id.nunique():,}, contig length {idx.contig_len.min()}-{idx.contig_len.max()}, "
          f"insert start {idx.insert_start.unique().tolist()}")
    print(f"alleles with >=1 other-locus neighbour: {(n_nb > 0).sum():,}; neighbours per allele max {n_nb.max()}")


if __name__ == "__main__":
    main()
