#!/bin/bash
#SBATCH --job-name=realign
#SBATCH --account=stergachislab
#SBATCH --partition=cpu-g2
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=output/realign/logs/realign_%j.out
# Realign step 3: all 7,411,532 plasmid reads -> one reference per allele -> assign/tag -> nucleosomes + FIRE.
#
#   1. pbmm2 HIFI against the pooled 6,000 allele contigs (unsorted: a read's records stay adjacent)
#   2. assign.py: locus/allele by insert-window scoring, structure class -> ledger
#   3. tag_bam.py: tags onto records; reads whose best allele differs from their contig are set aside
#   4. those reads re-aligned to their own allele contig alone, re-assigned, tagged, put back in the pooled frame
#   5. merge, sort, ft add-nucleosomes, ft fire (no --fire-filter, as pass2), index, FIRE bed
#   6. ledger check: one primary-or-unmapped record per input read
set -euo pipefail
ROOT=/mmfs1/gscratch/stergachislab/bmallo/large_home/projects/HPRC_driver_variants
cd "$ROOT"
PBMM2=/mmfs1/home/bmallo/miniconda3/bin/pbmm2
SAM=/gscratch/stergachislab/install_dir/smrtlink/smrtcmds/bin/samtools
FT=/mmfs1/gscratch/stergachislab/bin/fibertools-rs/ft-wrapper.sh
PY=/mmfs1/home/bmallo/miniconda3/envs/general/bin/python
T=${T:-32}
export O=${O:-output/realign}          # smoke test: O=<dir> IN=<bam> N_IN=<n> T=4
W=$O/work
mkdir -p "$W/re"
export IN=${IN:-output/realign/plasmid_reads.bam}
REF=output/realign/refs/alleles.HIFI.mmi
export N_IN=${N_IN:-7411532}
log() { echo "[realign] $(date +%H:%M:%S) $*" >&2; }

log "1. pooled alignment"
"$PBMM2" align --preset HIFI --unmapped -N 20 -j $T --log-level WARN "$REF" "$IN" $W/pooled.aln.bam

log "2. assign"
$PY scripts/realign/assign.py $W/pooled.aln.bam --tsv $W/ledger.pass1.tsv.gz --threads $T

log "3. tag"
$PY scripts/realign/tag_bam.py $W/pooled.aln.bam $W/ledger.pass1.tsv.gz $W/pooled.tagged.bam \
    --reassigned $W/reassigned.tsv

log "4. re-align $(wc -l < $W/reassigned.tsv) reassigned reads to their own allele"
$PY - <<'PY'
import collections, os, pysam
W = os.environ["O"] + "/work"
tgt = dict(l.rstrip("\n").split("\t") for l in open(f"{W}/reassigned.tsv"))
src = pysam.AlignmentFile(os.environ["IN"], "rb", check_sq=False, threads=8)
outs = {}
for r in src:
    c = tgt.get(r.query_name)
    if c is None:
        continue
    if c not in outs:
        outs[c] = pysam.AlignmentFile(f"{W}/re/{c}.unaln.bam", "wb", template=src)
    outs[c].write(r)
for o in outs.values():
    o.close()
open(f"{W}/re/contigs.txt", "w").write("\n".join(outs) + "\n")
print("contigs", len(outs), "reads", len(tgt))
PY
: > $W/re/aln_list.txt
while read -r c; do
  [[ -z $c ]] && continue
  "$SAM" faidx output/realign/refs/alleles.fa "$c" > "$W/re/$c.fa"
  "$PBMM2" align --preset HIFI --unmapped -j 4 --log-level WARN "$W/re/$c.fa" "$W/re/$c.unaln.bam" "$W/re/$c.aln.bam"
  echo "$W/re/$c.aln.bam" >> $W/re/aln_list.txt
done < $W/re/contigs.txt
if [[ -s $W/re/aln_list.txt ]]; then
  "$SAM" cat -o $W/re.aln.bam -b $W/re/aln_list.txt
  $PY scripts/realign/assign.py $W/re.aln.bam --tsv $W/ledger.pass2.tsv.gz --threads 8
  $PY scripts/realign/tag_bam.py $W/re.aln.bam $W/ledger.pass2.tsv.gz $W/re.tagged.bam \
      --reassigned $W/reassigned.pass2.tsv --header-from $W/pooled.aln.bam
  log "reads still pointing elsewhere after re-alignment: $(wc -l < $W/reassigned.pass2.tsv) (dropped, listed)"
fi

log "5. final ledger"
$PY - <<'PY'
import os, pandas as pd
W = os.environ["O"] + "/work"
l1 = pd.read_csv(f"{W}/ledger.pass1.tsv.gz", sep="\t", keep_default_na=False, dtype=str)
parts = [l1[l1.reassigned != "1"].assign(realigned="0")]
try:
    l2 = pd.read_csv(f"{W}/ledger.pass2.tsv.gz", sep="\t", keep_default_na=False, dtype=str)
    parts.append(l2.assign(realigned="1"))
except FileNotFoundError:
    pass
led = pd.concat(parts, ignore_index=True)
assert led.read_name.is_unique and len(led) == len(l1) == int(os.environ["N_IN"]), (len(led), len(l1))
led.to_csv(os.environ["O"] + "/read_ledger.tsv.gz", sep="\t", index=False)
print(led.structure.value_counts().to_dict()); print(led.status.value_counts().to_dict())
PY

log "6. merge, sort, nucleosomes, FIRE"
"$SAM" merge -f -@ 8 -o $W/merged.bam $W/pooled.tagged.bam $( [[ -s $W/re.tagged.bam ]] && echo $W/re.tagged.bam )
"$SAM" sort -@ 16 -m 3G -o $W/sorted.bam $W/merged.bam
"$FT" add-nucleosomes -t $T $W/sorted.bam $W/nuc.bam 2> $W/ft_nuc.log
"$FT" fire -t $T $W/nuc.bam $W/fire.bam 2> $W/ft_fire.log   # per-read "no msp" warnings
"$SAM" sort -@ 16 -m 3G -o $O/plasmid.alleles.fire.bam $W/fire.bam
"$SAM" index -@ 8 $O/plasmid.alleles.fire.bam
"$FT" fire -t $T --extract --all $O/plasmid.alleles.fire.bam $O/plasmid.alleles.fire.bed 2>> $W/ft_fire.log

n_prim=$("$SAM" view -c -@ 8 -F 0x900 $O/plasmid.alleles.fire.bam)
n_drop=$( [[ -s $W/reassigned.pass2.tsv ]] && wc -l < $W/reassigned.pass2.tsv || echo 0)
log "primary+unmapped records: $n_prim; dropped after re-alignment: $n_drop; input: $N_IN"
[[ $((n_prim + n_drop)) -eq $N_IN ]] || { log "FAIL read ledger does not close"; exit 1; }
"$SAM" idxstats $O/plasmid.alleles.fire.bam > $O/plasmid.alleles.fire.idxstats.tsv
log "done -> $O/plasmid.alleles.fire.bam"
