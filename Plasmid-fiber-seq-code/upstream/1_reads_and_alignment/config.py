#!/usr/bin/env python3
"""Every threshold used by the plasmid Fiber-seq oligo library design.

No magic numbers live in the other modules; if a value matters, it is here.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONSTRUCT_TSV = ROOT / "plasmid_constructs_ge50bp.tsv"
BACKBONE_GB = ROOT / "pGL4.11c_SV40.gb"
OUT = ROOT / "output"
FIGURES = OUT / "figures"
ASSEMBLED = OUT / "assembled_constructs"
CACHE = ROOT / ".cache"

# --- Twist Oligo Pools (DOC-001054 REV 12, DOC-4060 REV 1.0) ---
# 350 nt is the current product cap and is settled. The stale public web FAQ says
# 300; that figure applies to Cloned Oligo Pools, which reserve 50 nt for their own
# handles and which we are not using.
MAX_OLIGO_LEN = 350
MAX_HOMOPOLYMER = 14  # hard rule: reject a run >= this length
CCDB_FRAGMENT = "ATGCAGTTTAAGGTTTACACCTAT"  # ccdB N-terminus, asserted absent
GC_FLAG_RANGE = (0.35, 0.65)  # advisory only -- flag, never drop
MIN_POOL_SIZE = 2
# The ordering platform rejects sequence names longer than this. The full identity lives
# in oligo_name_map.tsv; the ordered name only has to be unique and traceable back to it.
MAX_ORDER_NAME_LEN = 32

# --- Oligo architecture ---
# ARM_LEN is the Gibson homology overlap, taken from native backbone sequence either
# side of the double digest. The PCR primer is a sub-window anchored at the OUTER edge
# of the arm with its 3' end sliding inward: extension copies the rest of the arm off
# the template, so the full overlap survives at any primer length. That decouples Tm
# and 3'-clamp tuning from the fixed cut position.
#
# 28 is the only length in 20-30 that yields an enzyme pair with zero hard violations
# (BglII/KpnI). It costs 13 groups at cascade step 3 versus 25, but the budget trim is
# binding either way, so the delivered library is still exactly MAX_OLIGOS.
ARM_LEN = 28
ARM_LEN_SURVIVAL_CURVE = (15, 20, 25, 28, 30)
PRIMER_LEN_RANGE = (18, 28)

# --- Constant-sequence (arm / primer) acceptance criteria ---
PRIMER_TM_RANGE = (62.0, 64.0)
PRIMER_TM_DELTA_MAX = 1.0
PRIMER_GC_RANGE = (0.45, 0.55)
PRIMER_MAX_RUN = 3
HAIRPIN_DG_MIN = -3.0  # kcal/mol, worse (more negative) is a fail
DIMER_DG_MIN = -5.0
# A structure whose own Tm is far below the anneal temperature does not form in the
# reaction regardless of its 37 C dG, so both are reported and this is the cutoff
# used to downgrade a dG failure to a warning.
ANNEAL_TEMP = 60.0
STRUCTURE_TM_TOLERANCE = 10.0
INTERNAL_PRIMING_SUFFIX = 12  # 3'-end length screened against every insert

# --- Plasmid Fiber-seq / linearization ---
NOTI_SITE = "GCGGCCGC"  # palindromic: a forward-strand scan is sufficient
MIN_NOTI_INSERT_DISTANCE = 250
EXPECTED_NOTI_COUNT = 1

# --- Budget and trimming ---
MAX_OLIGOS = 6000
TRIM_STRATEGY = "hybrid"  # one of: risk, beta, hybrid
HYBRID_GC_GATE = 0.68  # hard-drop groups whose worst member exceeds this GC
RISK_HOMOPOLYMER_FLOOR = 8  # secondary score counts run length above this
RISK_DINUCLEOTIDE_FLOOR = 12  # tertiary score counts dinuc repeat above this

# --- Library composition ---
# Single pool per the user's decision. Flipping this to True splits by allele state
# and removes ~2,769 of the 3,453 one-base-apart chimera-sensitive pairs.
POOL_SPLIT = False
DROP_NON_CHROMOSOMAL = True
CHROMOSOMAL_PREFIX = "chr"

# --- Backbone / cloning ---
# Candidate linearization enzymes, restricted to the intact pGL4 MCS. The search in
# arms.py picks the pair; these are the ones it is allowed to consider.
# The design resolved by the arms.py search, pinned so the pipeline is deterministic
# and the tests do not re-derive it. run_pipeline.py asserts the search still returns
# exactly this, so the pin cannot drift away from the criteria that justified it.
SELECTED_LEFT_ENZYME = "SmaI"
SELECTED_RIGHT_ENZYME = "KpnI"
SELECTED_ARM_LEFT = "GCTTACTTAGATCGCAGATCTCGAGCCC"
SELECTED_ARM_RIGHT = "CGGCCAGTTAGGCCAGAGAAATGTTCTG"
SELECTED_PRIMER_LEN = 26
# NEB standardized SmaI (R0141) to a 37 C incubation in August 2022, so SmaI + KpnI-HF
# is a single-tube 37 C double digest in rCutSmart, where both are 100% active. SmaI
# retains ~50% of its 25 C activity at 37 C, which is compensated with units/time.
#
# Use KpnI-HF (R3142), NOT native KpnI (R0142): native KpnI is only 50% active in
# rCutSmart and shows star activity from as little as 4 units in it, whereas KpnI-HF
# needs >=250 units. Star activity would cut the backbone at unintended sites.
#
# SrfI cuts at the identical position and yields byte-identical arms, so it remains a
# drop-in substitute, but it is no longer needed to get a 37 C double digest.
SELECTED_RIGHT_ENZYME_ISOFORM = "KpnI-HF"
SELECTED_LEFT_ENZYME_ALT = "SrfI"
DIGEST_BUFFER = "rCutSmart"
DIGEST_TEMP_C = 37
SMAI_ACTIVITY_AT_37C = 0.50

# --- Digest reaction, at bench scale ---
# Sized to the plasmid actually on hand. At 75% cleanup recovery this still yields several
# times the vector mass the assembly step consumes (see NEBUILDER_LIBRARY_RXNS below), so a
# failed assembly never forces a re-digest and a fresh completeness validation (section 3's
# no-insert control is the only check that exists for that failure mode) -- just with less
# spare margin than a larger prep would give.
DIGEST_PLASMID_UG = 2
# Reaction volume is derived, not fixed, so it scales with DIGEST_PLASMID_UG rather than
# needing a second literal kept in sync by hand. DIGEST_TARGET_NG_UL holds the DNA
# concentration constant across that scaling; the glycerol ceiling (ENZYME_VOLUME_MAX_FRAC
# below) is what actually bounds how small the reaction can go, since enzyme volume also
# scales with DIGEST_PLASMID_UG and their ratio is scale-invariant.
DIGEST_TARGET_NG_UL = 50
DIGEST_RXN_UL = round(DIGEST_PLASMID_UG * 1000 / DIGEST_TARGET_NG_UL)
ENZYME_STOCK_U_UL = 20  # SmaI R0141 and KpnI-HF R3142 both ship at 20,000 U/mL -- check the vial
# SmaI's unit is defined at 25 C; KpnI-HF's at 37 C. The digest runs at 37 C, so SmaI is not
# delivering its nominal unit under the reaction's own conditions -- hence double the
# units/ug relative to KpnI-HF, not a different margin philosophy.
DIGEST_LEFT_U_PER_UG = 20
DIGEST_RIGHT_U_PER_UG = 10
ENZYME_VOLUME_MAX_FRAC = 0.10
DIGEST_TIME_MIN = 60
# NEB recommends dropping to 25 C for SmaI digests extended past 1 h rather than pushing
# 37 C for hours.
DIGEST_EXTENDED_TEMP_C = 25
DIGEST_CLEANUP_RECOVERY = 0.75  # typical spin-column/SPRI recovery; states expected yield only

# SmaI and SrfI cut blunt at the same central position (SrfI's GCCCGGGC contains
# SmaI's CCCGGG), so they are interchangeable here; SmaI is the cheaper, more widely
# stocked enzyme. XmaI recognizes the same site but cuts 2 bp to the left.
MCS_ENZYMES = ("HindIII", "BglII", "XhoI", "SrfI", "SmaI", "XmaI", "NheI", "MluI",
               "SacI", "KpnI")
# Sites closer than this interfere with each other's binding, so a nominally valid
# pair like SrfI/NheI (3 bp apart) is not cuttable in practice.
MIN_EXCISION_BP = 20
MAX_EXCISION_BP = 200

# --- Assembly sampling / verification ---
N_SAMPLED_CONSTRUCTS = 20
RANDOM_SEED = 20260803

# --- Thermodynamics (house convention, design_barcode_backbone_v2.py) ---
TM_NN_PARAMS = dict(dnac1=250, dnac2=250, Na=50, Mg=1.5)
# primer3 under its own defaults is the accept/reject authority for the Tm window.
# The same conditions as TM_NN_PARAMS are also reported, because most of the apparent
# primer3-vs-Biopython disagreement is salt, not sequence.
PRIMER3_PCR_CONDITIONS = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=250)
TM_DISAGREEMENT_REPORT = 1.0  # report if primer3 and Bio.SeqUtils differ by more

# --- Motif screening ---
JASPAR_URL = (
    "https://jaspar.elixir.no/download/data/2024/CORE/"
    "JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"
)
JASPAR_CACHE = CACHE / "jaspar_core_vertebrates.txt"
MOTIF_SCORE_THRESHOLD = 0.85  # fraction of the max possible PSSM score
MOTIF_TIMEOUT_SEC = 60

# Fallback panel used only if JASPAR cannot be fetched. Regexes, both strands.
CORE_MOTIF_PANEL = {
    "TATA-box": "TATAAA",
    "GC-box/SP1": "GGGCGG|CCGCCC",
    "CAAT-box": "CCAAT",
    "E-box": "CACGTG",
    "AP-1": "TGA[CG]TCA",
    "CREB": "TGACGTCA",
    "NF-kB": "GGG[AG][ACGT]{2}[CT][CT]CC",
    "ETS": "[AC]GGAA[GA]",
    "RUNX": "TGTGGT|ACCACA",
    "CTCF-core": "CCCTC[CT][AC]G[ACGT]GG",
    "OCT": "ATGCAAAT",
    "YY1": "AAGATGGCGG",
}

# --- Wet lab (Twist DOC-4045 resuspension, DOC-4060 amplification) ---
# The tube is in hand. TWIST_DELIVERED_NG is the vendor spec-sheet total for THIS tube,
# measured before resuspension -- not a Qubit reading on the stock, so the protocol still
# requires the stock to be re-quantified before input volumes are set. Every downstream
# quantity is sized against this number rather than against a vendor protocol's nominal
# figures: a 20 ng reaction would consume nearly a quarter of the library.
TWIST_DELIVERED_NG = 87
# The contractual floor, kept as the COMPARATOR the delivery is measured against, no longer
# as the basis of the budget. 87 ng is ~0.176 fmol/oligo, i.e. ~88% of this figure -- a real
# shortfall worth raising with Twist, but not one that changes any decision below.
TWIST_FMOL_PER_OLIGO = 0.2
RESUSPENSION_BUFFER = "10 mM Tris pH 8.0"
# Resuspend to exactly 1 ng/uL so that 1 uL == one PCR. Deriving the volume from the
# delivered mass keeps that invariant true if the mass is ever re-measured.
STOCK_TARGET_NG_UL = 1.0
RESUSPENSION_VOLUME_UL = round(TWIST_DELIVERED_NG / STOCK_TARGET_NG_UL)

# Q5 Hot Start rather than a vendor-branded mix. The chimera literature this design is
# built against (Omelina et al. 2019) used Phusion HF; Q5 is the same archaeal-B-family +
# Sso7d chemistry with a user-settable extension time, so it reproduces those conditions
# rather than extrapolating from them. repliQa's 1-10 s/kb speed optimizes the wrong knob
# here -- incompletely extended strands are precisely the chimera precursor.
AMPLIFICATION_POLYMERASE = "Q5 Hot Start High-Fidelity 2X Master Mix (NEB #M0494)"
AMPLIFICATION_RXN_UL = 50
AMPLIFICATION_PRIMER_UM = 0.5  # NEB's standard for Q5; also raises the product ceiling
AMPLIFICATION_PRIMER_STOCK_UM = 10  # working stock the setup table dilutes from
AMPLIFICATION_INPUT_NG = 1  # == STOCK_TARGET_NG_UL x 1 uL; keep the two in step
AMPLIFICATION_CYCLES = 10
AMPLIFICATION_EXTENSION_SEC = 45  # ~4x what a 350mer needs; deliberately generous
AMPLIFICATION_EXTENSION_C = 72
# Ta from NEB's Tm Calculator with Q5 Hot Start 2X Master Mix selected. Do NOT substitute a
# Tm column from primer_order.tsv: those are computed under standard PCR salt and read
# 63-67 C, ~6 C low, because Q5 reaction buffer raises primer Tm. Annealing 6 C below
# optimum costs specificity in the one reaction where mispriming across 6,000 near-identical
# members is the entire risk.
AMPLIFICATION_ANNEAL_C = 70
AMPLIFICATION_ANNEAL_SEC = 20
AMPLIFICATION_DENATURE_C = 98
AMPLIFICATION_DENATURE_SEC = 10
AMPLIFICATION_INITIAL_DENATURE_SEC = 30
AMPLIFICATION_FINAL_EXTENSION_SEC = 120
AMPLIFICATION_HOLD_C = 10
# Opening block: enough material that the build never has to re-amplify. A second round of
# PCR on the product adds a full round of template switching, which is exactly what the
# cycle count below is sized to avoid, so it is worth spending tube to make it unnecessary.
AMPLIFICATION_PRODUCTION_RXNS = 4
AMPLIFICATION_MASTERMIX_OVERAGE = 1.1  # pipetting dead volume
# Each product molecule consumes one of each primer, so primer moles cap the yield. Stop
# while primers are still in excess: past this fraction the product strands begin
# re-annealing to each other instead of to primer, which is the template-switching regime
# that manufactures allele-swapped molecules. Cycle count is sized against it.
PRIMER_CONSUMPTION_STOP = 0.40
PCR_EFFICIENCY = 1.9  # assumed per-cycle amplification factor when sizing the cycle count

BEAD_RATIO = 1.8
# Any elution volume in the normal range for this bead mass concentrates the pooled PCR
# (~5 ug in ~200 uL AMPure input) to well over 100 ng/uL -- a sub-microliter volume at the
# insert's per-reaction dose. There is no elution volume that makes the pool directly
# pipettable at that dose, so the protocol carries both a concentrated storage stock and a
# working dilution rather than pretending one number can serve both jobs.
AMPLICON_CLEANUP_RECOVERY = 0.80  # typical AMPure recovery well clear of the size cutoff
AMPLICON_ELUTION_UL = 30
AMPLICON_WORKING_DILUTION = 10  # stock -> working step, sized to land doses near 1-3 uL

NEBUILDER_INSERT_MOLAR_EXCESS = 5  # NEB recommendation for inserts < 200 bp
NEBUILDER_TOTAL_PMOL_MAX = 0.2  # NEB's stated ceiling per reaction; scale out, not up
NEBUILDER_RXN_UL = 20
NEBUILDER_MASTERMIX_UL = 10
NEBUILDER_TEMP_C = 50
NEBUILDER_TIME_MIN = 15
# 2 library reactions clears the coverage target even at a routine (not exceptional)
# transformation efficiency of ~150,000 colonies/uL; the no-insert control is non-negotiable
# -- it's the only readout of incompletely digested vector (section 3).
NEBUILDER_LIBRARY_RXNS = 2
NEBUILDER_CONTROL_RXNS = 1
# NEB's own manual: 1 uL of undesalted assembly product per cuvette. Desalting (required
# here; see section 4) doesn't change the reaction count, only how many cuvettes it takes --
# it lets more DNA go in per cuvette, which is what saves electrocompetent cells.
ELECTROPORATION_NEB_UL_PER_CUVETTE = 1
ELECTROPORATION_UL_PER_CUVETTE = 4
ELECTROPORATION_CELLS_UL = 50

LIBRARY_COVERAGE_PRIMARY = 1000
LIBRARY_COVERAGE_ER2796 = 100
TWIST_ERROR_RATE_NT = 2500  # 1 : 2500-3000 nt

# --- Feature rendering (house convention) ---
FEATURE_COLORS = {
    "gibson": "#9CA3AF",
    "homology": "#9CA3AF",
    "regulatory element insert": "#22C55E",
    "luciferase": "#F59E0B",
    "hpest": "#FBBF24",
    "ampr promoter": "#FCA5A5",
    "ampr": "#DC2626",
    "tcr": "#EC4899",
    "ori": "#92400E",
    "sv40": "#8B5CF6",
    "poly(a)": "#15803D",
    "pause": "#64748B",
    "itr": "#475569",
    "large t antigen": "#A16207",
    "noti": "#EF4444",
    "linearization": "#0EA5E9",
}

# --- Sequencing QC: library representation from ONT reads --------------------
# Inputs are Plasmidsaurus orders dropped under sequencing/<run>/. Each order ships a
# *_fastq.zip (raw reads) and a *_results.zip (vendor consensus). For a pooled library
# the vendor consensus is a majority-vote artifact across all members and is NOT used;
# only the raw reads are.
SEQUENCING = ROOT / "sequencing"
REFS = OUT / "refs"
LIBRARY_QC = OUT / "library_qc"
POOL_AMPLICON_FASTA = REFS / "pool_amplicon.fasta"
BACKBONE_FASTA = REFS / "backbone.fasta"
# Reads are aligned to ONE REPRESENTATIVE PER LOCUS, not to all 6,000 elements. Against
# the full pool a read aligns about equally well to its 2-4 siblings, minimap2 picks the
# winner by a 1-base score margin, and MAPQ collapses to ~0-15 -- the allele call would
# be an aligner tie-break with no error model attached. Against 2,501 unrelated loci the
# primary alignment is unambiguous and MAPQ means what it normally means; the allele is
# then called separately, at the known diagnostic columns, where its error rate can be
# measured. pool_amplicon.fasta is still written for cross-checking.
LOCUS_REF_FASTA = REFS / "locus_representatives.fasta"
LOCUS_MAP_TSV = REFS / "locus_map.tsv"
DIAGNOSTIC_COLUMNS_TSV = REFS / "diagnostic_columns.tsv"

# The reference is built from the *designed* oligos (pool_single.fasta), never assembled
# from the reads. A read-derived reference cannot measure dropout: absent elements are
# absent from both the reads and the reference, so the zero class -- the number this
# whole analysis exists to produce -- disappears by construction.
POOL_FASTA = OUT / "pool_single.fasta"
NAME_MAP_TSV = OUT / "oligo_name_map.tsv"
BACKBONE_CONTIG_NAME = "backbone"

# --- Alignment ---------------------------------------------------------------
# map-ont with secondaries kept: 93% of oligos have a sibling <=2 nt away, so minimap2
# reports MAPQ ~0 for most reads. That is expected and correct -- it means "two
# references score alike", not "bad alignment". MAPQ IS DELIBERATELY NOT FILTERED ON;
# a -q 20 filter would discard most of the library. Sibling discrimination is done
# downstream at the diagnostic columns instead, where it can be error-modelled.
MINIMAP2_PRESET = "map-ont"
MINIMAP2_SECONDARY_N = 20
MINIMAP2_SECONDARY_P = 0.5
# Reads are ~4.95 kb whole-plasmid; the target is a ~250 bp amplicon. The backbone is
# soft-clipped, so acceptance is judged on how much of the *reference* is covered.
MIN_REF_COVERED_FRAC = 0.90
MIN_ALIGNMENT_IDENTITY = 0.80

# --- Read classification -----------------------------------------------------
# Measured on FVWS63: 91.3% of reads fall in this window, 0.7% are non-plasmid, and
# zero reads carry an empty (<20 nt) insert.
FULL_LENGTH_READ_RANGE = (4700, 5300)
MIN_INSERT_LEN = 20  # below this a read is scored as empty backbone / self-ligation
# Sub-windows of the full arms, used to locate the insert inside a *read*. Both are
# anchored flush against the insert boundary -- ARM_ANCHOR_RIGHT keeps the arm's
# leading C -- so a core extracted from a read has the same boundaries as a core
# sliced from a designed oligo. Dropping that C is what makes a read-derived insert
# come out 1 nt longer than the pool header's insert= field.
ARM_ANCHOR_LEFT = "GATCGCAGATCTCGAGCCC"  # 3' end of SELECTED_ARM_LEFT
ARM_ANCHOR_RIGHT = "CGGCCAGTTAGGCCAGAGAAA"  # 5' end of SELECTED_ARM_RIGHT

# --- Allele (Tier 2) discrimination -----------------------------------------
# A base call at a diagnostic column is only used if the read actually aligns there.
# Reads with a deletion or no aligned base at every diagnostic column of their locus
# are reported as `ambiguous` rather than silently assigned to a sibling.
HOMOPOLYMER_CONTEXT = 4  # a diagnostic column inside a run >= this is flagged: ONT indel risk
MIN_ALLELE_CALL_COLUMNS = 1  # need at least this many usable diagnostic columns

# --- Representation statistics ----------------------------------------------
DETECTION_THRESHOLDS = (1, 2, 5)  # report detected-at->=N for each
# At ~3.5x mean depth a perfectly uniform library still shows e^-3.5 = 3.0% zeros, so
# observed zeros must be decomposed into sampling zeros and true dropout by fitting a
# Poisson-lognormal. Anything else overstates dropout.
POISSON_LOGNORMAL_MAXITER = 500
LENGTH_BIAS_BINS = (90, 150, 200, 250, 300)
# Depth targets used by the power calculation in the report.
TARGET_MEAN_DEPTH = (10, 20, 50, 100)

# Error model: substitution probabilities are trained per (designed base, homopolymer
# run length) on the non-diagnostic reference positions of the reads being analysed --
# positions where every sibling carries the same base, so the truth is known without
# knowing the allele. Runs longer than this bucket behave alike and are pooled.
HOMOPOLYMER_MAX_BUCKET = 6
ERROR_MODEL_MIN_OBS = 500  # below this, back off to a looser context
# Loci with at most this many diagnostic columns get an exactly enumerated confusion
# matrix (4^k observed patterns pushed through the real calling rule). Above it,
# discrimination is already effectively perfect and the product approximation is used.
MAX_EXACT_CONFUSION_COLUMNS = 3

# Diagnostic columns are only read where the local alignment is trustworthy. An indel
# within this many bp of a column shifts the bases under it, so the column is dropped.
DIAGNOSTIC_INDEL_GUARD_BP = 5
# Columns this close together are one joint observation (typically the two bases of a
# single background edit). If one is lost to a deletion the whole cluster is dropped:
# scoring the survivor alone flips the call rather than weakening it.
DIAGNOSTIC_CLUSTER_BP = 10
