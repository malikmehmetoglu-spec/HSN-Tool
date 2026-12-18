"""Primer3 design, thermodynamic checks, SNP-3' validation, and transparent scoring."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import primer3

from sequence_fetcher import TargetInfo


@dataclass
class DesignSettings:
    """Editable primer design and thermodynamic parameters."""

    purpose: str = "PCR"  # "PCR", "Sanger sequencing", "Segregation analysis"
    min_len: int = 18
    opt_len: int = 20
    max_len: int = 25
    min_tm: float = 58.0
    opt_tm: float = 60.0
    max_tm: float = 62.0
    max_tm_diff: float = 2.0
    min_gc: float = 40.0
    max_gc: float = 60.0
    min_product_size: int = 300
    max_product_size: int = 700
    min_flank_bp: int = 50
    max_poly_x: int = 4
    max_hairpin_tm: float = 45.0
    max_dimer_tm: float = 45.0
    # Salt and primer concentrations for Tm calculation
    mv_conc: float = 50.0      # Monovalent cations (mM)
    dv_conc: float = 1.5       # Divalent cations Mg2+ (mM)
    dntp_conc: float = 0.6     # dNTPs (mM)
    dna_conc: float = 50.0     # Primer concentration (nM)
    maf_threshold: float = 0.01
    num_return: int = 10


@dataclass
class PrimerPairResult:
    """A single candidate primer pair with full QC and scoring."""

    pair_index: int
    left_seq: str
    right_seq: str
    left_pos: int
    left_len: int
    right_pos: int
    right_len: int
    product_size: int
    left_tm: float
    right_tm: float
    tm_diff: float
    left_gc: float
    right_gc: float
    left_hairpin_tm: float
    right_hairpin_tm: float
    left_self_dimer_tm: float
    right_self_dimer_tm: float
    cross_dimer_tm: float
    snp_in_3prime_5bp: bool
    snp_3prime_details: list[str] = field(default_factory=list)
    specificity_status: str = "NOT CHECKED"
    off_targets: list[dict] = field(default_factory=list)
    passed: bool = True
    rejection_reasons: list[str] = field(default_factory=list)
    score: float = 0.0
    score_breakdown: dict[str, float] = field(default_factory=dict)


def _gc_percent(seq: str) -> float:
    gc = sum(1 for b in seq.upper() if b in ("G", "C"))
    return (gc / len(seq)) * 100.0 if seq else 0.0


def _has_long_homopolymer(seq: str, max_run: int) -> bool:
    count = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            count += 1
            if count > max_run:
                return True
        else:
            count = 1
    return False


def _check_3prime_snps(
    left_pos: int, left_len: int, right_pos: int, right_len: int, snps: list[dict]
) -> tuple[bool, list[str]]:
    """Verify no common SNP falls in the last 5 bases at the 3' end of either primer."""
    hits = []
    # Left primer: 5'->3' on + strand, 3' end is [left_pos + left_len - 5, left_pos + left_len)
    l_3p_start = left_pos + left_len - 5
    l_3p_end = left_pos + left_len
    # Right primer: 5'->3' on - strand, 3' end in + strand coords is [right_pos - right_len + 1, right_pos - right_len + 6)
    r_5p_start = right_pos - right_len + 1
    r_3p_start = r_5p_start
    r_3p_end = r_5p_start + 5

    for snp in snps:
        s_start = snp["rel_start"]
        s_end = snp["rel_end"]
        if s_start < l_3p_end and s_end > l_3p_start:
            hits.append(f"Left 3' last 5bp overlaps {snp['id']} (MAF={snp['maf']:.2%})")
        if s_start < r_3p_end and s_end > r_3p_start:
            hits.append(f"Right 3' last 5bp overlaps {snp['id']} (MAF={snp['maf']:.2%})")

    return len(hits) > 0, hits


def _score_pair(pair: PrimerPairResult, settings: DesignSettings) -> tuple[float, dict[str, float]]:
    """Transparent 0-100 scoring system."""
    # 1. Tm closeness to optimum (30 pts)
    tm_err = (abs(pair.left_tm - settings.opt_tm) + abs(pair.right_tm - settings.opt_tm)) / 2.0
    tm_score = max(0.0, 30.0 - tm_err * 7.5)

    # 2. Tm balance between pair (20 pts)
    tm_diff_score = max(0.0, 20.0 - pair.tm_diff * 10.0)

    # 3. GC% closeness to 50% (20 pts)
    gc_err = (abs(pair.left_gc - 50.0) + abs(pair.right_gc - 50.0)) / 2.0
    gc_score = max(0.0, 20.0 - gc_err * 1.0)

    # 4. Secondary structures margin below threshold (20 pts)
    max_sec = max(
        pair.left_hairpin_tm,
        pair.right_hairpin_tm,
        pair.left_self_dimer_tm,
        pair.right_self_dimer_tm,
        pair.cross_dimer_tm,
    )
    sec_score = max(0.0, min(20.0, (settings.max_dimer_tm - max_sec) * 1.0))

    # 5. Primer length closeness to optimum (10 pts)
    len_err = (abs(pair.left_len - settings.opt_len) + abs(pair.right_len - settings.opt_len)) / 2.0
    len_score = max(0.0, 10.0 - len_err * 2.0)

    total = round(tm_score + tm_diff_score + gc_score + sec_score + len_score, 2)
    breakdown = {
        "Tm closeness (max 30)": round(tm_score, 2),
        "Tm balance (max 20)": round(tm_diff_score, 2),
        "GC% near 50% (max 20)": round(gc_score, 2),
        "Low hairpins/dimers (max 20)": round(sec_score, 2),
        "Length near opt (max 10)": round(len_score, 2),
    }
    return total, breakdown


def design_primers_for_target(target: TargetInfo, settings: DesignSettings) -> list[PrimerPairResult]:
    """Run Primer3 on the target sequence and evaluate every returned pair."""
    seq = target.sequence
    seq_len = len(seq)

    # Enforce at least `min_flank_bp` outside the exon/variant
    excl_start = max(0, target.target_rel_start - settings.min_flank_bp)
    excl_end = min(seq_len, target.target_rel_end + settings.min_flank_bp)
    target_region_len = max(1, excl_end - excl_start)

    excluded_regions = []
    for snp in target.common_snps:
        r_start = max(0, snp["rel_start"])
        r_len = max(1, snp["rel_end"] - snp["rel_start"])
        excluded_regions.append([r_start, r_len])

    seq_args = {
        "SEQUENCE_ID": target.display_name,
        "SEQUENCE_TEMPLATE": seq,
        "SEQUENCE_TARGET": [excl_start, target_region_len],
    }
    if excluded_regions:
        seq_args["SEQUENCE_EXCLUDED_REGION"] = excluded_regions

    global_args = {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 0,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_NUM_RETURN": max(5, settings.num_return),
        "PRIMER_MIN_SIZE": settings.min_len,
        "PRIMER_OPT_SIZE": settings.opt_len,
        "PRIMER_MAX_SIZE": settings.max_len,
        "PRIMER_MIN_TM": settings.min_tm,
        "PRIMER_OPT_TM": settings.opt_tm,
        "PRIMER_MAX_TM": settings.max_tm,
        "PRIMER_PAIR_MAX_DIFF_TM": settings.max_tm_diff,
        "PRIMER_MIN_GC": settings.min_gc,
        "PRIMER_MAX_GC": settings.max_gc,
        "PRIMER_PRODUCT_SIZE_RANGE": [[settings.min_product_size, settings.max_product_size]],
        "PRIMER_MAX_POLY_X": settings.max_poly_x,
        "PRIMER_SALT_MONOVALENT": settings.mv_conc,
        "PRIMER_SALT_DIVALENT": settings.dv_conc,
        "PRIMER_DNTP_CONC": settings.dntp_conc,
        "PRIMER_DNA_CONC": settings.dna_conc,
        "PRIMER_TM_FORMULA": 1,  # SantaLucia 1998
        "PRIMER_SALT_CORRECTIONS": 1,  # SantaLucia 1998
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_MAX_HAIRPIN_TH": settings.max_hairpin_tm,
        "PRIMER_MAX_SELF_ANY_TH": settings.max_dimer_tm,
        "PRIMER_MAX_SELF_END_TH": settings.max_dimer_tm,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": settings.max_dimer_tm,
        "PRIMER_PAIR_MAX_COMPL_END_TH": settings.max_dimer_tm,
    }

    raw = primer3.bindings.design_primers(seq_args, global_args)
    num_returned = raw.get("PRIMER_PAIR_NUM_RETURNED", 0)

    results: list[PrimerPairResult] = []
    thermo_kwargs = {
        "mv_conc": settings.mv_conc,
        "dv_conc": settings.dv_conc,
        "dntp_conc": settings.dntp_conc,
        "dna_conc": settings.dna_conc,
    }

    for i in range(num_returned):
        l_seq = raw[f"PRIMER_LEFT_{i}_SEQUENCE"]
        r_seq = raw[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        l_pos, l_len = raw[f"PRIMER_LEFT_{i}"]
        r_pos, r_len = raw[f"PRIMER_RIGHT_{i}"]
        prod_size = raw[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]

        l_tm = round(primer3.calc_tm(l_seq, **thermo_kwargs), 2)
        r_tm = round(primer3.calc_tm(r_seq, **thermo_kwargs), 2)
        tm_diff = round(abs(l_tm - r_tm), 2)
        l_gc = round(_gc_percent(l_seq), 2)
        r_gc = round(_gc_percent(r_seq), 2)

        l_hairpin = round(primer3.calc_hairpin(l_seq, **thermo_kwargs).tm, 2)
        r_hairpin = round(primer3.calc_hairpin(r_seq, **thermo_kwargs).tm, 2)
        l_self = round(primer3.calc_homodimer(l_seq, **thermo_kwargs).tm, 2)
        r_self = round(primer3.calc_homodimer(r_seq, **thermo_kwargs).tm, 2)
        cross = round(primer3.calc_heterodimer(l_seq, r_seq, **thermo_kwargs).tm, 2)

        snp_hit, snp_details = _check_3prime_snps(l_pos, l_len, r_pos, r_len, target.common_snps)

        reasons = []
        if not (settings.min_tm <= l_tm <= settings.max_tm) or not (settings.min_tm <= r_tm <= settings.max_tm):
            reasons.append(f"Tm out of range ({settings.min_tm}-{settings.max_tm} C)")
        if tm_diff > settings.max_tm_diff:
            reasons.append(f"Tm difference {tm_diff} C > {settings.max_tm_diff} C")
        if not (settings.min_gc <= l_gc <= settings.max_gc) or not (settings.min_gc <= r_gc <= settings.max_gc):
            reasons.append(f"GC% out of range ({settings.min_gc}-{settings.max_gc}%)")
        if _has_long_homopolymer(l_seq, settings.max_poly_x) or _has_long_homopolymer(r_seq, settings.max_poly_x):
            reasons.append(f"Single-base run > {settings.max_poly_x}")
        if l_hairpin > settings.max_hairpin_tm or r_hairpin > settings.max_hairpin_tm:
            reasons.append(f"Hairpin Tm > {settings.max_hairpin_tm} C")
        if l_self > settings.max_dimer_tm or r_self > settings.max_dimer_tm or cross > settings.max_dimer_tm:
            reasons.append(f"Dimer Tm > {settings.max_dimer_tm} C")
        if snp_hit:
            reasons.append("Common SNP in last 5 bases of 3' end")

        pair = PrimerPairResult(
            pair_index=i + 1,
            left_seq=l_seq,
            right_seq=r_seq,
            left_pos=l_pos,
            left_len=l_len,
            right_pos=r_pos,
            right_len=r_len,
            product_size=prod_size,
            left_tm=l_tm,
            right_tm=r_tm,
            tm_diff=tm_diff,
            left_gc=l_gc,
            right_gc=r_gc,
            left_hairpin_tm=l_hairpin,
            right_hairpin_tm=r_hairpin,
            left_self_dimer_tm=l_self,
            right_self_dimer_tm=r_self,
            cross_dimer_tm=cross,
            snp_in_3prime_5bp=snp_hit,
            snp_3prime_details=snp_details,
            passed=(len(reasons) == 0),
            rejection_reasons=reasons,
        )
        pair.score, pair.score_breakdown = _score_pair(pair, settings)
        results.append(pair)

    results.sort(key=lambda p: (not p.passed, -p.score))
    return results
