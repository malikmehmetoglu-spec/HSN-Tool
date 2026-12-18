"""Sequence retrieval (Ensembl/NCBI) and common SNP masking for GRCh38."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Optional

import requests

ENSEMBL_REST = "https://rest.ensembl.org"
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}


@dataclass
class TargetInfo:
    """Resolved genomic target ready for confirmation and primer design."""

    source_type: str  # "gene_exon", "hgvs", "genomic", "fasta"
    display_name: str
    assembly: str = "GRCh38"
    chromosome: Optional[str] = None
    target_start_genomic: Optional[int] = None
    target_end_genomic: Optional[int] = None
    seq_start_genomic: Optional[int] = None
    seq_end_genomic: Optional[int] = None
    strand: int = 1
    transcript_id: Optional[str] = None
    transcript_version: Optional[str] = None
    is_mane_select: bool = False
    sequence: str = ""
    target_rel_start: int = 0  # 0-based index in `sequence`
    target_rel_end: int = 0    # 0-based exclusive index in `sequence`
    common_snps: list[dict] = field(default_factory=list)
    snp_check_status: str = "NOT CHECKED"
    notes: list[str] = field(default_factory=list)


def _get_json(url: str, params: Optional[dict] = None, timeout: int = 20) -> dict | list:
    resp = requests.get(url, headers=HEADERS, params=params, timeout=timeout)
    resp.raise_for_status()
    return resp.json()


def _get_text(url: str, timeout: int = 20) -> str:
    resp = requests.get(url, headers={"Accept": "text/plain"}, timeout=timeout)
    resp.raise_for_status()
    return resp.text.strip()


def fetch_sequence_region(chrom: str, start: int, end: int) -> str:
    """Fetch GRCh38 DNA sequence from Ensembl REST API."""
    clean_chr = chrom.replace("chr", "").strip()
    url = f"{ENSEMBL_REST}/sequence/region/human/{clean_chr}:{start}..{end}:1"
    return _get_text(url).upper()


def fetch_common_snps(
    chrom: str, seq_start: int, seq_end: int, maf_threshold: float = 0.01
) -> tuple[list[dict], str]:
    """Fetch common SNPs (MAF >= maf_threshold) in a GRCh38 region from Ensembl."""
    clean_chr = chrom.replace("chr", "").strip()
    url = f"{ENSEMBL_REST}/overlap/region/human/{clean_chr}:{seq_start}..{seq_end}"
    try:
        variants = _get_json(url, params={"feature": "variation"}, timeout=25)
    except Exception as exc:
        return [], f"NOT CHECKED (Ensembl variation query failed: {exc})"

    common = []
    for var in variants:
        maf = var.get("minor_allele_frequency")
        if maf is None:
            continue
        try:
            maf_val = float(maf)
        except (TypeError, ValueError):
            continue
        if maf_val >= maf_threshold:
            v_start = int(var["start"])
            v_end = int(var["end"])
            common.append(
                {
                    "id": var.get("id", "unknown"),
                    "start_genomic": v_start,
                    "end_genomic": v_end,
                    "rel_start": v_start - seq_start,
                    "rel_end": v_end - seq_start + 1,
                    "maf": maf_val,
                    "alleles": var.get("alleles", []),
                }
            )
    return common, f"CHECKED (Ensembl GRCh38, MAF >= {maf_threshold:.2%}, found {len(common)} common SNPs)"


def resolve_gene_exon(
    gene_symbol: str, exon_number: int, flank_bp: int = 500, maf_threshold: float = 0.01
) -> TargetInfo:
    """Resolve a gene + exon using MANE Select transcript by default."""
    gene_symbol = gene_symbol.strip().upper()
    data = _get_json(f"{ENSEMBL_REST}/lookup/symbol/homo_sapiens/{gene_symbol}", params={"expand": 1})
    transcripts = data.get("Transcript", [])
    if not transcripts:
        raise ValueError(f"No transcripts found for gene '{gene_symbol}'.")

    # Prefer MANE Select transcript
    selected = None
    is_mane = False
    for tr in transcripts:
        if tr.get("is_mane_select"):
            selected = tr
            is_mane = True
            break
    if selected is None:
        for tr in transcripts:
            if tr.get("is_canonical"):
                selected = tr
                break
    if selected is None:
        selected = transcripts[0]

    tr_id = selected.get("id", "")
    tr_ver = str(selected.get("version", ""))
    full_tr = f"{tr_id}.{tr_ver}" if tr_ver else tr_id

    exons = selected.get("Exon", [])
    strand = int(selected.get("strand", 1))
    # Ensembl returns exons in genomic order; for -1 strand, reverse for 5'->3' exon numbering
    ordered_exons = exons if strand == 1 else list(reversed(exons))
    if exon_number < 1 or exon_number > len(ordered_exons):
        raise ValueError(
            f"Exon {exon_number} out of range for {gene_symbol} ({full_tr} has {len(ordered_exons)} exons)."
        )

    exon = ordered_exons[exon_number - 1]
    chrom = str(exon["seq_region_name"])
    t_start = int(exon["start"])
    t_end = int(exon["end"])
    seq_start = max(1, t_start - flank_bp)
    seq_end = t_end + flank_bp

    seq = fetch_sequence_region(chrom, seq_start, seq_end)
    snps, snp_status = fetch_common_snps(chrom, seq_start, seq_end, maf_threshold)

    notes = []
    if not is_mane:
        notes.append("MANE Select flag not present in Ensembl response; used canonical/first transcript.")

    return TargetInfo(
        source_type="gene_exon",
        display_name=f"{gene_symbol} Exon {exon_number}",
        chromosome=f"chr{chrom}",
        target_start_genomic=t_start,
        target_end_genomic=t_end,
        seq_start_genomic=seq_start,
        seq_end_genomic=seq_end,
        strand=strand,
        transcript_id=tr_id,
        transcript_version=full_tr,
        is_mane_select=is_mane,
        sequence=seq,
        target_rel_start=t_start - seq_start,
        target_rel_end=(t_end - seq_start) + 1,
        common_snps=snps,
        snp_check_status=snp_status,
        notes=notes,
    )


def resolve_hgvs(hgvs_str: str, flank_bp: int = 500, maf_threshold: float = 0.01) -> TargetInfo:
    """Resolve an HGVS variant string to GRCh38 coordinates via Ensembl VEP."""
    hgvs_clean = hgvs_str.strip()
    vep = _get_json(f"{ENSEMBL_REST}/vep/human/hgvs/{hgvs_clean}")
    if not vep:
        raise ValueError(f"Could not resolve HGVS variant: {hgvs_clean}")

    entry = vep[0]
    chrom = str(entry["seq_region_name"])
    t_start = int(entry["start"])
    t_end = int(entry["end"])

    # Try to find MANE Select transcript consequence
    tr_id = None
    tr_ver = None
    is_mane = False
    for tc in entry.get("transcript_consequences", []):
        if tc.get("mane_select"):
            tr_id = tc.get("transcript_id")
            tr_ver = tc.get("mane_select")
            is_mane = True
            break
    if tr_id is None and entry.get("transcript_consequences"):
        tc = entry["transcript_consequences"][0]
        tr_id = tc.get("transcript_id")
        tr_ver = tr_id

    seq_start = max(1, t_start - flank_bp)
    seq_end = t_end + flank_bp
    seq = fetch_sequence_region(chrom, seq_start, seq_end)
    snps, snp_status = fetch_common_snps(chrom, seq_start, seq_end, maf_threshold)

    return TargetInfo(
        source_type="hgvs",
        display_name=f"HGVS: {hgvs_clean}",
        chromosome=f"chr{chrom}",
        target_start_genomic=t_start,
        target_end_genomic=t_end,
        seq_start_genomic=seq_start,
        seq_end_genomic=seq_end,
        transcript_id=tr_id,
        transcript_version=tr_ver,
        is_mane_select=is_mane,
        sequence=seq,
        target_rel_start=t_start - seq_start,
        target_rel_end=(t_end - seq_start) + 1,
        common_snps=snps,
        snp_check_status=snp_status,
    )


def resolve_genomic_position(
    region_str: str, flank_bp: int = 500, maf_threshold: float = 0.01
) -> TargetInfo:
    """Resolve GRCh38 genomic position like 'chr17:43045678-43045800' or '17:43045700'."""
    match = re.match(r"^(?:chr)?([0-9XYMT]+):(\d+)(?:-(\d+))?$", region_str.strip(), re.IGNORECASE)
    if not match:
        raise ValueError("Invalid GRCh38 format. Use e.g. 'chr17:43045678-43045800' or '17:43045700'.")

    chrom = match.group(1).upper()
    t_start = int(match.group(2))
    t_end = int(match.group(3)) if match.group(3) else t_start
    if t_end < t_start:
        t_start, t_end = t_end, t_start

    seq_start = max(1, t_start - flank_bp)
    seq_end = t_end + flank_bp
    seq = fetch_sequence_region(chrom, seq_start, seq_end)
    snps, snp_status = fetch_common_snps(chrom, seq_start, seq_end, maf_threshold)

    return TargetInfo(
        source_type="genomic",
        display_name=f"GRCh38 chr{chrom}:{t_start}-{t_end}",
        chromosome=f"chr{chrom}",
        target_start_genomic=t_start,
        target_end_genomic=t_end,
        seq_start_genomic=seq_start,
        seq_end_genomic=seq_end,
        sequence=seq,
        target_rel_start=t_start - seq_start,
        target_rel_end=(t_end - seq_start) + 1,
        common_snps=snps,
        snp_check_status=snp_status,
    )


def resolve_fasta(fasta_text: str, target_start_1based: int = 1, target_end_1based: Optional[int] = None) -> TargetInfo:
    """Parse pasted FASTA sequence."""
    cleaned = fasta_text.strip()
    if not cleaned:
        raise ValueError("FASTA input is empty.")
    lines = cleaned.splitlines()
    header = "user_sequence"
    seq_lines = []
    for line in lines:
        s = line.strip()
        if s.startswith(">"):
            if not seq_lines:
                header = s[1:].strip().split()[0] or "user_sequence"
            else:
                break
        else:
            seq_lines.append(s)

    seq = "".join(seq_lines).upper().replace(" ", "")
    if not seq or not re.fullmatch(r"[ATCGN]+", seq):
        raise ValueError("Sequence contains invalid characters or is empty. Only A, T, C, G, N are allowed.")

    t_start = max(0, target_start_1based - 1)
    t_end = target_end_1based if target_end_1based else len(seq)
    t_end = min(len(seq), max(t_start + 1, t_end))

    return TargetInfo(
        source_type="fasta",
        display_name=f"FASTA: {header} ({len(seq)} bp)",
        assembly="User-provided FASTA",
        sequence=seq,
        target_rel_start=t_start,
        target_rel_end=t_end,
        common_snps=[],
        snp_check_status="NOT CHECKED (FASTA input without genomic coordinates)",
    )
