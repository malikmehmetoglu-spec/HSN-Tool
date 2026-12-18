"""Whole human genome specificity check via NCBI BLAST REST API."""

from __future__ import annotations

import re
import time
import xml.etree.ElementTree as ET
from typing import Optional

import requests

from primer_designer import PrimerPairResult

NCBI_BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"


def _submit_blast(left_seq: str, right_seq: str) -> Optional[str]:
    """Submit both primers to NCBI blastn against human genome (txid9606)."""
    query = f">Left_Primer\n{left_seq}\n>Right_Primer\n{right_seq}\n"
    params = {
        "CMD": "Put",
        "PROGRAM": "blastn",
        "DATABASE": "refseq_representative_genomes",
        "ENTREZ_QUERY": "txid9606[ORGN]",
        "QUERY": query,
        "WORD_SIZE": "7",
        "EXPECT": "1000",
        "HITLIST_SIZE": "20",
        "FORMAT_TYPE": "XML",
    }
    resp = requests.post(NCBI_BLAST_URL, data=params, timeout=25)
    resp.raise_for_status()
    m = re.search(r"RID = (\S+)", resp.text)
    return m.group(1) if m else None


def _poll_blast(rid: str, max_wait_sec: int = 45) -> Optional[str]:
    """Poll NCBI BLAST for XML results."""
    start = time.time()
    while time.time() - start < max_wait_sec:
        time.sleep(5)
        resp = requests.get(
            NCBI_BLAST_URL,
            params={"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid},
            timeout=25,
        )
        resp.raise_for_status()
        text = resp.text
        if "Status=WAITING" in text:
            continue
        if "Status=FAILED" in text or "Status=UNKNOWN" in text:
            return None
        if "<BlastOutput>" in text:
            return text
    return None


def _parse_off_targets(xml_text: str, expected_chrom: Optional[str] = None) -> list[dict]:
    """Parse BLAST XML hits to list potential off-target bindings."""
    root = ET.fromstring(xml_text)
    hits_summary = []
    for iteration in root.findall(".//Iteration"):
        query_def = iteration.findtext("Iteration_query-def", default="Primer")
        for hit in iteration.findall(".//Hit"):
            hit_def = hit.findtext("Hit_def", default="Unknown")
            accession = hit.findtext("Hit_accession", default="")
            for hsp in hit.findall(".//Hsp"):
                identity = int(hsp.findtext("Hsp_identity", default="0"))
                align_len = int(hsp.findtext("Hsp_align-len", default="1"))
                hit_from = int(hsp.findtext("Hsp_hit-from", default="0"))
                hit_to = int(hsp.findtext("Hsp_hit-to", default="0"))
                pct_id = round((identity / align_len) * 100.0, 1) if align_len else 0.0
                if pct_id >= 85.0 and align_len >= 15:
                    hits_summary.append(
                        {
                            "primer": query_def,
                            "target": f"{accession} ({hit_def[:80]})",
                            "identity_pct": pct_id,
                            "align_len": align_len,
                            "hit_range": f"{hit_from}-{hit_to}",
                        }
                    )
    return hits_summary


def check_pair_specificity(
    pair: PrimerPairResult, expected_chrom: Optional[str] = None, run_blast: bool = False
) -> PrimerPairResult:
    """Run whole-genome BLAST if requested; otherwise mark NOT CHECKED."""
    if not run_blast:
        pair.specificity_status = "NOT CHECKED (BLAST not run)"
        return pair

    try:
        rid = _submit_blast(pair.left_seq, pair.right_seq)
        if not rid:
            pair.specificity_status = "NOT CHECKED (NCBI BLAST did not return a Job ID)"
            pair.passed = False
            pair.rejection_reasons.append("Specificity NOT CHECKED (BLAST submission failed)")
            return pair

        xml_text = _poll_blast(rid, max_wait_sec=45)
        if not xml_text:
            pair.specificity_status = "NOT CHECKED (NCBI BLAST timed out or failed)"
            pair.passed = False
            pair.rejection_reasons.append("Specificity NOT CHECKED (BLAST timeout)")
            return pair

        off_targets = _parse_off_targets(xml_text, expected_chrom)
        pair.off_targets = off_targets
        pair.specificity_status = f"CHECKED (NCBI Human Genome BLAST, {len(off_targets)} high-identity hits)"
    except Exception as exc:
        pair.specificity_status = f"NOT CHECKED (BLAST error: {exc})"
        pair.passed = False
        pair.rejection_reasons.append("Specificity NOT CHECKED (BLAST error)")

    return pair
