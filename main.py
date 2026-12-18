"""FastAPI entrypoint for Vercel deployment of the Molecular Diagnostics Primer Designer."""

from dataclasses import asdict
from pathlib import Path
from typing import Optional

from fastapi import FastAPI, HTTPException
from fastapi.responses import HTMLResponse
from pydantic import BaseModel

from explainer import explain_results_builtin, explain_results_with_llm
from sequence_fetcher import (
    TargetInfo,
    resolve_fasta,
    resolve_gene_exon,
    resolve_genomic_position,
    resolve_hgvs,
)
from specificity import check_pair_specificity

app = FastAPI(title="Molecular Diagnostics Primer Designer")


class ResolveRequest(BaseModel):
    input_mode: str  # "gene_exon", "hgvs", "genomic", "fasta"
    gene_symbol: str = ""
    exon_number: int = 1
    hgvs: str = ""
    genomic_position: str = ""
    fasta_text: str = ""
    maf_threshold: float = 0.01


class DesignRequest(BaseModel):
    target: dict
    settings: dict
    run_blast: bool = False
    llm_api_key: str = ""


@app.get("/", response_class=HTMLResponse)
def home():
    html_path = Path(__file__).parent / "static" / "index.html"
    if html_path.exists():
        return HTMLResponse(content=html_path.read_text(encoding="utf-8"))
    return HTMLResponse(content="<h1>Primer Designer API is running</h1><p>static/index.html not bundled.</p>")


@app.post("/api/resolve")
def api_resolve(req: ResolveRequest):
    try:
        if req.input_mode == "gene_exon":
            target = resolve_gene_exon(req.gene_symbol, req.exon_number, maf_threshold=req.maf_threshold)
        elif req.input_mode == "hgvs":
            target = resolve_hgvs(req.hgvs, maf_threshold=req.maf_threshold)
        elif req.input_mode == "genomic":
            target = resolve_genomic_position(req.genomic_position, maf_threshold=req.maf_threshold)
        elif req.input_mode == "fasta":
            target = resolve_fasta(req.fasta_text)
        else:
            raise ValueError("Invalid input_mode")
        return asdict(target)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc))


@app.post("/api/design")
def api_design(req: DesignRequest):
    try:
        from primer_designer import DesignSettings, design_primers_for_target

        t_data = req.target
        target = TargetInfo(**t_data)
        s_data = req.settings
        settings = DesignSettings(
            purpose=s_data.get("purpose", "PCR"),
            min_len=int(s_data.get("min_len", 18)),
            opt_len=int(s_data.get("opt_len", 20)),
            max_len=int(s_data.get("max_len", 25)),
            min_tm=float(s_data.get("min_tm", 58.0)),
            opt_tm=(float(s_data.get("min_tm", 58.0)) + float(s_data.get("max_tm", 62.0))) / 2.0,
            max_tm=float(s_data.get("max_tm", 62.0)),
            max_tm_diff=float(s_data.get("max_tm_diff", 2.0)),
            min_gc=float(s_data.get("min_gc", 40.0)),
            max_gc=float(s_data.get("max_gc", 60.0)),
            min_product_size=int(s_data.get("min_product_size", 300)),
            max_product_size=int(s_data.get("max_product_size", 700)),
            min_flank_bp=int(s_data.get("min_flank_bp", 50)),
            mv_conc=float(s_data.get("mv_conc", 50.0)),
            dv_conc=float(s_data.get("dv_conc", 1.5)),
            dntp_conc=float(s_data.get("dntp_conc", 0.6)),
            dna_conc=float(s_data.get("dna_conc", 50.0)),
            maf_threshold=float(s_data.get("maf_threshold", 0.01)),
        )

        pairs = design_primers_for_target(target, settings)
        for idx, p in enumerate(pairs):
            check_pair_specificity(p, target.chromosome, run_blast=(req.run_blast and idx < 3))

        if req.llm_api_key.strip():
            explanation = explain_results_with_llm(target, settings, pairs, req.llm_api_key.strip())
        else:
            explanation = explain_results_builtin(target, settings, pairs)

        return {
            "disclaimer": "Computational design. Requires laboratory validation and specialist approval.",
            "pairs": [asdict(p) for p in pairs],
            "explanation": explanation,
        }
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc))
