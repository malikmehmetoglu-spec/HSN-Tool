"""Streamlit web tool for diagnostic PCR and Sanger sequencing primer design."""

import pandas as pd
import streamlit as st

from explainer import explain_results_builtin, explain_results_with_llm
from primer_designer import DesignSettings, design_primers_for_target
from sequence_fetcher import (
    resolve_fasta,
    resolve_gene_exon,
    resolve_genomic_position,
    resolve_hgvs,
)
from specificity import check_pair_specificity

DISCLAIMER = "Computational design. Requires laboratory validation and specialist approval."

st.set_page_config(page_title="Diagnostic Primer Designer", layout="wide")

st.title("Molecular Diagnostics Primer Designer")
st.warning(f"**{DISCLAIMER}**  \nDo **NOT** enter patient names, MRNs, or any personal identifiers.")

# --- Sidebar: Editable Settings ---
st.sidebar.header("Design Settings")
purpose = st.sidebar.selectbox("Purpose", ["PCR", "Sanger sequencing", "Segregation analysis"])

st.sidebar.subheader("Primer & Product Constraints")
min_len, max_len = st.sidebar.slider("Primer length (bp)", 15, 35, (18, 25))
opt_len = st.sidebar.number_input("Optimum length (bp)", min_len, max_len, 20)
min_tm, max_tm = st.sidebar.slider("Tm range (°C)", 50.0, 72.0, (58.0, 62.0), step=0.5)
max_tm_diff = st.sidebar.number_input("Max Tm difference in pair (°C)", 0.5, 5.0, 2.0, step=0.5)
min_gc, max_gc = st.sidebar.slider("GC% range", 20.0, 80.0, (40.0, 60.0), step=1.0)
min_prod, max_prod = st.sidebar.slider("Product size (bp)", 100, 1500, (300, 700), step=50)
min_flank = st.sidebar.number_input("Min distance outside exon/variant (bp)", 0, 300, 50, step=10)
maf_pct = st.sidebar.number_input("Common SNP MAF threshold (%)", 0.1, 20.0, 1.0, step=0.5)

st.sidebar.subheader("Salt & Primer Concentrations (for Tm)")
mv_conc = st.sidebar.number_input("Monovalent salt [Na+/K+] (mM)", 1.0, 200.0, 50.0, step=5.0)
dv_conc = st.sidebar.number_input("Divalent salt [Mg2+] (mM)", 0.0, 10.0, 1.5, step=0.5)
dntp_conc = st.sidebar.number_input("dNTPs (mM)", 0.0, 5.0, 0.6, step=0.1)
dna_conc = st.sidebar.number_input("Primer concentration (nM)", 10.0, 1000.0, 50.0, step=10.0)

st.sidebar.subheader("Specificity & Explanation")
run_blast = st.sidebar.checkbox("Run NCBI Human Genome BLAST (slow, ~30-60s)", value=False)
llm_api_key = st.sidebar.text_input("Optional OpenAI-compatible API Key (for LLM explanation)", type="password")

settings = DesignSettings(
    purpose=purpose,
    min_len=min_len,
    opt_len=int(opt_len),
    max_len=max_len,
    min_tm=min_tm,
    opt_tm=(min_tm + max_tm) / 2.0,
    max_tm=max_tm,
    max_tm_diff=max_tm_diff,
    min_gc=min_gc,
    max_gc=max_gc,
    min_product_size=min_prod,
    max_product_size=max_prod,
    min_flank_bp=int(min_flank),
    mv_conc=mv_conc,
    dv_conc=dv_conc,
    dntp_conc=dntp_conc,
    dna_conc=dna_conc,
    maf_threshold=maf_pct / 100.0,
)

# --- Step 1: Target Input ---
st.header("1. Select & Confirm Target")
input_mode = st.radio(
    "Input type",
    ["Gene + Exon", "HGVS Variant", "Genomic Position (GRCh38)", "Pasted FASTA"],
    horizontal=True,
)

col1, col2 = st.columns(2)
gene_sym, exon_num, hgvs_str, genomic_str, fasta_str = "", 1, "", "", ""

if input_mode == "Gene + Exon":
    gene_sym = col1.text_input("Gene Symbol (e.g., BRCA1, TP53)", value="TP53")
    exon_num = col2.number_input("Exon Number", min_value=1, max_value=200, value=7)
elif input_mode == "HGVS Variant":
    hgvs_str = st.text_input("HGVS Variant (e.g., NM_000546.6:c.743G>A)", value="NM_000546.6:c.743G>A")
elif input_mode == "Genomic Position (GRCh38)":
    genomic_str = st.text_input("GRCh38 Position (e.g., chr17:7674220-7674290)", value="chr17:7674220-7674290")
else:
    fasta_str = st.text_area("Paste FASTA Sequence", height=140)

if st.button("Resolve Target", type="primary"):
    with st.spinner("Retrieving reference sequence and common SNPs from Ensembl..."):
        try:
            if input_mode == "Gene + Exon":
                target = resolve_gene_exon(gene_sym, int(exon_num), flank_bp=500, maf_threshold=settings.maf_threshold)
            elif input_mode == "HGVS Variant":
                target = resolve_hgvs(hgvs_str, flank_bp=500, maf_threshold=settings.maf_threshold)
            elif input_mode == "Genomic Position (GRCh38)":
                target = resolve_genomic_position(genomic_str, flank_bp=500, maf_threshold=settings.maf_threshold)
            else:
                target = resolve_fasta(fasta_str)
            st.session_state["target"] = target
            st.session_state["confirmed"] = False
            st.session_state.pop("results", None)
        except Exception as exc:
            st.error(f"Error resolving target: {exc}")

if "target" in st.session_state:
    target = st.session_state["target"]
    st.subheader("Target Confirmation")
    st.info(
        f"**Target:** {target.display_name}  \n"
        f"**Assembly:** {target.assembly} | **Region:** {target.chromosome or 'N/A'}:"
        f"{target.target_start_genomic or 'N/A'}-{target.target_end_genomic or 'N/A'}  \n"
        f"**Transcript:** {target.transcript_version or 'N/A'} "
        f"({'MANE Select' if target.is_mane_select else 'Non-MANE / FASTA'})  \n"
        f"**Sequence Length:** {len(target.sequence)} bp | **SNP Check:** {target.snp_check_status}"
    )
    if st.checkbox("I confirm this is the correct target and transcript", key="confirm_box"):
        st.session_state["confirmed"] = True

# --- Step 2: Design Primers ---
if st.session_state.get("confirmed"):
    if st.button("Design Primers with Primer3", type="primary"):
        with st.spinner("Running Primer3 and thermodynamic checks..."):
            pairs = design_primers_for_target(st.session_state["target"], settings)
            if run_blast and pairs:
                with st.spinner("Running NCBI Human Genome BLAST specificity check..."):
                    for p in pairs[:5]:
                        check_pair_specificity(p, st.session_state["target"].chromosome, run_blast=True)
            else:
                for p in pairs:
                    check_pair_specificity(p, st.session_state["target"].chromosome, run_blast=False)
            st.session_state["results"] = pairs

# --- Step 3: Results ---
if "results" in st.session_state:
    pairs = st.session_state["results"]
    target = st.session_state["target"]
    st.header("2. Primer Design Results")
    st.caption(
        f"Tm calculated using SantaLucia 1998 with: Na+/K+={settings.mv_conc} mM, "
        f"Mg2+={settings.dv_conc} mM, dNTPs={settings.dntp_conc} mM, Primer={settings.dna_conc} nM."
    )

    if not pairs:
        st.error(
            "Primer3 returned 0 candidate pairs under the current constraints. "
            "Settings were NOT relaxed automatically. Please adjust parameters in the sidebar if needed."
        )
    else:
        rows = []
        for p in pairs:
            rows.append(
                {
                    "Pair #": p.pair_index,
                    "Status": "PASSED" if p.passed else "REJECTED",
                    "Score": p.score,
                    "Product (bp)": p.product_size,
                    "Left Primer (5'->3')": p.left_seq,
                    "Right Primer (5'->3')": p.right_seq,
                    "Left Tm (°C)": p.left_tm,
                    "Right Tm (°C)": p.right_tm,
                    "Tm Diff": p.tm_diff,
                    "Left GC%": p.left_gc,
                    "Right GC%": p.right_gc,
                    "Max Hairpin (°C)": max(p.left_hairpin_tm, p.right_hairpin_tm),
                    "Cross-Dimer (°C)": p.cross_dimer_tm,
                    "Specificity": p.specificity_status,
                    "Rejection Reason(s)": "; ".join(p.rejection_reasons) if p.rejection_reasons else "None",
                }
            )
        df = pd.DataFrame(rows)
        st.dataframe(df, use_container_width=True)

        passed_pairs = [p for p in pairs if p.passed]
        if passed_pairs:
            st.subheader("Top Pair Score Breakdown")
            st.json(passed_pairs[0].score_breakdown)

        st.subheader("Plain-Language Explanation")
        if llm_api_key.strip():
            explanation = explain_results_with_llm(target, settings, pairs, llm_api_key.strip())
        else:
            explanation = explain_results_builtin(target, settings, pairs)
        st.markdown(explanation)

        csv_data = df.to_csv(index=False).encode("utf-8")
        st.download_button(
            "Download Report (CSV)",
            data=csv_data,
            file_name="primer_design_report.csv",
            mime="text/csv",
        )
        st.info(f"**{DISCLAIMER}**")
