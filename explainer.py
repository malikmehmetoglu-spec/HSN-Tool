"""Plain-language explainer for Primer3 results (never creates or edits sequences)."""

from __future__ import annotations

import requests

from primer_designer import DesignSettings, PrimerPairResult
from sequence_fetcher import TargetInfo


def explain_results_builtin(
    target: TargetInfo, settings: DesignSettings, pairs: list[PrimerPairResult]
) -> str:
    """Deterministic plain-language summary of the computational primer design."""
    passed = [p for p in pairs if p.passed]
    rejected = [p for p in pairs if not p.passed]

    lines = [
        f"### Plain-Language Summary for {target.display_name}",
        f"- **Purpose:** {settings.purpose}",
        f"- **Transcript:** {target.transcript_version or 'N/A'} "
        f"({'MANE Select' if target.is_mane_select else 'Non-MANE / FASTA'})",
        f"- **Common SNP Check:** {target.snp_check_status}",
        f"- **Candidates Evaluated:** {len(pairs)} pairs total — **{len(passed)} passed**, **{len(rejected)} rejected**.",
    ]

    if not passed:
        lines.append(
            "\n**Result:** No primer pairs passed all quality and safety checks under the current settings. "
            "Settings were NOT relaxed automatically. Review the rejection reasons below or adjust parameters manually."
        )
    else:
        best = passed[0]
        lines.append(
            f"\n**Top Ranked Pair (Pair #{best.pair_index}, Score: {best.score}/100):**\n"
            f"- Produces a **{best.product_size} bp** amplicon.\n"
            f"- Melting temperatures are well-matched: Left **{best.left_tm} °C**, Right **{best.right_tm} °C** "
            f"(difference: {best.tm_diff} °C).\n"
            f"- GC content is balanced (Left {best.left_gc}%, Right {best.right_gc}%).\n"
            f"- Secondary structure risk is low (max hairpin {max(best.left_hairpin_tm, best.right_hairpin_tm)} °C, "
            f"cross-dimer {best.cross_dimer_tm} °C).\n"
            f"- Specificity status: **{best.specificity_status}**."
        )

    return "\n".join(lines)


def explain_results_with_llm(
    target: TargetInfo,
    settings: DesignSettings,
    pairs: list[PrimerPairResult],
    api_key: str,
    base_url: str = "https://api.openai.com/v1",
    model: str = "gpt-4o-mini",
) -> str:
    """Optional LLM explanation of existing Primer3 results. Never invents or edits sequences."""
    summary_data = explain_results_builtin(target, settings, pairs)
    prompt = (
        "You are a molecular diagnostics specialist explaining PCR/Sanger primer design results "
        "to a laboratory user with no coding experience. "
        "STRICT RULE: Never invent, modify, or output any new primer sequence. Only explain the "
        "computational results provided below in clear, simple language.\n\n"
        f"{summary_data}"
    )
    try:
        resp = requests.post(
            f"{base_url.rstrip('/')}/chat/completions",
            headers={"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"},
            json={
                "model": model,
                "messages": [{"role": "user", "content": prompt}],
                "temperature": 0.2,
            },
            timeout=25,
        )
        resp.raise_for_status()
        return resp.json()["choices"][0]["message"]["content"]
    except Exception as exc:
        return f"{summary_data}\n\n*(LLM explanation unavailable: {exc})*"
