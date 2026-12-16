"""Case Study 02: Deep-Sea Mining Collector + Plume Multi-Taxa EIA Compliance.

Evaluates a Clarion-Clipperton Zone polymetallic nodule collector + midwater
dewatering plume (Williams et al., 2022, DOI: 10.1126/science.abo2804) against
Rulebook 2026.1 (pressure, particle motion, communication masking, Ziphiidae
ceiling) and NMFS 2024 v3.0 / Southall 2019 weighted SEL_24h limits.
"""

from __future__ import annotations

from pathlib import Path

from mariphony_policy.thresholds import (
    AcousticExposure,
    SourceImpulsivity,
    SpectralExposureInput,
    evaluate_exposure,
)


def run_case_study() -> str:
    """Execute Case Study 02 and return a Markdown compliance summary."""
    exposure = AcousticExposure(
        scenario_id="ccz-nodule-mining-2km",
        spl_rms_db=138.0,
        spl_peak_db=156.0,
        sel_cum_db=187.4,
        particle_acceleration_db=116.0,
        baseline_band_noise_db=72.0,
        exposed_band_noise_db=104.0,
    )
    spectrum = SpectralExposureInput(
        frequencies_hz=[63.0, 125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0],
        band_levels_db=[124.0, 129.0, 132.0, 131.0, 127.0, 121.0, 115.0, 108.0],
        duration_s=86_400.0,
        impulsivity=SourceImpulsivity.NON_IMPULSIVE,
    )
    result = evaluate_exposure(exposure, spectrum=spectrum)

    header = (
        "| Standard | Group | Weighted SEL_24h (dB) | Injury Limit (dB) | Margin (dB) | Status |"
    )
    lines = [
        "# Case Study 02: Deep-Sea Mining Multi-Taxa EIA (Williams et al., 2022)",
        "",
        f"- **Scenario:** `{exposure.scenario_id}` (2 km horizontal range)",
        f"- **Overall Rulebook 2026.1 Status:** **{result.overall_status.value}**",
        f"- **Communication-Space Masking Loss:** `{result.masking_loss_pct:.1f}%`",
        f"- **Failing Groups ({result.fail_count}/8):** "
        + ", ".join(f"`{g.value}`" for g in result.failing_groups),
        "",
        "## NMFS 2024 v3.0 & Southall 2019 Weighted SEL_24h Margins",
        "",
        header,
        "| :--- | :--- | ---: | ---: | ---: | :--- |",
    ]
    for w in result.weighted_assessments:
        lines.append(
            f"| `{w.standard.value}` | `{w.hearing_group.value}` | "
            f"`{w.weighted_sel_24h_db:.2f}` | `{w.injury_sel_limit_db:.1f}` | "
            f"`{w.sel_margin_to_injury_db:+.2f}` | **{w.status}** |"
        )
    lines.extend(
        [
            "",
            "**References:** Williams et al. (2022), *Science*, 377(6602), 157-158 "
            "(https://doi.org/10.1126/science.abo2804); Popper & Hawkins (2018), *JASA*, "
            "143(1), 470-488 (https://doi.org/10.1121/1.5021594).",
        ]
    )
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    report = run_case_study()
    out = Path(__file__).with_suffix(".md")
    out.write_text(report, encoding="utf-8")
    print(report)
