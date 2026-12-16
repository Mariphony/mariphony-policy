"""Case Study 01: Shipping Slowdown Corridor & Weighted SEL_24h Savings.

Models a commercial container-ship corridor slowdown (18 kn -> 11 kn) following
MacGillivray et al. (2019, DOI: 10.1121/1.5116140) and computes both broadband
source-level reduction and NOAA/NMFS (2024) v3.0 / Southall (2019) LF & HF
frequency-weighted SEL_24h savings.
"""

from __future__ import annotations

import math
from pathlib import Path

from mariphony_policy.thresholds.weighting import (
    GuidanceStandard,
    HearingGroup,
    compute_weighted_sel_24h_db,
)


def run_case_study() -> str:
    """Execute Case Study 01 and return a Markdown summary report."""
    v_fast_kn = 18.0
    v_slow_kn = 11.0
    delta_sl_db = 60.0 * math.log10(v_fast_kn / v_slow_kn)

    freqs_hz = [31.5, 63.0, 125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0]
    fast_bands_db = [118.0, 124.0, 122.0, 117.0, 112.0, 106.0, 100.0, 94.0, 88.0]
    slow_bands_db = [lvl - delta_sl_db for lvl in fast_bands_db]

    header = "| Standard | Group | 18 kn SEL_24h (dB) | 11 kn SEL_24h (dB) | Reduction (dB) |"
    lines = [
        "# Case Study 01: Shipping Slowdown Corridor (MacGillivray et al., 2019)",
        "",
        f"- **Speed reduction:** `{v_fast_kn:.1f} kn -> {v_slow_kn:.1f} kn`",
        f"- **Broadband source-level reduction (Delta SL):** `-{delta_sl_db:.2f} dB`",
        "",
        header,
        "| :--- | :--- | ---: | ---: | ---: |",
    ]
    for std in (GuidanceStandard.NMFS_2024_V3, GuidanceStandard.SOUTHALL_2019):
        for grp in (HearingGroup.LF, HearingGroup.HF):
            sel_fast = compute_weighted_sel_24h_db(
                freqs_hz, fast_bands_db, grp, duration_s=86_400.0, standard=std
            )
            sel_slow = compute_weighted_sel_24h_db(
                freqs_hz, slow_bands_db, grp, duration_s=86_400.0, standard=std
            )
            diff = sel_fast - sel_slow
            lines.append(
                f"| `{std.value}` | `{grp.value}` | `{sel_fast:.2f}` | "
                f"`{sel_slow:.2f}` | `-{diff:.2f}` |"
            )

    lines.extend(
        [
            "",
            "**References:** MacGillivray et al. (2019), *JASA*, 146(1), 340-351 "
            "(https://doi.org/10.1121/1.5116140); NOAA/NMFS (2024) Technical Guidance v3.0 "
            "(NMFS-OPR-71); Southall et al. (2019) (https://doi.org/10.1578/AM.45.2.2019.125).",
        ]
    )
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    report = run_case_study()
    out = Path(__file__).with_suffix(".md")
    out.write_text(report, encoding="utf-8")
    print(report)
