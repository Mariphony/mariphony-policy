"""Case Study 03: Coral Reef Acoustic Enrichment & BACI Recruitment Trial.

Calibrates underwater loudspeaker playback for degraded coral reef restoration
following Gordon et al. (2019, DOI: 10.1038/s41467-019-13186-2) with near-field
particle-motion checks and evaluates a multi-period BACI recruitment trial.
"""

from __future__ import annotations

from pathlib import Path

from mariphony_policy.restoration import (
    BaciPeriod,
    BaciRequest,
    EnrichmentRequest,
    ReefSite,
    plan_enrichment,
    track_baci,
)


def run_case_study() -> str:
    """Execute Case Study 03 and return a Markdown BACI restoration summary."""
    site = ReefSite(
        site_id="gbr-patch-b",
        name="Great Barrier Reef Degraded Patch B",
        latitude_deg=-14.68,
        longitude_deg=145.46,
        habitat_radius_m=30.0,
        depth_m=6.0,
        temperature_c=22.0,
        salinity_psu=35.0,
        ph=8.05,
    )
    plan = plan_enrichment(
        EnrichmentRequest(
            site=site,
            speaker_count=3,
            target_band_low_hz=200.0,
            target_band_high_hz=2000.0,
            target_spl_db_at_edge=114.0,
            playback_duration_days=42,
            playback_hours_per_night=6.0,
        )
    )
    baci = track_baci(
        BaciRequest(
            metric="juvenile_damselfish_recruitment",
            unit="fish/patch",
            periods=[
                BaciPeriod(
                    period_label="Week 2",
                    control_before=[8.0, 9.0, 7.5, 8.5],
                    control_after=[8.2, 8.8, 7.9, 8.4],
                    impact_before=[7.8, 8.6, 8.1, 8.0],
                    impact_after=[13.2, 14.1, 12.8, 13.7],
                ),
                BaciPeriod(
                    period_label="Week 6",
                    control_before=[8.0, 9.0, 7.5, 8.5],
                    control_after=[8.5, 9.1, 8.2, 8.7],
                    impact_before=[7.8, 8.6, 8.1, 8.0],
                    impact_after=[16.4, 17.2, 15.9, 16.8],
                ),
            ],
        )
    )

    latest = baci.periods[-1]
    lines = [
        "# Case Study 03: Coral Reef Acoustic Enrichment BACI Trial (Gordon et al., 2019)",
        "",
        f"- **Site:** `{plan.site.name}` (radius `{plan.site.habitat_radius_m:.0f} m`, "
        f"depth `{plan.site.depth_m:.1f} m`)",
        f"- **Speakers:** `{len(plan.speakers)}` @ required SL "
        f"`{plan.required_source_level_db:.1f} dB re 1 uPa @ 1 m`",
        f"- **Near-Field Limit:** `{plan.near_field.min_listener_distance_m:.2f} m` "
        f"(compliant: `{plan.near_field.compliant}`)",
        f"- **Sustained BACI Recovery:** `{baci.sustained_recovery}` "
        f"(latest effect `{latest.effect_size:+.2f} {baci.unit}`, p=`{latest.p_value:.4g}`)",
        "",
        "**Reference:** Gordon, T. A. C., et al. (2019). Acoustic enrichment can enhance fish "
        "community development on degraded coral reef habitat. *Nature Communications*, "
        "10(1), 5414. https://doi.org/10.1038/s41467-019-13186-2",
    ]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    report = run_case_study()
    out = Path(__file__).with_suffix(".md")
    out.write_text(report, encoding="utf-8")
    print(report)
