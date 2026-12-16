"""Tests for EIA Markdown/HTML report generation."""

from __future__ import annotations

from math import pi

import pytest
from pydantic import ValidationError

from mariphony_policy.eia import (
    AcousticFootprint,
    EiaRequest,
    PcodTrajectory,
    ProjectMetadata,
    ProtectedArea,
    generate_eia_report,
)
from mariphony_policy.thresholds import (
    AcousticExposure,
    EvaluationStatus,
    TaxonEvaluation,
    evaluate_exposure,
)


def _particle_motion_evaluations() -> list[TaxonEvaluation]:
    exposure = AcousticExposure(
        scenario_id="seabed-vibration",
        spl_rms_db=105.0,
        spl_peak_db=110.0,
        sel_cum_db=105.0,
        particle_acceleration_db=118.0,
    )
    return list(evaluate_exposure(exposure).taxon_results)


def _request(
    project: ProjectMetadata,
    footprints: list[AcousticFootprint],
    evaluations: list[TaxonEvaluation],
    *,
    pcod: PcodTrajectory | None = None,
    protected_area: ProtectedArea | None = None,
    rulebook_version: str = "2026.1",
) -> EiaRequest:
    return EiaRequest(
        project=project,
        footprints=footprints,
        evaluations=evaluations,
        pcod=pcod,
        protected_area=protected_area,
        rulebook_version=rulebook_version,
    )


def test_pcod_trajectory_validation_and_derived_metrics() -> None:
    trajectory = PcodTrajectory(
        years=[2026, 2031, 2046],
        baseline_population=[340.0, 450.0, 591.0],
        scenario_population=[340.0, 370.0, 406.0],
    )
    assert trajectory.scenario_change_pct() == pytest.approx((406.0 - 340.0) / 340.0 * 100.0)
    assert trajectory.baseline_change_pct() == pytest.approx((591.0 - 340.0) / 340.0 * 100.0)
    assert trajectory.avoided_loss() == pytest.approx(185.0)
    zero_start = PcodTrajectory(
        years=[2026, 2027],
        baseline_population=[0.0, 5.0],
        scenario_population=[0.0, 2.0],
    )
    assert zero_start.scenario_change_pct() is None
    assert zero_start.baseline_change_pct() is None
    with pytest.raises(ValidationError, match="equal length"):
        PcodTrajectory(
            years=[2026, 2031, 2046],
            baseline_population=[1.0, 2.0],
            scenario_population=[1.0, 2.0],
        )
    with pytest.raises(ValidationError, match="strictly increasing"):
        PcodTrajectory(
            years=[2026, 2026],
            baseline_population=[1.0, 2.0],
            scenario_population=[1.0, 2.0],
        )
    with pytest.raises(ValidationError, match="negative"):
        PcodTrajectory(
            years=[2026, 2027],
            baseline_population=[1.0, -2.0],
            scenario_population=[1.0, 2.0],
        )


def test_footprint_and_project_validation() -> None:
    footprint = AcousticFootprint(
        footprint_id="FP-01",
        label="Pile driver",
        source_type="impact pile driver",
        latitude_deg=44.0,
        longitude_deg=-63.0,
        frequency_min_hz=20.0,
        frequency_max_hz=2_000.0,
        source_level_db=205.0,
        radius_m=1_000.0,
        duration_hours=10.0,
    )
    assert footprint.effective_area_km2() == pytest.approx(pi * 1_000.0**2 / 1_000_000.0)
    explicit = footprint.model_copy(update={"area_km2": 7.5})
    assert explicit.effective_area_km2() == 7.5
    with pytest.raises(ValidationError, match="frequency_max_hz"):
        AcousticFootprint(
            footprint_id="FP-02",
            label="Bad band",
            source_type="vessel",
            latitude_deg=44.0,
            longitude_deg=-63.0,
            frequency_min_hz=1_000.0,
            frequency_max_hz=1_000.0,
            source_level_db=180.0,
            radius_m=100.0,
            duration_hours=1.0,
        )
    with pytest.raises(ValidationError):
        ProjectMetadata(
            project_id="P-1",
            project_name="Bad latitude",
            developer="Dev",
            activity_type="survey",
            country="Canada",
            region="Shelf",
            latitude_deg=120.0,
            longitude_deg=-63.0,
            start_date="2026-06-01",  # type: ignore[arg-type]
            duration_days=10,
        )


def test_report_renders_markdown_and_self_contained_html(
    sample_project: ProjectMetadata,
    sample_footprints: list[AcousticFootprint],
    sample_pcod: PcodTrajectory,
    sample_protected_area: ProtectedArea,
) -> None:
    evaluations = _particle_motion_evaluations()
    report = generate_eia_report(
        _request(
            sample_project,
            sample_footprints,
            evaluations,
            pcod=sample_pcod,
            protected_area=sample_protected_area,
        )
    )
    assert report.report_id.startswith("EIA-NS-OWF-07-")
    assert report.generated_at.tzinfo is not None
    assert report.rulebook_version == "2026.1"
    assert report.determination is EvaluationStatus.FAIL
    assert report.pass_count == 4
    assert report.fail_count == 4
    assert report.caution_count == 0
    assert len(report.recommendations) == 4
    assert any("particle_acceleration_db" in rec for rec in report.recommendations)
    assert any("reduce" in rec and "3.0" in rec for rec in report.recommendations)

    markdown = report.markdown
    assert markdown.startswith("# Environmental Impact Assessment and Acoustic Zoning Report")
    assert "Scotian Shelf Offshore Wind Phase 1" in markdown
    assert "EIA-NS-OWF-07-" in markdown
    assert "**FAIL**" in markdown
    assert "## 3. Acoustic footprints" in markdown
    assert "| FP-01: Impact pile-driver |" in markdown
    assert "Total insonified area:" in markdown
    assert "Gully Marine Protected Area" in markdown
    assert "Maximum vessel speed 10 knots from June to October." in markdown
    assert "## 5. Multi-taxa threshold evaluation" in markdown
    assert "| Taxon group | Status | Governing metric |" in markdown
    assert "Ziphiidae (beaked whales) - strict sonar ceiling" in markdown
    assert "#### Teleost fishes without swim bladder — FAIL" in markdown
    assert "## 6. PCoD population trajectory" in markdown
    assert "| 2046 | 591.0 | 406.0 |" in markdown
    assert "+19.4%" in markdown
    assert "+73.8%" in markdown
    assert "185.0 animals" in markdown
    assert "## 7. Determination and conditions" in markdown
    assert "## 8. References" in markdown
    assert "NOAA Fisheries (2024)" in markdown
    assert "## 9. Scope and limitations" in markdown

    html = report.html
    assert html.startswith("<!DOCTYPE html>")
    assert html.rstrip().endswith("</html>")
    assert '<html lang="en">' in html
    assert "<style>" in html
    assert "@page" in html
    assert "@media print" in html
    assert "size: A4" in html
    assert "<script" not in html.lower()
    assert "<link" not in html.lower()
    assert "http://" not in html
    assert "https://" not in html
    assert "url(" not in html
    assert '<span class="determination-value">FAIL</span>' in html
    assert 'class="badge badge-fail"' in html
    assert 'class="badge badge-pass"' in html
    assert "Scotian Shelf Offshore Wind Phase 1" in html
    assert "Gully Marine Protected Area" in html
    assert "FP-02" in html
    assert "Total insonified area:" in html
    assert "Recommended conditions and mitigation" in html
    assert "Particle motion is screened with rms particle acceleration." in html
    assert html.count("<table>") == html.count("</table>")
    assert html.count("<section") == html.count("</section>")


def test_pass_report_without_optional_sections(
    sample_project: ProjectMetadata,
    sample_footprints: list[AcousticFootprint],
) -> None:
    evaluations = list(
        evaluate_exposure(
            AcousticExposure(
                scenario_id="quiet",
                spl_rms_db=110.0,
                spl_peak_db=115.0,
                sel_cum_db=110.0,
                particle_acceleration_db=70.0,
            )
        ).taxon_results
    )
    report = generate_eia_report(_request(sample_project, sample_footprints, evaluations))
    assert report.determination is EvaluationStatus.PASS
    assert report.fail_count == 0
    assert report.caution_count == 0
    assert len(report.recommendations) == 1
    assert "No threshold exceedance" in report.recommendations[0]
    assert "No marine protected area designation was supplied" in report.markdown
    assert "No PCoD trajectory was supplied" in report.markdown
    assert "not assessed" in report.markdown
    assert "communication_space_loss_pct" in report.markdown
    assert "determination-pass" in report.html
    assert "No PCoD trajectory was supplied" in report.html


def test_caution_report_recommends_holding_caution_metric(
    sample_project: ProjectMetadata,
    sample_footprints: list[AcousticFootprint],
) -> None:
    evaluations = list(
        evaluate_exposure(
            AcousticExposure(
                scenario_id="masking-1db",
                spl_rms_db=110.0,
                spl_peak_db=115.0,
                sel_cum_db=110.0,
                particle_acceleration_db=70.0,
                baseline_band_noise_db=100.0,
                exposed_band_noise_db=101.0,
            )
        ).taxon_results
    )
    report = generate_eia_report(_request(sample_project, sample_footprints, evaluations))
    assert report.determination is EvaluationStatus.CAUTION
    assert report.caution_count == 8
    assert any("hold communication_space_loss_pct" in rec for rec in report.recommendations)
    assert "determination-caution" in report.html
    assert "Additional mitigation and monitoring are required before approval." in report.html


def test_html_escapes_project_text_and_markdown_keeps_content(
    sample_footprints: list[AcousticFootprint],
) -> None:
    hostile_project = ProjectMetadata(
        project_id="XSS-1",
        project_name="<script>alert('reef')</script> & Friends",
        developer="Dev <b>One</b>",
        activity_type="survey",
        country="Canada",
        region="Shelf <north>",
        latitude_deg=44.0,
        longitude_deg=-63.0,
        start_date="2026-06-01",  # type: ignore[arg-type]
        duration_days=5,
        description="<img src=x onerror=alert(1)> description",
    )
    report = generate_eia_report(
        _request(hostile_project, sample_footprints, _particle_motion_evaluations())
    )
    assert "<script>alert" not in report.html
    assert "&lt;script&gt;alert(&#39;reef&#39;)&lt;/script&gt;" in report.html
    assert "&amp; Friends" in report.html
    assert "&lt;b&gt;One&lt;/b&gt;" in report.html
    assert "&lt;img src=x onerror=alert(1)&gt;" in report.html
    assert "<script>alert('reef')</script>" in report.markdown


def test_duplicate_ids_and_unknown_rulebook_are_rejected(
    sample_project: ProjectMetadata,
    sample_footprints: list[AcousticFootprint],
) -> None:
    evaluations = _particle_motion_evaluations()
    with pytest.raises(ValidationError, match="duplicate footprint_id"):
        _request(sample_project, [sample_footprints[0], sample_footprints[0]], evaluations)
    with pytest.raises(ValidationError, match="duplicate taxon groups"):
        _request(sample_project, sample_footprints, [evaluations[0], evaluations[0]])
    with pytest.raises(ValidationError):
        _request(sample_project, [], evaluations)
    unknown = _request(
        sample_project,
        sample_footprints,
        evaluations,
        rulebook_version="1999.0",
    )
    with pytest.raises(KeyError, match="not registered"):
        generate_eia_report(unknown)
