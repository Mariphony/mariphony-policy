"""Tests for reef acoustic enrichment planning and BACI tracking."""

from __future__ import annotations

from math import hypot, log10, pi, sin, sqrt

import pytest
from mariphony_physics import sound_absorption_db_per_km, sound_speed_m_s
from pydantic import ValidationError

from mariphony_policy.restoration import (
    SPL_SPREAD_LIMIT_DB,
    BaciPeriod,
    BaciRequest,
    BaciTracker,
    EnrichmentRequest,
    ReefSite,
    SpeakerSpec,
    evaluate_baci_period,
    near_field_min_distance_m,
    plan_enrichment,
    track_baci,
)
from mariphony_policy.restoration.enrichment import (
    _student_t_critical,
    _student_t_two_tailed_p,
)


def _site(**overrides: object) -> ReefSite:
    payload: dict[str, object] = {"latitude_deg": 44.6, "longitude_deg": -63.5}
    payload.update(overrides)
    return ReefSite(**payload)  # type: ignore[arg-type]


def _strong_period(label: str = "6 months", bonus: float = 0.0) -> BaciPeriod:
    return BaciPeriod(
        period_label=label,
        control_before=[10.1, 10.3, 9.9, 10.2],
        control_after=[10.4, 10.2, 10.6, 10.3],
        impact_before=[10.0, 10.2, 9.8, 10.1],
        impact_after=[15.1 + bonus, 15.4 + bonus, 14.9 + bonus, 15.2 + bonus],
    )


def _null_period(label: str = "12 months") -> BaciPeriod:
    return BaciPeriod(
        period_label=label,
        control_before=[10.2, 10.5, 9.8, 10.1, 10.4],
        control_after=[10.1, 10.6, 10.0, 10.3, 10.2],
        impact_before=[10.3, 9.9, 10.5, 10.0, 10.2],
        impact_after=[10.2, 10.4, 9.9, 10.1, 10.3],
    )


def _negative_period(label: str = "18 months") -> BaciPeriod:
    return BaciPeriod(
        period_label=label,
        control_before=[10.1, 10.3, 9.9, 10.2],
        control_after=[10.4, 10.2, 10.6, 10.3],
        impact_before=[10.0, 10.2, 9.8, 10.1],
        impact_after=[6.0, 6.2, 5.9, 6.1],
    )


def test_near_field_min_distance_matches_closed_form() -> None:
    distance = near_field_min_distance_m(200.0, 1_500.0, distortion_limit_db=3.0)
    expected = (1.0 / sqrt(10.0**0.3 - 1.0)) * 1_500.0 / (2.0 * pi * 200.0)
    assert distance == pytest.approx(expected)
    assert distance == pytest.approx(1.1966, abs=0.002)
    assert near_field_min_distance_m(200.0, 1_500.0, distortion_limit_db=6.0) < distance
    assert near_field_min_distance_m(400.0, 1_500.0) == pytest.approx(distance / 2.0)
    with pytest.raises(ValueError):
        near_field_min_distance_m(0.0, 1_500.0)
    with pytest.raises(ValueError):
        near_field_min_distance_m(200.0, 0.0)
    with pytest.raises(ValueError):
        near_field_min_distance_m(200.0, 1_500.0, distortion_limit_db=0.0)
    with pytest.raises(ValueError):
        near_field_min_distance_m(float("nan"), 1_500.0)


def test_default_plan_is_calibrated_and_ready() -> None:
    request = EnrichmentRequest(site=_site())
    plan = plan_enrichment(request)
    site = request.site
    expected_speed = float(sound_speed_m_s(20.0, 35.0, 8.0))
    expected_absorption = float(sound_absorption_db_per_km(20.0, 35.0, 8.0, 200.0, 8.1))
    assert plan.sound_speed_m_s == pytest.approx(expected_speed)
    assert plan.absorption.low_db_per_km == pytest.approx(expected_absorption, abs=1e-6)
    assert plan.absorption.low_db_per_km < plan.absorption.centre_db_per_km
    assert plan.absorption.centre_db_per_km < plan.absorption.high_db_per_km
    assert plan.placement_radius_m == pytest.approx(25.0)
    edge_distance = 25.0
    expected_loss = 20.0 * log10(edge_distance) + expected_absorption * edge_distance / 1000.0
    assert plan.transmission_loss_at_edge_db == pytest.approx(expected_loss, abs=0.01)
    assert plan.required_source_level_db == pytest.approx(115.0 + expected_loss, abs=0.02)
    assert plan.playback_gain_db == pytest.approx(plan.required_source_level_db - 160.0, abs=0.02)
    assert plan.playback_gain_db < 0.0
    assert plan.drive_voltage_vrms == pytest.approx(
        10.0 ** (plan.playback_gain_db / 20.0), abs=1e-3
    )
    assert plan.headroom_db == pytest.approx(175.0 - plan.required_source_level_db, abs=0.02)
    assert plan.feasible is True
    assert plan.warnings == ()
    assert plan.ready_for_deployment is True
    assert plan.speaker_spacing_m == pytest.approx(2.0 * 25.0 * sin(pi / 3.0), abs=0.002)
    assert len(plan.speakers) == 3
    for speaker in plan.speakers:
        assert hypot(speaker.x_m, speaker.y_m) == pytest.approx(25.0, abs=0.003)
        assert speaker.source_level_db == pytest.approx(plan.required_source_level_db, abs=0.01)
        assert speaker.depth_m == pytest.approx(3.2)
        assert speaker.distance_to_habitat_edge_m == pytest.approx(25.0)
    first = plan.speakers[0]
    assert first.x_m == pytest.approx(0.0)
    assert first.y_m == pytest.approx(25.0)
    assert first.latitude_deg > site.latitude_deg
    assert first.longitude_deg == pytest.approx(site.longitude_deg, abs=1e-4)
    assert plan.coverage.sample_count == 25
    assert plan.coverage.target_spl_db_at_edge == 115.0
    assert plan.coverage.max_spl_db > 115.0
    assert plan.coverage.min_spl_db >= 112.0
    assert plan.coverage.spread_db <= SPL_SPREAD_LIMIT_DB
    assert plan.coverage.spread_db == pytest.approx(
        plan.coverage.max_spl_db - plan.coverage.min_spl_db, abs=0.02
    )
    near_field = plan.near_field
    assert near_field.frequency_low_hz == 200.0
    assert near_field.min_listener_distance_m == pytest.approx(
        near_field_min_distance_m(200.0, plan.sound_speed_m_s, distortion_limit_db=3.0),
        abs=0.002,
    )
    assert near_field.nearest_habitat_distance_m == 25.0
    assert near_field.wavelength_m == pytest.approx(expected_speed / 200.0, abs=0.01)
    assert near_field.spherical_acceleration_db == pytest.approx(
        near_field.plane_wave_acceleration_db + near_field.near_field_boost_db,
        abs=0.02,
    )
    assert 0.0 <= near_field.near_field_boost_db < 0.1
    assert 35.0 < near_field.spherical_acceleration_db < 75.0
    assert near_field.compliant is True
    assert plan.protocol.total_hours == 180.0
    assert plan.protocol.duration_days == 30
    assert "starting 1 h after sunset" in plan.protocol.schedule


def test_gain_tracks_target_level_radius_and_speaker_sensitivity() -> None:
    base = plan_enrichment(EnrichmentRequest(site=_site()))
    louder = plan_enrichment(EnrichmentRequest(site=_site(), target_spl_db_at_edge=121.0))
    assert louder.required_source_level_db - base.required_source_level_db == pytest.approx(6.0)
    assert louder.playback_gain_db - base.playback_gain_db == pytest.approx(6.0)
    assert louder.drive_voltage_vrms / base.drive_voltage_vrms == pytest.approx(10.0**0.3, abs=0.01)
    larger = plan_enrichment(EnrichmentRequest(site=_site(habitat_radius_m=100.0)))
    expected_increase = 20.0 * log10(50.0 / 25.0)
    assert larger.placement_radius_m == 50.0
    assert larger.required_source_level_db - base.required_source_level_db == pytest.approx(
        expected_increase, abs=0.05
    )
    sensitive = plan_enrichment(
        EnrichmentRequest(
            site=_site(),
            speaker=SpeakerSpec(sensitivity_db_re_1upa_per_v=170.0),
        )
    )
    assert sensitive.playback_gain_db == pytest.approx(base.playback_gain_db - 10.0, abs=0.02)
    quieter_max = SpeakerSpec(max_source_level_db=130.0)
    infeasible = plan_enrichment(EnrichmentRequest(site=_site(), speaker=quieter_max))
    assert infeasible.feasible is False
    assert infeasible.headroom_db < 0.0
    assert infeasible.ready_for_deployment is False
    assert any("exceeds the speaker maximum" in warning for warning in infeasible.warnings)


def test_single_centre_speaker_flags_sound_field_spread() -> None:
    plan = plan_enrichment(EnrichmentRequest(site=_site(), speaker_count=1))
    assert plan.placement_radius_m == 0.0
    assert plan.speaker_spacing_m is None
    assert plan.speakers[0].x_m == 0.0
    assert plan.speakers[0].y_m == 0.0
    assert plan.speakers[0].latitude_deg == pytest.approx(44.6)
    assert plan.speakers[0].longitude_deg == pytest.approx(-63.5)
    assert plan.coverage.spread_db > SPL_SPREAD_LIMIT_DB
    assert plan.ready_for_deployment is False
    assert any("sound-field spread" in warning for warning in plan.warnings)


def test_small_habitat_with_strict_distortion_limit_violates_near_field() -> None:
    request = EnrichmentRequest(
        site=_site(habitat_radius_m=5.0),
        max_distortion_db=0.2,
    )
    plan = plan_enrichment(request)
    assert plan.placement_radius_m == 0.0
    assert plan.near_field.distortion_limit_db == 0.2
    assert plan.near_field.compliant is False
    assert plan.near_field.min_listener_distance_m > 5.0
    assert plan.near_field.nearest_habitat_distance_m == 5.0
    assert plan.near_field.near_field_boost_db > plan.near_field.distortion_limit_db
    assert plan.ready_for_deployment is False
    assert any("near-field limit" in warning for warning in plan.warnings)


def test_enrichment_request_validation() -> None:
    with pytest.raises(ValidationError, match="inside the speaker frequency range"):
        EnrichmentRequest(site=_site(), speaker=SpeakerSpec(min_frequency_hz=500.0))
    with pytest.raises(ValidationError):
        EnrichmentRequest(site=_site(), target_band_low_hz=100.0)
    with pytest.raises(ValidationError, match="greater than target_band_low_hz"):
        EnrichmentRequest(site=_site(), target_band_low_hz=2_000.0, target_band_high_hz=2_000.0)
    with pytest.raises(ValidationError, match=r"less than site\.depth_m"):
        EnrichmentRequest(site=_site(), speaker_depth_m=8.0)
    with pytest.raises(ValidationError):
        ReefSite(latitude_deg=44.6, longitude_deg=-63.5, temperature_c=28.0)
    with pytest.raises(ValidationError):
        SpeakerSpec(min_frequency_hz=4_000.0, max_frequency_hz=4_000.0)


def test_student_t_p_value_and_critical_value_accuracy() -> None:
    assert _student_t_two_tailed_p(2.7764451051977987, 4) == pytest.approx(0.05, abs=1e-6)
    assert _student_t_two_tailed_p(2.228138851986274, 10) == pytest.approx(0.05, abs=1e-5)
    assert _student_t_two_tailed_p(1.959963984540054, 10_000) == pytest.approx(0.05, abs=5e-4)
    assert _student_t_two_tailed_p(0.0, 12) == pytest.approx(1.0)
    assert _student_t_two_tailed_p(-2.228138851986274, 10) == pytest.approx(0.05, abs=1e-5)
    assert _student_t_critical(4, 0.05) == pytest.approx(2.776445, abs=1e-4)
    assert _student_t_critical(10, 0.05) == pytest.approx(2.228139, abs=1e-4)
    assert _student_t_critical(30, 0.05) == pytest.approx(2.042272, abs=1e-4)
    assert _student_t_critical(10, 0.01) > _student_t_critical(10, 0.10)
    with pytest.raises(ValueError):
        _student_t_two_tailed_p(1.0, 0)
    with pytest.raises(ValueError):
        _student_t_two_tailed_p(float("nan"), 4)
    with pytest.raises(ValueError):
        _student_t_critical(4, 1.5)


def test_baci_period_reports_effect_size_p_value_and_interval() -> None:
    result = evaluate_baci_period(_strong_period())
    assert result.period_label == "6 months"
    assert result.control_before_mean == pytest.approx(10.125)
    assert result.control_after_mean == pytest.approx(10.375)
    assert result.impact_before_mean == pytest.approx(10.025)
    assert result.impact_after_mean == pytest.approx(15.15)
    assert result.control_change == pytest.approx(0.25)
    assert result.impact_change == pytest.approx(5.125)
    assert result.effect_size == pytest.approx(4.875, abs=1e-6)
    assert result.degrees_of_freedom == 12
    assert result.standard_error > 0.0
    assert result.t_statistic is not None
    assert result.t_statistic == pytest.approx(result.effect_size / result.standard_error, abs=1e-4)
    assert result.p_value < 0.001
    assert result.significant is True
    assert result.positive is True
    assert result.ci_low > 0.0
    assert result.ci_low < result.effect_size < result.ci_high
    assert result.confidence_level == pytest.approx(0.95)


def test_baci_null_effect_is_not_significant() -> None:
    result = evaluate_baci_period(_null_period())
    assert result.effect_size == pytest.approx(-0.04, abs=0.1)
    assert result.p_value > 0.05
    assert result.significant is False
    assert result.positive is False
    assert result.ci_low < 0.0 < result.ci_high
    assert result.degrees_of_freedom == 16


def test_baci_negative_effect_is_not_positive_recovery() -> None:
    result = evaluate_baci_period(_negative_period())
    assert result.effect_size < 0.0
    assert result.significant is True
    assert result.positive is False


def test_baci_ci_narrows_with_larger_alpha() -> None:
    wide = evaluate_baci_period(_strong_period(), alpha=0.01)
    narrow = evaluate_baci_period(_strong_period(), alpha=0.10)
    assert wide.effect_size == narrow.effect_size
    assert wide.standard_error == narrow.standard_error
    assert (wide.ci_high - wide.ci_low) > (narrow.ci_high - narrow.ci_low)
    assert wide.confidence_level == pytest.approx(0.99)
    assert narrow.confidence_level == pytest.approx(0.90)


def test_baci_degenerate_zero_variance_cases() -> None:
    perfect = BaciPeriod(
        period_label="perfect",
        control_before=[10.0, 10.0],
        control_after=[10.0, 10.0],
        impact_before=[10.0, 10.0],
        impact_after=[15.0, 15.0],
    )
    result = evaluate_baci_period(perfect)
    assert result.effect_size == pytest.approx(5.0)
    assert result.standard_error == 0.0
    assert result.t_statistic is None
    assert result.p_value == 0.0
    assert result.significant is True
    assert result.positive is True
    assert result.ci_low == result.ci_high == 5.0
    flat = BaciPeriod(
        period_label="flat",
        control_before=[10.0, 10.0],
        control_after=[10.0, 10.0],
        impact_before=[10.0, 10.0],
        impact_after=[10.0, 10.0],
    )
    flat_result = evaluate_baci_period(flat)
    assert flat_result.effect_size == 0.0
    assert flat_result.t_statistic == 0.0
    assert flat_result.p_value == 1.0
    assert flat_result.significant is False
    assert flat_result.positive is False


def test_baci_sustained_recovery_requires_two_positive_periods() -> None:
    single = track_baci(BaciRequest(periods=[_strong_period()]))
    assert single.sustained_recovery is False
    assert single.positive_period_count == 1
    assert single.total_period_count == 1
    assert single.summary.startswith("Partial recovery")

    sustained = track_baci(
        BaciRequest(periods=[_strong_period("6 months"), _strong_period("12 months", 0.2)])
    )
    assert sustained.sustained_recovery is True
    assert sustained.positive_period_count == 2
    assert sustained.total_period_count == 2
    assert sustained.summary.startswith("Sustained recovery")
    assert [period.period_label for period in sustained.periods] == ["6 months", "12 months"]

    interrupted = track_baci(
        BaciRequest(periods=[_strong_period("6 months"), _null_period("12 months")])
    )
    assert interrupted.sustained_recovery is False
    assert interrupted.positive_period_count == 1
    assert interrupted.summary.startswith("Partial recovery")

    delayed = track_baci(
        BaciRequest(
            periods=[
                _null_period("6 months"),
                _strong_period("12 months"),
                _strong_period("18 months", 0.2),
            ]
        )
    )
    assert delayed.sustained_recovery is True
    assert delayed.positive_period_count == 2
    assert delayed.summary.startswith("Sustained recovery")

    negative = track_baci(BaciRequest(periods=[_negative_period()]))
    assert negative.sustained_recovery is False
    assert negative.positive_period_count == 0
    assert negative.summary.startswith("No significant positive")


def test_baci_min_effect_size_blocks_trivial_recovery() -> None:
    result = track_baci(
        BaciRequest(
            metric="coral_recruit_density",
            unit="recruits/m²",
            min_effect_size=10.0,
            periods=[_strong_period("6 months"), _strong_period("12 months")],
        )
    )
    assert result.periods[0].significant is True
    assert result.periods[0].positive is False
    assert result.sustained_recovery is False
    assert result.positive_period_count == 0
    assert result.metric == "coral_recruit_density"


def test_baci_tracker_adds_periods_and_validates_state() -> None:
    tracker = BaciTracker(metric="larval_settlement_per_m2", unit="settlers/m²")
    with pytest.raises(ValueError, match="add at least one"):
        tracker.summary()
    first = tracker.add_period(_strong_period("3 months"))
    assert first.positive is True
    assert tracker.summary().sustained_recovery is False
    tracker.add_period(_strong_period("6 months", 0.1))
    summary = tracker.summary()
    assert summary.sustained_recovery is True
    assert summary.total_period_count == 2
    assert summary.alpha == pytest.approx(0.05)
    with pytest.raises(ValueError, match="alpha"):
        BaciTracker(alpha=0.6)
    with pytest.raises(ValueError, match="min_effect_size"):
        BaciTracker(min_effect_size=-1.0)
    with pytest.raises(ValidationError):
        BaciPeriod(
            period_label="short",
            control_before=[1.0],
            control_after=[1.0, 2.0],
            impact_before=[1.0, 2.0],
            impact_after=[1.0, 2.0],
        )
