"""Tests for the versioned multi-taxa acoustic impact rulebook."""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from mariphony_policy.thresholds import (
    DEFAULT_RULEBOOK,
    RULEBOOK_VERSION,
    RULEBOOKS,
    AcousticExposure,
    EvaluationStatus,
    TaxonGroup,
    ThresholdPair,
    communication_space_loss_pct,
    evaluate_exposure,
    get_rulebook,
)


def test_rulebook_is_complete_versioned_and_immutable() -> None:
    assert DEFAULT_RULEBOOK.version == RULEBOOK_VERSION
    assert set(DEFAULT_RULEBOOK.rules) == set(TaxonGroup)
    assert DEFAULT_RULEBOOK.amendment_history
    assert DEFAULT_RULEBOOK.references
    assert RULEBOOKS[RULEBOOK_VERSION] is DEFAULT_RULEBOOK
    assert get_rulebook(RULEBOOK_VERSION) is DEFAULT_RULEBOOK
    for group in TaxonGroup:
        rule = DEFAULT_RULEBOOK.rule_for(group)
        assert rule.group is group
        assert rule.communication_band_hz[1] > rule.communication_band_hz[0]
        assert rule.spl_rms_db.caution < rule.spl_rms_db.fail
        assert rule.particle_acceleration_db.caution < rule.particle_acceleration_db.fail
    with pytest.raises(KeyError, match="not registered"):
        get_rulebook("1999.0")
    with pytest.raises(ValidationError):
        DEFAULT_RULEBOOK.version = "tampered"


def test_ziphiidae_rule_is_stricter_than_other_cetaceans() -> None:
    ziphiidae = DEFAULT_RULEBOOK.rule_for(TaxonGroup.ZIPHIIDAE)
    other_cetaceans = [
        DEFAULT_RULEBOOK.rule_for(group)
        for group in (
            TaxonGroup.LOW_FREQUENCY_CETACEAN,
            TaxonGroup.MID_FREQUENCY_CETACEAN,
            TaxonGroup.HIGH_FREQUENCY_CETACEAN,
        )
    ]
    assert ziphiidae.behavioural_ceiling_spl_rms_db == 120.0
    assert ziphiidae.spl_rms_db.caution == 120.0
    for other in other_cetaceans:
        assert ziphiidae.spl_rms_db.caution < other.spl_rms_db.caution
        assert ziphiidae.spl_rms_db.fail < other.spl_rms_db.fail
        assert ziphiidae.spl_peak_db.fail < other.spl_peak_db.fail
        assert ziphiidae.sel_cum_db.fail < other.sel_cum_db.fail
        assert other.behavioural_ceiling_spl_rms_db is None


def test_threshold_pair_requires_strictly_increasing_limits() -> None:
    pair = ThresholdPair(caution=10.0, fail=20.0)
    assert pair.caution == 10.0
    with pytest.raises(ValidationError):
        ThresholdPair(caution=20.0, fail=20.0)
    with pytest.raises(ValidationError):
        ThresholdPair(caution=20.0, fail=10.0)


def test_communication_space_loss_formula_and_validation() -> None:
    assert communication_space_loss_pct(100.0, 100.0) == 0.0
    assert communication_space_loss_pct(100.0, 97.0) == 0.0
    assert communication_space_loss_pct(100.0, 103.0) == pytest.approx(60.1893, abs=1e-3)
    assert communication_space_loss_pct(100.0, 110.0) == pytest.approx(
        (1.0 - 10.0 ** (-20.0 / 15.0)) * 100.0
    )
    assert communication_space_loss_pct(100.0, 140.0) == pytest.approx(99.95, abs=0.1)
    assert communication_space_loss_pct(100.0, 101.5) == pytest.approx(36.904, abs=1e-3)
    with pytest.raises(ValueError):
        communication_space_loss_pct(float("nan"), 100.0)
    with pytest.raises(ValueError):
        communication_space_loss_pct(100.0, 103.0, spreading_log10_r=0.0)
    with pytest.raises(ValueError):
        communication_space_loss_pct(100.0, 103.0, dimensions=-1.0)


def test_quiet_exposure_passes_every_group(quiet_exposure: AcousticExposure) -> None:
    result = evaluate_exposure(quiet_exposure)
    assert result.rulebook_version == RULEBOOK_VERSION
    assert result.overall_status is EvaluationStatus.PASS
    assert result.pass_count == len(TaxonGroup)
    assert result.caution_count == 0
    assert result.fail_count == 0
    assert result.failing_groups == ()
    assert result.masking_loss_pct is None
    assert result.unassessed_metrics == ("communication_space_loss_pct",)
    for taxon in result.taxon_results:
        assert taxon.status is EvaluationStatus.PASS
        assert taxon.governing_margin is not None
        assert taxon.governing_margin > 0.0
        masking_check = taxon.checks[-1]
        assert masking_check.status is EvaluationStatus.NOT_ASSESSED
        assert masking_check.measured is None


def test_beaked_whale_strict_threshold_triggers_caution() -> None:
    exposure = AcousticExposure(
        scenario_id="sonar-caution",
        spl_rms_db=130.0,
        spl_peak_db=140.0,
        sel_cum_db=130.0,
        particle_acceleration_db=80.0,
    )
    result = evaluate_exposure(exposure)
    by_group = {taxon.group: taxon for taxon in result.taxon_results}
    ziphiidae = by_group[TaxonGroup.ZIPHIIDAE]
    assert ziphiidae.status is EvaluationStatus.CAUTION
    assert ziphiidae.behavioural_ceiling_exceeded is True
    assert ziphiidae.governing_metric == "spl_rms_db"
    assert ziphiidae.governing_margin == pytest.approx(10.0)
    assert by_group[TaxonGroup.LOW_FREQUENCY_CETACEAN].status is EvaluationStatus.PASS
    assert by_group[TaxonGroup.MID_FREQUENCY_CETACEAN].status is EvaluationStatus.PASS
    assert by_group[TaxonGroup.HIGH_FREQUENCY_CETACEAN].status is EvaluationStatus.PASS
    assert result.overall_status is EvaluationStatus.CAUTION
    assert result.caution_count == 1
    assert result.fail_count == 0


def test_beaked_whale_strict_threshold_triggers_fail_where_others_pass(
    beaked_fail_exposure: AcousticExposure,
) -> None:
    result = evaluate_exposure(beaked_fail_exposure)
    by_group = {taxon.group: taxon for taxon in result.taxon_results}
    ziphiidae = by_group[TaxonGroup.ZIPHIIDAE]
    assert ziphiidae.status is EvaluationStatus.FAIL
    assert ziphiidae.behavioural_ceiling_exceeded is True
    assert ziphiidae.governing_metric == "spl_rms_db"
    assert ziphiidae.governing_margin == pytest.approx(140.0 - 145.0)
    assert by_group[TaxonGroup.LOW_FREQUENCY_CETACEAN].status is EvaluationStatus.PASS
    assert by_group[TaxonGroup.MID_FREQUENCY_CETACEAN].status is EvaluationStatus.PASS
    assert result.overall_status is EvaluationStatus.FAIL
    assert TaxonGroup.ZIPHIIDAE in result.failing_groups
    assert result.pass_count >= 2
    assert result.caution_count >= 1


def test_beaked_ceiling_is_triggered_at_equality() -> None:
    exposure = AcousticExposure(
        scenario_id="ceiling-equality",
        spl_rms_db=120.0,
        spl_peak_db=125.0,
        sel_cum_db=115.0,
        particle_acceleration_db=80.0,
    )
    result = evaluate_exposure(exposure, groups=[TaxonGroup.ZIPHIIDAE])
    ziphiidae = result.taxon_results[0]
    rms_check = ziphiidae.checks[0]
    assert rms_check.metric == "spl_rms_db"
    assert rms_check.status is EvaluationStatus.PASS
    assert ziphiidae.behavioural_ceiling_exceeded is True
    assert ziphiidae.status is EvaluationStatus.CAUTION
    assert result.overall_status is EvaluationStatus.CAUTION


def test_fish_and_invertebrates_fail_on_particle_motion_when_pressure_is_safe(
    particle_motion_exposure: AcousticExposure,
) -> None:
    result = evaluate_exposure(particle_motion_exposure)
    by_group = {taxon.group: taxon for taxon in result.taxon_results}
    assert result.overall_status is EvaluationStatus.FAIL
    cetaceans = (
        TaxonGroup.LOW_FREQUENCY_CETACEAN,
        TaxonGroup.MID_FREQUENCY_CETACEAN,
        TaxonGroup.HIGH_FREQUENCY_CETACEAN,
        TaxonGroup.ZIPHIIDAE,
    )
    sensitive = (
        TaxonGroup.TELEOST_SWIM_BLADDER,
        TaxonGroup.TELEOST_NO_SWIM_BLADDER,
        TaxonGroup.BENTHIC_INVERTEBRATE,
        TaxonGroup.PELAGIC_LARVAE,
    )
    for group in cetaceans:
        assert by_group[group].status is EvaluationStatus.PASS
    for group in sensitive:
        taxon = by_group[group]
        assert taxon.status is EvaluationStatus.FAIL
        assert taxon.governing_metric == "particle_acceleration_db"
        pressure_checks = taxon.checks[:3]
        assert all(check.status is EvaluationStatus.PASS for check in pressure_checks)
        assert taxon.behavioural_ceiling_exceeded is False
    assert set(result.failing_groups) == set(sensitive)
    assert by_group[TaxonGroup.BENTHIC_INVERTEBRATE].governing_margin == pytest.approx(
        105.0 - 118.0
    )
    assert result.fail_count == 4
    assert result.pass_count == 4


def test_masking_fails_when_pressure_and_particle_motion_are_quiet(
    masking_exposure: AcousticExposure,
) -> None:
    result = evaluate_exposure(masking_exposure)
    assert result.masking_loss_pct == pytest.approx(36.904, abs=1e-3)
    assert result.unassessed_metrics == ()
    by_group = {taxon.group: taxon for taxon in result.taxon_results}
    assert by_group[TaxonGroup.LOW_FREQUENCY_CETACEAN].status is EvaluationStatus.CAUTION
    assert by_group[TaxonGroup.MID_FREQUENCY_CETACEAN].status is EvaluationStatus.CAUTION
    assert by_group[TaxonGroup.HIGH_FREQUENCY_CETACEAN].status is EvaluationStatus.CAUTION
    assert by_group[TaxonGroup.TELEOST_SWIM_BLADDER].status is EvaluationStatus.CAUTION
    for group in (
        TaxonGroup.ZIPHIIDAE,
        TaxonGroup.TELEOST_NO_SWIM_BLADDER,
        TaxonGroup.BENTHIC_INVERTEBRATE,
        TaxonGroup.PELAGIC_LARVAE,
    ):
        taxon = by_group[group]
        assert taxon.status is EvaluationStatus.FAIL
        assert taxon.governing_metric == "communication_space_loss_pct"
        assert all(check.status is EvaluationStatus.PASS for check in taxon.checks[:4])
    assert result.overall_status is EvaluationStatus.FAIL
    assert result.fail_count == 4
    assert result.caution_count == 4


def test_governing_metric_prioritizes_caution_over_pass_with_smaller_raw_margin() -> None:
    # For LF cetacean: spl_rms PASS (148 vs 150 caution / 180 fail, margin=32),
    # while communication_space_loss_pct CAUTION (30% vs 25% caution / 50% fail, margin=20).
    # Even if spl_rms were 149 (margin=31) vs masking=26% (margin=24), CAUTION beats PASS.
    exposure = AcousticExposure(
        scenario_id="unit-priority",
        spl_rms_db=149.0,
        spl_peak_db=155.0,
        sel_cum_db=149.0,
        particle_acceleration_db=115.0,
        baseline_band_noise_db=100.0,
        exposed_band_noise_db=101.0,
    )
    result = evaluate_exposure(exposure, groups=[TaxonGroup.LOW_FREQUENCY_CETACEAN])
    lf = result.taxon_results[0]
    assert lf.status is EvaluationStatus.CAUTION
    assert lf.governing_metric == "communication_space_loss_pct"


def test_masking_caution_only_is_overall_caution() -> None:
    exposure = AcousticExposure(
        scenario_id="masking-1db",
        spl_rms_db=110.0,
        spl_peak_db=115.0,
        sel_cum_db=110.0,
        particle_acceleration_db=70.0,
        baseline_band_noise_db=100.0,
        exposed_band_noise_db=101.0,
    )
    result = evaluate_exposure(exposure)
    assert result.masking_loss_pct == pytest.approx((1.0 - 10.0 ** (-2.0 / 15.0)) * 100.0)
    assert result.overall_status is EvaluationStatus.CAUTION
    assert result.pass_count == 0
    assert result.caution_count == len(TaxonGroup)
    assert result.fail_count == 0


def test_exposure_requires_both_noise_levels() -> None:
    with pytest.raises(ValidationError):
        AcousticExposure(
            spl_rms_db=110.0,
            spl_peak_db=115.0,
            sel_cum_db=110.0,
            particle_acceleration_db=70.0,
            baseline_band_noise_db=100.0,
        )
    with pytest.raises(ValidationError):
        AcousticExposure(
            spl_rms_db=float("nan"),
            spl_peak_db=115.0,
            sel_cum_db=110.0,
            particle_acceleration_db=70.0,
        )
    with pytest.raises(ValidationError):
        AcousticExposure(
            spl_rms_db=110.0,
            spl_peak_db=115.0,
            sel_cum_db=110.0,
            particle_acceleration_db=70.0,
            unexpected_field=1.0,  # type: ignore[call-arg]
        )


def test_group_subset_and_validation(quiet_exposure: AcousticExposure) -> None:
    result = evaluate_exposure(
        quiet_exposure,
        groups=[TaxonGroup.ZIPHIIDAE, TaxonGroup.BENTHIC_INVERTEBRATE],
    )
    assert [taxon.group for taxon in result.taxon_results] == [
        TaxonGroup.ZIPHIIDAE,
        TaxonGroup.BENTHIC_INVERTEBRATE,
    ]
    assert result.pass_count == 2
    with pytest.raises(ValueError, match="at least one"):
        evaluate_exposure(quiet_exposure, groups=[])
    with pytest.raises(ValueError, match="duplicates"):
        evaluate_exposure(
            quiet_exposure,
            groups=[TaxonGroup.ZIPHIIDAE, TaxonGroup.ZIPHIIDAE],
        )
