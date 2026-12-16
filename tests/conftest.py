"""Shared fixtures for mariphony-policy tests."""

from __future__ import annotations

from datetime import UTC, date, datetime

import pytest
from mariphony_spec import AcousticAnnotation, AnnotatorType

from mariphony_policy.eia import AcousticFootprint, PcodTrajectory, ProjectMetadata, ProtectedArea
from mariphony_policy.thresholds import AcousticExposure


def _annotation(
    *,
    code: str,
    start_time_s: float = 0.0,
    end_time_s: float = 2.0,
    min_frequency_hz: float = 80.0,
    max_frequency_hz: float = 400.0,
    confidence_score: float = 0.9,
    sound_type: str = "vocalisation",
    behavioral_context: str = "foraging",
) -> AcousticAnnotation:
    """Build a valid human-expert annotation for a registered code."""
    return AcousticAnnotation(
        start_time_s=start_time_s,
        end_time_s=end_time_s,
        min_frequency_hz=min_frequency_hz,
        max_frequency_hz=max_frequency_hz,
        taxon_id=code,
        sound_type=sound_type,
        behavioral_context=behavioral_context,
        confidence_score=confidence_score,
        annotator_type=AnnotatorType.HUMAN_EXPERT,
    )


@pytest.fixture
def baleen_annotation() -> AcousticAnnotation:
    """Return a humpback whale song annotation."""
    return _annotation(code="BIO.MAMMAL.MYSTICETE.HUMPBACK")


@pytest.fixture
def beaked_annotation() -> AcousticAnnotation:
    """Return an unresolved beaked-whale click annotation."""
    return _annotation(
        code="BIO.MAMMAL.ODONTOCETE.ZIPHIIDAE.MYSTERY",
        min_frequency_hz=15_000.0,
        max_frequency_hz=40_000.0,
        end_time_s=0.5,
        sound_type="echolocation_click",
        behavioral_context="echolocation",
        confidence_score=0.82,
    )


@pytest.fixture
def delphinid_annotation() -> AcousticAnnotation:
    """Return a delphinid whistle annotation."""
    return _annotation(code="BIO.MAMMAL.ODONTOCETE.DELPHINID")


@pytest.fixture
def fish_annotation() -> AcousticAnnotation:
    """Return a non-cetacean fish chorus annotation."""
    return _annotation(code="BIO.FISH.CHORUS")


@pytest.fixture
def quiet_exposure() -> AcousticExposure:
    """Return an exposure below every caution threshold."""
    return AcousticExposure(
        scenario_id="quiet",
        spl_rms_db=110.0,
        spl_peak_db=115.0,
        sel_cum_db=110.0,
        particle_acceleration_db=70.0,
    )


@pytest.fixture
def beaked_fail_exposure() -> AcousticExposure:
    """Return an exposure that fails the Ziphiidae strict ceiling but passes LF and MF."""
    return AcousticExposure(
        scenario_id="beaked-sonar",
        spl_rms_db=145.0,
        spl_peak_db=150.0,
        sel_cum_db=148.0,
        particle_acceleration_db=100.0,
    )


@pytest.fixture
def particle_motion_exposure() -> AcousticExposure:
    """Return a low-pressure exposure with high particle acceleration."""
    return AcousticExposure(
        scenario_id="seabed-vibration",
        spl_rms_db=105.0,
        spl_peak_db=110.0,
        sel_cum_db=105.0,
        particle_acceleration_db=118.0,
    )


@pytest.fixture
def masking_exposure() -> AcousticExposure:
    """Return a quiet exposure with a 1.5 dB noise rise in the communication band."""
    return AcousticExposure(
        scenario_id="chronic-masking",
        spl_rms_db=110.0,
        spl_peak_db=115.0,
        sel_cum_db=110.0,
        particle_acceleration_db=70.0,
        baseline_band_noise_db=100.0,
        exposed_band_noise_db=101.5,
    )


@pytest.fixture
def sample_project() -> ProjectMetadata:
    """Return a sample offshore project."""
    return ProjectMetadata(
        project_id="NS-OWF-07",
        project_name="Scotian Shelf Offshore Wind Phase 1",
        developer="Atlantic Renewables Ltd",
        activity_type="Offshore wind foundation installation",
        country="Canada",
        region="Scotian Shelf",
        latitude_deg=44.63,
        longitude_deg=-63.55,
        start_date=date(2026, 6, 1),
        duration_days=90,
        description="Install 24 monopile foundations with impact pile driving.",
    )


@pytest.fixture
def sample_footprints() -> list[AcousticFootprint]:
    """Return two acoustic footprints, one with an explicit area."""
    return [
        AcousticFootprint(
            footprint_id="FP-01",
            label="Impact pile-driver",
            source_type="impact pile driver",
            latitude_deg=44.63,
            longitude_deg=-63.55,
            frequency_min_hz=20.0,
            frequency_max_hz=2_000.0,
            source_level_db=205.0,
            radius_m=3_500.0,
            duration_hours=120.0,
            schedule="daytime only",
            description="Monopile driving for 24 foundations.",
        ),
        AcousticFootprint(
            footprint_id="FP-02",
            label="Cable-lay vessel",
            source_type="vessel",
            latitude_deg=44.41,
            longitude_deg=-63.21,
            frequency_min_hz=50.0,
            frequency_max_hz=1_000.0,
            source_level_db=180.0,
            radius_m=1_200.0,
            area_km2=5.5,
            duration_hours=480.0,
            schedule="24 hours",
        ),
    ]


@pytest.fixture
def sample_pcod() -> PcodTrajectory:
    """Return a 20-year PCoD trajectory with a slower scenario recovery."""
    return PcodTrajectory(
        scenario_label="With project",
        years=[2026, 2031, 2036, 2041, 2046],
        baseline_population=[340.0, 405.0, 470.0, 535.0, 591.0],
        scenario_population=[340.0, 365.0, 380.0, 395.0, 406.0],
    )


@pytest.fixture
def sample_protected_area() -> ProtectedArea:
    """Return a marine protected area with acoustic zoning restrictions."""
    return ProtectedArea(
        name="Gully Marine Protected Area",
        designation="Marine Protected Area",
        acoustic_zone="Seasonal slow-down zone, 10 dB noise cap",
        restrictions=(
            "Maximum vessel speed 10 knots from June to October.",
            "No impact pile driving during the larval settlement window.",
        ),
    )


@pytest.fixture
def detection_time() -> datetime:
    """Return a timezone-aware detection timestamp."""
    return datetime(2026, 6, 1, 12, 0, tzinfo=UTC)
