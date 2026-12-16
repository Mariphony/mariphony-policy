"""Tests for the whale-safe maritime routing and slow-down engine."""

from __future__ import annotations

from datetime import datetime
from math import asin, cos, log10, radians, sin, sqrt

import pytest
from mariphony_physics import sound_absorption_db_per_km, sound_speed_m_s
from mariphony_spec import AcousticAnnotation
from pydantic import ValidationError

from mariphony_policy.maritime import (
    ROSS_SPEED_SCALING_DB,
    CetaceanGroup,
    DetectionRecord,
    MepcScore,
    PropagationModel,
    RoutingRequest,
    SlowdownLimits,
    VesselProfile,
    WaterColumn,
    circle_polygon,
    classify_annotation,
    destination_point,
    plan_slowdown_corridor,
    propagation_radius_m,
    source_level_reduction_db,
    transmission_loss_db,
)

_EARTH_RADIUS_M = 6_371_008.8


def _distance_m(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Return great-circle distance in metres using the haversine formula."""
    phi1, phi2 = radians(lat1), radians(lat2)
    delta_phi = radians(lat2 - lat1)
    delta_lambda = radians(lon2 - lon1)
    hav = sin(delta_phi / 2.0) ** 2 + cos(phi1) * cos(phi2) * sin(delta_lambda / 2.0) ** 2
    return 2.0 * _EARTH_RADIUS_M * asin(sqrt(hav))


def _record(
    annotation: AcousticAnnotation,
    *,
    latitude_deg: float,
    longitude_deg: float,
    reported_at: datetime | None = None,
) -> DetectionRecord:
    """Build a georeferenced detection from an annotation."""
    return DetectionRecord(
        annotation=annotation,
        latitude_deg=latitude_deg,
        longitude_deg=longitude_deg,
        reported_at=reported_at,
    )


def test_ross_speed_reduction_db_savings() -> None:
    assert ROSS_SPEED_SCALING_DB == 60.0
    saving_14_to_10 = source_level_reduction_db(14.0, 10.0)
    assert saving_14_to_10 == pytest.approx(60.0 * log10(1.4))
    assert saving_14_to_10 == pytest.approx(8.7669, abs=1e-3)
    assert source_level_reduction_db(15.0, 10.0) == pytest.approx(60.0 * log10(1.5))
    assert source_level_reduction_db(10.0, 8.0) == pytest.approx(60.0 * log10(1.25))
    assert source_level_reduction_db(10.0, 8.0, coefficient_db=50.0) == pytest.approx(
        50.0 * log10(1.25)
    )
    assert source_level_reduction_db(10.0, 10.0) == 0.0
    assert source_level_reduction_db(10.0, 14.0) == 0.0
    with pytest.raises(ValueError):
        source_level_reduction_db(0.0, 10.0)
    with pytest.raises(ValueError):
        source_level_reduction_db(14.0, -1.0)
    with pytest.raises(ValueError):
        source_level_reduction_db(float("inf"), 10.0)
    with pytest.raises(ValueError):
        source_level_reduction_db(14.0, 10.0, coefficient_db=0.0)


def test_classify_annotation_by_cetacean_group(
    baleen_annotation: AcousticAnnotation,
    beaked_annotation: AcousticAnnotation,
    delphinid_annotation: AcousticAnnotation,
    fish_annotation: AcousticAnnotation,
) -> None:
    assert classify_annotation(baleen_annotation) is CetaceanGroup.BALEEN_WHALE
    assert classify_annotation(beaked_annotation) is CetaceanGroup.BEAKED_WHALE
    assert classify_annotation(delphinid_annotation) is CetaceanGroup.OTHER_CETACEAN
    zooplankton_code = AcousticAnnotation(
        start_time_s=0.0,
        end_time_s=1.0,
        min_frequency_hz=100.0,
        max_frequency_hz=900.0,
        taxon_id="BIO.MAMMAL.ODONTOCETE.ZIPHIIDAE",
        sound_type="click",
        behavioral_context="foraging",
        confidence_score=0.7,
        annotator_type="human_expert",
    )
    assert classify_annotation(zooplankton_code) is CetaceanGroup.BEAKED_WHALE
    with pytest.raises(ValueError, match="not a cetacean code"):
        classify_annotation(fish_annotation)
    pinniped = AcousticAnnotation(
        start_time_s=0.0,
        end_time_s=1.0,
        min_frequency_hz=100.0,
        max_frequency_hz=900.0,
        taxon_id="BIO.MAMMAL.PINNIPED",
        sound_type="vocalisation",
        behavioral_context="mating",
        confidence_score=0.7,
        annotator_type="human_expert",
    )
    with pytest.raises(ValueError, match="not a cetacean code"):
        classify_annotation(pinniped)


def test_transmission_loss_combines_spreading_and_physics_absorption() -> None:
    water = WaterColumn()
    loss = transmission_loss_db(100.0, frequency_hz=500.0, water=water)
    absorption = sound_absorption_db_per_km(
        water.temperature_c,
        water.salinity_psu,
        water.depth_m,
        500.0,
        water.ph,
    )
    assert loss == pytest.approx(20.0 * log10(100.0) + absorption * 100.0 / 1000.0)
    with pytest.raises(ValueError):
        transmission_loss_db(0.5, frequency_hz=500.0, water=water)
    with pytest.raises(ValueError):
        transmission_loss_db(10.0, frequency_hz=0.0, water=water)
    with pytest.raises(ValueError):
        transmission_loss_db(10.0, frequency_hz=500.0, water=water, spreading_log10=0.0)


def test_propagation_radius_uses_physics_and_respects_bounds() -> None:
    water = WaterColumn()
    radius = propagation_radius_m(185.0, 120.0, frequency_hz=500.0, water=water)
    assert 1_500.0 < radius < 1_800.0
    radius_low = propagation_radius_m(185.0, 120.0, frequency_hz=200.0, water=water)
    radius_high = propagation_radius_m(185.0, 120.0, frequency_hz=5_000.0, water=water)
    assert radius_high < radius_low
    assert propagation_radius_m(
        185.0, 120.0, frequency_hz=500.0, water=water, max_range_m=100.0
    ) == (100.0)
    assert propagation_radius_m(120.0, 120.0, frequency_hz=500.0, water=water) == 1.0
    assert propagation_radius_m(
        185.0, 120.0, frequency_hz=500.0, water=water, spreading_log10=15.0
    ) > (radius)


def test_destination_point_and_circle_polygon_geometry() -> None:
    lat, lon = destination_point(0.0, 0.0, 90.0, 111_195.0)
    assert lat == pytest.approx(0.0, abs=1e-6)
    assert lon == pytest.approx(1.0, abs=0.01)
    lat_north, lon_north = destination_point(44.0, -63.0, 0.0, 1_000.0)
    assert lat_north > 44.0
    assert lon_north == pytest.approx(-63.0, abs=1e-6)
    ring = circle_polygon(44.0, -63.0, 1_500.0)[0]
    assert ring[0] == ring[-1]
    assert len(ring) == 49
    for longitude, latitude in ring[:-1]:
        assert _distance_m(44.0, -63.0, latitude, longitude) == pytest.approx(1_500.0, abs=1.0)
    with pytest.raises(ValueError):
        circle_polygon(44.0, -63.0, 0.0)
    with pytest.raises(ValueError):
        circle_polygon(44.0, -63.0, 1_000.0, segments=4)


def test_plan_generates_zones_geojson_and_mepc_score(
    baleen_annotation: AcousticAnnotation,
    beaked_annotation: AcousticAnnotation,
    detection_time: datetime,
) -> None:
    request = RoutingRequest(
        detections=[
            _record(
                baleen_annotation,
                latitude_deg=44.1,
                longitude_deg=-63.2,
                reported_at=detection_time,
            ),
            _record(beaked_annotation, latitude_deg=44.4, longitude_deg=-62.8),
        ],
        vessel=VesselProfile(vessel_id="MV-ATLANTIC", reference_speed_kn=14.0),
    )
    result = plan_slowdown_corridor(request)
    assert result.vessel_id == "MV-ATLANTIC"
    assert len(result.zones) == 2
    baleen_zone, beaked_zone = result.zones
    assert baleen_zone.zone_id == "DSZ-001"
    assert beaked_zone.zone_id == "DSZ-002"
    assert baleen_zone.cetacean_group is CetaceanGroup.BALEEN_WHALE
    assert beaked_zone.cetacean_group is CetaceanGroup.BEAKED_WHALE
    assert baleen_zone.recommended_speed_limit_kn == 10.0
    assert beaked_zone.recommended_speed_limit_kn == 8.0
    assert baleen_zone.source_level_reduction_db == pytest.approx(
        60.0 * log10(14.0 / 10.0), abs=0.01
    )
    assert beaked_zone.source_level_reduction_db == pytest.approx(
        60.0 * log10(14.0 / 8.0), abs=0.01
    )
    water = WaterColumn()
    assert result.propagation.sound_speed_m_s == pytest.approx(
        sound_speed_m_s(water.temperature_c, water.salinity_psu, water.depth_m)
    )
    assert result.propagation.absorption_db_per_km == pytest.approx(
        sound_absorption_db_per_km(
            water.temperature_c,
            water.salinity_psu,
            water.depth_m,
            500.0,
            water.ph,
        )
    )
    assert result.propagation.radius_m == pytest.approx(baleen_zone.radius_m)
    assert result.propagation.transmission_loss_budget_db == pytest.approx(65.0)
    collection = result.zone_geojson
    assert collection.type == "FeatureCollection"
    assert len(collection.features) == 2
    first = collection.features[0]
    assert first.type == "Feature"
    assert first.id == "DSZ-001"
    assert first.geometry.type == "Polygon"
    ring = first.geometry.coordinates[0]
    assert ring[0] == ring[-1]
    assert len(ring) == 49
    assert first.properties["taxon_code"] == "BIO.MAMMAL.MYSTICETE.HUMPBACK"
    assert first.properties["max_speed_kn"] == 10.0
    assert first.properties["radius_m"] == pytest.approx(baleen_zone.radius_m, abs=0.1)
    assert first.properties["reported_at"] == detection_time.isoformat()
    assert collection.features[1].properties["reported_at"] is None
    assert collection.features[1].properties["max_speed_kn"] == 8.0
    assert collection.bbox is not None
    west, south, east, north = collection.bbox
    assert west < -63.2 < east
    assert south < 44.1 < north
    assert result.binding_speed_limit_kn == 8.0
    assert result.recommended_vessel_speed_kn == 8.0
    assert result.evaluated_speed_kn == 8.0
    score = result.mepc_score
    assert score.score == 90.0
    assert score.rating.value == "EXEMPLARY"
    assert score.components.slowdown_compliance_points == 45.0
    assert score.components.noise_reduction_points == 45.0
    assert score.components.design_credit_points == 0.0
    assert score.source_level_reduction_db == pytest.approx(60.0 * log10(14.0 / 8.0), abs=0.01)
    assert result.methodology


def test_mepc_score_rewards_slowdown(
    baleen_annotation: AcousticAnnotation,
    detection_time: datetime,
) -> None:
    detection = _record(
        baleen_annotation,
        latitude_deg=44.1,
        longitude_deg=-63.2,
        reported_at=detection_time,
    )

    def score_for(planned_speed: float, design_reduction: float = 0.0) -> MepcScore:
        result = plan_slowdown_corridor(
            RoutingRequest(
                detections=[detection],
                vessel=VesselProfile(
                    reference_speed_kn=14.0,
                    planned_speed_kn=planned_speed,
                    design_noise_reduction_db=design_reduction,
                ),
            )
        )
        return result.mepc_score

    at_14 = score_for(14.0)
    at_12 = score_for(12.0)
    at_10 = score_for(10.0)
    at_8 = score_for(8.0)
    assert at_14.score == pytest.approx(27.0)
    assert at_14.rating.value == "NON_COMPLIANT"
    assert at_14.source_level_reduction_db == 0.0
    assert at_12.score == pytest.approx(36.0 + 15.07, abs=0.1)
    assert at_12.rating.value == "PARTIAL"
    assert at_10.score == pytest.approx(45.0 + 45.0 * 60.0 * log10(1.4) / 12.0, abs=0.1)
    assert at_10.rating.value == "COMPLIANT"
    assert at_8.score == pytest.approx(90.0)
    assert at_8.rating.value == "EXEMPLARY"
    assert at_14.score < at_12.score < at_10.score < at_8.score
    designed = score_for(10.0, design_reduction=5.0)
    assert designed.components.design_credit_points == 5.0
    assert designed.score == pytest.approx(at_10.score + 5.0, abs=0.1)
    assert designed.rating.value == "COMPLIANT"


def test_speed_above_reference_gets_no_noise_reduction_credit(
    beaked_annotation: AcousticAnnotation,
) -> None:
    detection = _record(beaked_annotation, latitude_deg=44.4, longitude_deg=-62.8)
    result = plan_slowdown_corridor(
        RoutingRequest(
            detections=[detection],
            vessel=VesselProfile(reference_speed_kn=10.0, planned_speed_kn=12.0),
        )
    )
    score = result.mepc_score
    assert score.source_level_reduction_db == 0.0
    assert score.components.noise_reduction_points == 0.0
    assert score.components.slowdown_compliance_points == pytest.approx(45.0 * (1.0 - 4.0 / 8.0))
    assert result.evaluated_speed_kn == 12.0


def test_detection_and_model_validation(
    fish_annotation: AcousticAnnotation,
    beaked_annotation: AcousticAnnotation,
    baleen_annotation: AcousticAnnotation,
) -> None:
    with pytest.raises(ValidationError, match="not a cetacean code"):
        _record(fish_annotation, latitude_deg=44.0, longitude_deg=-63.0)
    naive = datetime(2026, 6, 1, 12, 0)
    with pytest.raises(ValidationError, match="timezone-aware"):
        _record(baleen_annotation, latitude_deg=44.0, longitude_deg=-63.0, reported_at=naive)
    with pytest.raises(ValidationError):
        _record(baleen_annotation, latitude_deg=95.0, longitude_deg=-63.0)
    with pytest.raises(ValidationError):
        PropagationModel(vessel_source_level_db=120.0, behavioural_threshold_db=120.0)
    with pytest.raises(ValidationError):
        RoutingRequest(detections=[])
    with pytest.raises(ValidationError):
        RoutingRequest(
            detections=[_record(beaked_annotation, latitude_deg=44.0, longitude_deg=-63.0)],
            vessel=VesselProfile(reference_speed_kn=0.0),
        )


def test_slowdown_limits_are_configurable(
    baleen_annotation: AcousticAnnotation,
    beaked_annotation: AcousticAnnotation,
) -> None:
    limits = SlowdownLimits(
        beaked_whale_speed_limit_kn=6.0,
        baleen_whale_speed_limit_kn=9.0,
        other_cetacean_speed_limit_kn=11.0,
    )
    assert limits.limit_for(CetaceanGroup.BEAKED_WHALE) == 6.0
    assert limits.limit_for(CetaceanGroup.BALEEN_WHALE) == 9.0
    assert limits.limit_for(CetaceanGroup.OTHER_CETACEAN) == 11.0
    result = plan_slowdown_corridor(
        RoutingRequest(
            detections=[
                _record(baleen_annotation, latitude_deg=44.0, longitude_deg=-63.0),
                _record(beaked_annotation, latitude_deg=44.2, longitude_deg=-63.1),
            ],
            limits=limits,
        )
    )
    assert [zone.recommended_speed_limit_kn for zone in result.zones] == [9.0, 6.0]
    assert result.binding_speed_limit_kn == 6.0
    assert result.evaluated_speed_kn == 6.0
    with pytest.raises(ValidationError):
        SlowdownLimits(baleen_whale_speed_limit_kn=0.0)


def test_msfd_low_frequency_bands_do_not_crash() -> None:
    water = WaterColumn()
    for freq_hz in (63.0, 125.0):
        tl = transmission_loss_db(1_000.0, frequency_hz=freq_hz, water=water)
        assert tl > 59.0
        radius = propagation_radius_m(185.0, 120.0, frequency_hz=freq_hz, water=water)
        assert radius > 1_000.0
