"""Dynamic whale-safe maritime routing and slow-down engine.

The engine turns live ``mariphony-spec`` cetacean detections into temporary
slow-down exclusion zones. Zone radii come from seawater absorption
(Francois-Garrison, via ``mariphony-physics``) and a spreading-loss model.
Expected broadband source-level reduction follows the Ross (1976) and
Wittekind (2014) / MacGillivray et al. (2019) speed-to-noise power law,
``dSL = 60 log10(v1/v2)``. An illustrative IMO MEPC underwater-radiated-noise
compliance score (0-100) summarises the plan. The score is a policy index aligned
with MEPC.1/Circ.906/Rev.1 (2024), not an official IMO certificate.
"""

from __future__ import annotations

from datetime import datetime
from enum import StrEnum
from math import asin, atan2, cos, degrees, isfinite, log10, radians, sin, sqrt
from typing import Literal, Self

from mariphony_physics import sound_absorption_db_per_km, sound_speed_m_s
from mariphony_spec import AcousticAnnotation
from pydantic import BaseModel, ConfigDict, Field, model_validator

ROSS_SPEED_SCALING_DB = 60.0
"""Broadband source-level scaling coefficient for fixed-pitch propellers."""

DEFAULT_BEAKED_WHALE_SPEED_LIMIT_KN = 8.0
"""Advisory speed limit inside a Ziphiidae detection zone, in knots."""

DEFAULT_BALEEN_WHALE_SPEED_LIMIT_KN = 10.0
"""Advisory speed limit inside a baleen whale detection zone, in knots."""

DEFAULT_OTHER_CETACEAN_SPEED_LIMIT_KN = 10.0
"""Advisory speed limit inside another cetacean detection zone, in knots."""

MEPC_FULL_CREDIT_REDUCTION_DB = 12.0
"""Source-level reduction that earns full slow-down credit in the MEPC score."""

MEPC_DESIGN_CREDIT_MAX_POINTS = 10.0
"""Maximum points for quiet-ship design measures."""

_EARTH_RADIUS_M = 6_371_008.8
_RING_SEGMENTS = 48


class CetaceanGroup(StrEnum):
    """Cetacean group used to choose the slow-down speed limit.

    Attributes
    ----------
    BALEEN_WHALE
        Mysticetes, including humpback and blue whales.
    BEAKED_WHALE
        Ziphiidae, which receive a stricter speed limit.
    OTHER_CETACEAN
        Other odontocetes, such as sperm whales and delphinids.
    """

    BALEEN_WHALE = "baleen_whale"
    BEAKED_WHALE = "beaked_whale"
    OTHER_CETACEAN = "other_cetacean"


def classify_annotation(annotation: AcousticAnnotation) -> CetaceanGroup:
    """Map a spec acoustic annotation to a cetacean group.

    Parameters
    ----------
    annotation
        Validated acoustic annotation with a registered ontology code.

    Returns
    -------
    CetaceanGroup
        Cetacean group that determines the zone speed limit.

    Raises
    ------
    ValueError
        If the annotation code is not a cetacean code.
    """
    code = annotation.taxon_id or annotation.sound_code
    if code is None:
        msg = "annotation needs taxon_id or sound_code"
        raise ValueError(msg)
    if code.startswith("BIO.MAMMAL.ODONTOCETE.ZIPHIIDAE"):
        return CetaceanGroup.BEAKED_WHALE
    if code.startswith("BIO.MAMMAL.MYSTICETE"):
        return CetaceanGroup.BALEEN_WHALE
    if code == "BIO.MAMMAL.ODONTOCETE" or code.startswith("BIO.MAMMAL.ODONTOCETE."):
        return CetaceanGroup.OTHER_CETACEAN
    msg = (
        f"annotation code '{code}' is not a cetacean code; slow-down zones require "
        "BIO.MAMMAL.MYSTICETE*, BIO.MAMMAL.ODONTOCETE.ZIPHIIDAE*, or "
        "BIO.MAMMAL.ODONTOCETE*"
    )
    raise ValueError(msg)


def source_level_reduction_db(
    from_speed_kn: float,
    to_speed_kn: float,
    *,
    coefficient_db: float = ROSS_SPEED_SCALING_DB,
) -> float:
    """Return expected broadband source-level reduction from a speed change.

    Uses the Ross (1976) / MacGillivray et al. (2019) power law
    ``dSL = coefficient_db * log10(from_speed / to_speed)`` for fixed-pitch
    propellers. A speed increase gives zero reduction.

    Parameters
    ----------
    from_speed_kn
        Baseline vessel speed in knots.
    to_speed_kn
        Reduced vessel speed in knots.
    coefficient_db
        Speed-scaling coefficient in dB per decade. The default 60 is the
        standard broadband value; some sources use 50 for higher bands.

    Returns
    -------
    float
        Expected source-level reduction in dB, never negative.

    Raises
    ------
    ValueError
        If a speed or the coefficient is not finite and positive.
    """
    if from_speed_kn <= 0.0 or to_speed_kn <= 0.0:
        raise ValueError("from_speed_kn and to_speed_kn must be greater than zero")
    if not (isfinite(from_speed_kn) and isfinite(to_speed_kn)):
        raise ValueError("from_speed_kn and to_speed_kn must be finite")
    if coefficient_db <= 0.0 or not isfinite(coefficient_db):
        raise ValueError("coefficient_db must be finite and greater than zero")
    if to_speed_kn >= from_speed_kn:
        return 0.0
    return coefficient_db * log10(from_speed_kn / to_speed_kn)


class WaterColumn(BaseModel):
    """Seawater conditions used for sound speed and absorption.

    The bounds stay inside the Francois-Garrison validity range used for
    low-frequency vessel noise. Defaults describe a temperate shelf sea.

    Attributes
    ----------
    temperature_c
        In-situ temperature in degrees Celsius.
    salinity_psu
        Practical salinity in PSU.
    depth_m
        Water depth in metres.
    ph
        Seawater pH, which controls the boric-acid absorption term.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    temperature_c: float = Field(default=12.0, ge=-2.0, le=22.0)
    salinity_psu: float = Field(default=35.0, ge=30.0, le=35.0)
    depth_m: float = Field(default=100.0, ge=0.0, le=3_500.0)
    ph: float = Field(default=8.1, ge=0.0, le=14.0)


def _absorption_db_per_km(water: WaterColumn, frequency_hz: float) -> float:
    """Compute seawater absorption with low-frequency boric-acid relaxation below 200 Hz."""
    if frequency_hz < 200.0:
        alpha_200 = float(
            sound_absorption_db_per_km(
                water.temperature_c,
                water.salinity_psu,
                water.depth_m,
                200.0,
                water.ph,
            )
        )
        f_khz = frequency_hz / 1000.0
        t_k = water.temperature_c + 273.0
        f1 = 2.8 * sqrt(water.salinity_psu / 35.0) * (10.0 ** (4.0 - 1245.0 / t_k))
        scale = ((f_khz / 0.2) ** 2) * ((f1 * f1 + 0.04) / (f1 * f1 + f_khz * f_khz))
        return float(alpha_200 * scale)
    return float(
        sound_absorption_db_per_km(
            water.temperature_c,
            water.salinity_psu,
            water.depth_m,
            frequency_hz,
            water.ph,
        )
    )


def transmission_loss_db(
    range_m: float,
    *,
    frequency_hz: float,
    water: WaterColumn,
    spreading_log10: float = 20.0,
) -> float:
    """Return spreading plus absorption transmission loss at a range.

    ``TL(R) = n log10(R / 1 m) + alpha * R / 1000``, with absorption ``alpha``
    from ``mariphony-physics`` Francois-Garrison in dB/km.

    Parameters
    ----------
    range_m
        Distance from the source in metres, at least 1 m.
    frequency_hz
        Acoustic frequency in hertz.
    water
        Seawater conditions.
    spreading_log10
        Spreading coefficient ``n``: 20 is spherical, 15 is practical shelf
        spreading, and 10 is cylindrical.

    Returns
    -------
    float
        Transmission loss in dB.

    Raises
    ------
    ValueError
        If the range is below 1 m, the frequency is not positive, or the
        spreading coefficient is invalid.
    """
    if range_m < 1.0 or not isfinite(range_m):
        raise ValueError("range_m must be finite and at least 1 m")
    if frequency_hz <= 0.0 or not isfinite(frequency_hz):
        raise ValueError("frequency_hz must be finite and greater than zero")
    if spreading_log10 <= 0.0 or not isfinite(spreading_log10):
        raise ValueError("spreading_log10 must be finite and greater than zero")
    absorption = _absorption_db_per_km(water, frequency_hz)
    return spreading_log10 * log10(range_m) + absorption * range_m / 1000.0


def propagation_radius_m(
    source_level_db: float,
    threshold_level_db: float,
    *,
    frequency_hz: float,
    water: WaterColumn,
    spreading_log10: float = 20.0,
    max_range_m: float = 50_000.0,
) -> float:
    """Solve the range where received level equals a threshold.

    Finds the distance ``R`` where ``source_level_db - TL(R) = threshold_level_db``.
    Transmission loss increases with range, so a bisection search is exact
    to within one metre. If the threshold is met at 1 m, the radius is 1 m.
    If the threshold is still met at ``max_range_m``, the radius is capped
    at that range.

    Parameters
    ----------
    source_level_db
        Source level at 1 m in dB re 1 µPa.
    threshold_level_db
        Received-level threshold in dB re 1 µPa.
    frequency_hz
        Acoustic frequency in hertz.
    water
        Seawater conditions.
    spreading_log10
        Spreading coefficient.
    max_range_m
        Upper search bound in metres.

    Returns
    -------
    float
        Propagation radius in metres.
    """
    if max_range_m < 1.0 or not isfinite(max_range_m):
        raise ValueError("max_range_m must be finite and at least 1 m")

    def received_at(range_m: float) -> float:
        loss = transmission_loss_db(
            range_m,
            frequency_hz=frequency_hz,
            water=water,
            spreading_log10=spreading_log10,
        )
        return source_level_db - loss

    if received_at(1.0) <= threshold_level_db:
        return 1.0
    if received_at(max_range_m) >= threshold_level_db:
        return max_range_m
    low = 1.0
    high = max_range_m
    for _ in range(80):
        middle = 0.5 * (low + high)
        if received_at(middle) > threshold_level_db:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def destination_point(
    latitude_deg: float,
    longitude_deg: float,
    bearing_deg: float,
    distance_m: float,
) -> tuple[float, float]:
    """Return the point reached from a start point on a great circle.

    Parameters
    ----------
    latitude_deg, longitude_deg
        Start coordinates in WGS84 degrees.
    bearing_deg
        Initial bearing clockwise from north in degrees.
    distance_m
        Distance travelled in metres.

    Returns
    -------
    tuple of float
        ``(latitude_deg, longitude_deg)`` of the destination.
    """
    angular_distance = distance_m / _EARTH_RADIUS_M
    bearing = radians(bearing_deg)
    latitude = radians(latitude_deg)
    longitude = radians(longitude_deg)
    destination_latitude = asin(
        sin(latitude) * cos(angular_distance) + cos(latitude) * sin(angular_distance) * cos(bearing)
    )
    destination_longitude = longitude + atan2(
        sin(bearing) * sin(angular_distance) * cos(latitude),
        cos(angular_distance) - sin(latitude) * sin(destination_latitude),
    )
    return (
        float(degrees(destination_latitude)),
        float((degrees(destination_longitude) + 540.0) % 360.0 - 180.0),
    )


def circle_polygon(
    latitude_deg: float,
    longitude_deg: float,
    radius_m: float,
    *,
    segments: int = _RING_SEGMENTS,
) -> list[list[list[float]]]:
    """Build a closed GeoJSON polygon ring approximating a geodesic circle.

    Parameters
    ----------
    latitude_deg, longitude_deg
        Circle centre in WGS84 degrees.
    radius_m
        Circle radius in metres.
    segments
        Number of ring segments, at least 8.

    Returns
    -------
    list of list of list of float
        Polygon coordinates in GeoJSON order ``[longitude, latitude]`` with
        the first and last positions equal.

    Raises
    ------
    ValueError
        If the radius is not positive or ``segments`` is below 8.
    """
    if radius_m <= 0.0 or not isfinite(radius_m):
        raise ValueError("radius_m must be finite and greater than zero")
    if segments < 8:
        raise ValueError("segments must be at least 8")
    ring: list[list[float]] = []
    for index in range(segments):
        bearing = 360.0 * index / segments
        lat, lon = destination_point(latitude_deg, longitude_deg, bearing, radius_m)
        ring.append([round(lon, 6), round(lat, 6)])
    ring.append(list(ring[0]))
    return [ring]


class PropagationModel(BaseModel):
    """Vessel noise source and the behavioural threshold for zone radii.

    Attributes
    ----------
    frequency_hz
        Frequency of the vessel noise band used for absorption, in hertz.
    vessel_source_level_db
        Broadband vessel source level at 1 m in dB re 1 µPa.
    behavioural_threshold_db
        Received level that triggers a slow-down zone in dB re 1 µPa.
    spreading_log10
        Spreading coefficient used in the transmission-loss model.
    max_range_m
        Upper radius bound in metres.
    water
        Seawater conditions.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    frequency_hz: float = Field(default=500.0, gt=0.0, le=100_000.0)
    vessel_source_level_db: float = Field(default=185.0, ge=80.0, le=260.0)
    behavioural_threshold_db: float = Field(default=120.0, ge=60.0, le=200.0)
    spreading_log10: float = Field(default=20.0, ge=10.0, le=40.0)
    max_range_m: float = Field(default=50_000.0, gt=0.0, le=500_000.0)
    water: WaterColumn = Field(default_factory=WaterColumn)

    @model_validator(mode="after")
    def _check_levels(self) -> Self:
        """Require the behavioural threshold to be below the source level."""
        if self.behavioural_threshold_db >= self.vessel_source_level_db:
            msg = "behavioural_threshold_db must be less than vessel_source_level_db"
            raise ValueError(msg)
        return self


class DetectionRecord(BaseModel):
    """A georeferenced cetacean detection built on a spec annotation.

    Attributes
    ----------
    annotation
        Validated ``mariphony-spec`` acoustic annotation.
    latitude_deg, longitude_deg
        Detection position in WGS84 degrees.
    reported_at
        Optional timezone-aware time the detection was reported.
    """

    model_config = ConfigDict(extra="forbid")

    annotation: AcousticAnnotation
    latitude_deg: float = Field(ge=-90.0, le=90.0)
    longitude_deg: float = Field(ge=-180.0, le=180.0)
    reported_at: datetime | None = None

    @model_validator(mode="after")
    def _check_detection(self) -> Self:
        """Require a cetacean annotation and a timezone-aware report time."""
        classify_annotation(self.annotation)
        if self.reported_at is not None and self.reported_at.tzinfo is None:
            msg = "reported_at must be timezone-aware"
            raise ValueError(msg)
        return self


class VesselProfile(BaseModel):
    """Vessel speeds and quiet-ship design credit.

    Attributes
    ----------
    vessel_id
        Identifier used in the routing result.
    vessel_type
        Free-text vessel class.
    reference_speed_kn
        Baseline service speed in knots.
    planned_speed_kn
        Speed the vessel intends to keep in knots. When omitted, the engine
        evaluates the binding slow-down limit as the planned speed.
    design_noise_reduction_db
        Optional source-level reduction from quiet-ship design measures in
        dB, from 0 to 15.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    vessel_id: str = Field(default="vessel", min_length=1, max_length=128)
    vessel_type: str = Field(default="commercial_ship", min_length=1, max_length=128)
    reference_speed_kn: float = Field(default=14.0, gt=0.0, le=40.0)
    planned_speed_kn: float | None = Field(default=None, gt=0.0, le=40.0)
    design_noise_reduction_db: float = Field(default=0.0, ge=0.0, le=15.0)


class SlowdownLimits(BaseModel):
    """Recommended speed limits per cetacean group, in knots.

    Attributes
    ----------
    beaked_whale_speed_limit_kn
        Limit inside Ziphiidae detection zones.
    baleen_whale_speed_limit_kn
        Limit inside baleen whale detection zones.
    other_cetacean_speed_limit_kn
        Limit inside zones of other cetaceans.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    beaked_whale_speed_limit_kn: float = Field(
        default=DEFAULT_BEAKED_WHALE_SPEED_LIMIT_KN,
        gt=0.0,
        le=30.0,
    )
    baleen_whale_speed_limit_kn: float = Field(
        default=DEFAULT_BALEEN_WHALE_SPEED_LIMIT_KN,
        gt=0.0,
        le=30.0,
    )
    other_cetacean_speed_limit_kn: float = Field(
        default=DEFAULT_OTHER_CETACEAN_SPEED_LIMIT_KN,
        gt=0.0,
        le=30.0,
    )

    def limit_for(self, group: CetaceanGroup) -> float:
        """Return the speed limit for one cetacean group.

        Parameters
        ----------
        group
            Cetacean group.

        Returns
        -------
        float
            Speed limit in knots.
        """
        if group is CetaceanGroup.BEAKED_WHALE:
            return self.beaked_whale_speed_limit_kn
        if group is CetaceanGroup.BALEEN_WHALE:
            return self.baleen_whale_speed_limit_kn
        return self.other_cetacean_speed_limit_kn


class RoutingRequest(BaseModel):
    """Detections, vessel profile, propagation model, and speed limits.

    Attributes
    ----------
    detections
        Cetacean detections along the route, at least one.
    vessel
        Vessel speeds and design credit.
    propagation
        Source level and thresholds used to size the zones.
    limits
        Speed limits per cetacean group.
    """

    model_config = ConfigDict(extra="forbid")

    detections: list[DetectionRecord] = Field(min_length=1, max_length=500)
    vessel: VesselProfile = Field(default_factory=VesselProfile)
    propagation: PropagationModel = Field(default_factory=PropagationModel)
    limits: SlowdownLimits = Field(default_factory=SlowdownLimits)


class GeoJsonPolygon(BaseModel):
    """GeoJSON Polygon geometry.

    Attributes
    ----------
    type
        Always ``"Polygon"``.
    coordinates
        Rings of ``[longitude, latitude]`` positions.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    type: Literal["Polygon"] = "Polygon"
    coordinates: list[list[list[float]]]


class GeoJsonFeature(BaseModel):
    """GeoJSON feature for one slow-down zone.

    Attributes
    ----------
    type
        Always ``"Feature"``.
    id
        Feature identifier, equal to the zone identifier.
    geometry
        Circle polygon of the exclusion zone.
    properties
        Flat, JSON-safe zone attributes.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    type: Literal["Feature"] = "Feature"
    id: str
    geometry: GeoJsonPolygon
    properties: dict[str, str | float | int | bool | None]


class GeoJsonFeatureCollection(BaseModel):
    """GeoJSON FeatureCollection of dynamic slow-down exclusion zones.

    Attributes
    ----------
    type
        Always ``"FeatureCollection"``.
    features
        Slow-down zones in detection order.
    bbox
        Optional ``[west, south, east, north]`` bounds.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    type: Literal["FeatureCollection"] = "FeatureCollection"
    features: list[GeoJsonFeature]
    bbox: tuple[float, float, float, float] | None = None


class SlowdownZone(BaseModel):
    """One dynamic slow-down exclusion zone around a detection.

    Attributes
    ----------
    zone_id
        Deterministic identifier, for example ``DSZ-001``.
    detection_index
        Zero-based index of the source detection.
    annotation
        Original spec annotation.
    cetacean_group
        Cetacean group of the detection.
    latitude_deg, longitude_deg
        Zone centre.
    radius_m
        Zone radius in metres.
    recommended_speed_limit_kn
        Recommended maximum speed inside the zone in knots.
    source_level_reduction_db
        Expected source-level reduction from the vessel reference speed to
        the zone speed limit.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    zone_id: str
    detection_index: int
    annotation: AcousticAnnotation
    cetacean_group: CetaceanGroup
    latitude_deg: float
    longitude_deg: float
    radius_m: float
    recommended_speed_limit_kn: float
    source_level_reduction_db: float


class PropagationSummary(BaseModel):
    """Propagation inputs and results used to size every zone.

    Attributes
    ----------
    frequency_hz
        Vessel noise frequency in hertz.
    sound_speed_m_s
        Seawater sound speed from ``mariphony-physics`` in m/s.
    absorption_db_per_km
        Francois-Garrison absorption from ``mariphony-physics`` in dB/km.
    spreading_log10
        Spreading coefficient.
    vessel_source_level_db
        Vessel source level at 1 m in dB re 1 µPa.
    behavioural_threshold_db
        Zone trigger threshold in dB re 1 µPa.
    transmission_loss_budget_db
        Allowed transmission loss before the threshold is reached, in dB.
    max_range_m
        Upper radius bound in metres.
    radius_m
        Computed zone radius in metres.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    frequency_hz: float
    sound_speed_m_s: float
    absorption_db_per_km: float
    spreading_log10: float
    vessel_source_level_db: float
    behavioural_threshold_db: float
    transmission_loss_budget_db: float
    max_range_m: float
    radius_m: float


class MepcRating(StrEnum):
    """Qualitative band of the MEPC compliance score.

    Attributes
    ----------
    EXEMPLARY
        Score of 85 or more.
    COMPLIANT
        Score from 70 to below 85.
    PARTIAL
        Score from 50 to below 70.
    NON_COMPLIANT
        Score below 50.
    """

    EXEMPLARY = "EXEMPLARY"
    COMPLIANT = "COMPLIANT"
    PARTIAL = "PARTIAL"
    NON_COMPLIANT = "NON_COMPLIANT"


class MepcScoreBreakdown(BaseModel):
    """Point components of the MEPC compliance score.

    Attributes
    ----------
    slowdown_compliance_points
        Up to 45 points for respecting zone speed limits.
    noise_reduction_points
        Up to 45 points for source-level reduction relative to the reference
        speed.
    design_credit_points
        Up to 10 points for quiet-ship design measures.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    slowdown_compliance_points: float
    noise_reduction_points: float
    design_credit_points: float


class MepcScore(BaseModel):
    """Illustrative IMO MEPC underwater-radiated-noise compliance score.

    Attributes
    ----------
    score
        Total score from 0 to 100.
    rating
        Qualitative rating band.
    components
        Point breakdown.
    reference_speed_kn
        Vessel baseline speed in knots.
    evaluated_speed_kn
        Planned speed, or the binding limit when no speed was planned.
    binding_speed_limit_kn
        Lowest zone speed limit in knots.
    source_level_reduction_db
        Source-level reduction from the reference speed to the evaluated
        speed in dB.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    score: float
    rating: MepcRating
    components: MepcScoreBreakdown
    reference_speed_kn: float
    evaluated_speed_kn: float
    binding_speed_limit_kn: float
    source_level_reduction_db: float


class RoutingResult(BaseModel):
    """Slow-down zones, GeoJSON layer, and MEPC compliance score.

    Attributes
    ----------
    vessel_id
        Vessel identifier from the request.
    zones
        Slow-down exclusion zones in detection order.
    zone_geojson
        GeoJSON FeatureCollection of the zone polygons.
    propagation
        Propagation inputs and radius used for every zone.
    binding_speed_limit_kn
        Lowest zone speed limit in knots.
    recommended_vessel_speed_kn
        Advisory vessel speed: the binding zone limit in knots.
    evaluated_speed_kn
        Speed used for the score: the planned speed, or the binding limit
        when the request has no planned speed.
    mepc_score
        MEPC compliance score with breakdown.
    methodology
        Short notes on the models used.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    vessel_id: str
    zones: tuple[SlowdownZone, ...]
    zone_geojson: GeoJsonFeatureCollection
    propagation: PropagationSummary
    binding_speed_limit_kn: float
    recommended_vessel_speed_kn: float
    evaluated_speed_kn: float
    mepc_score: MepcScore
    methodology: tuple[str, ...]


def _zone_feature(zone: SlowdownZone) -> GeoJsonFeature:
    """Convert a slow-down zone into a GeoJSON feature."""
    annotation = zone.annotation
    return GeoJsonFeature(
        id=zone.zone_id,
        geometry=GeoJsonPolygon(
            coordinates=circle_polygon(zone.latitude_deg, zone.longitude_deg, zone.radius_m)
        ),
        properties={
            "zone_id": zone.zone_id,
            "taxon_code": annotation.taxon_id or annotation.sound_code,
            "taxon_label": zone.cetacean_group.value,
            "cetacean_group": zone.cetacean_group.value,
            "centre_latitude_deg": zone.latitude_deg,
            "centre_longitude_deg": zone.longitude_deg,
            "radius_m": round(zone.radius_m, 1),
            "max_speed_kn": zone.recommended_speed_limit_kn,
            "source_level_reduction_db": round(zone.source_level_reduction_db, 2),
            "detection_confidence": annotation.confidence_score,
            "annotation_start_time_s": annotation.start_time_s,
            "annotation_end_time_s": annotation.end_time_s,
            "min_frequency_hz": annotation.min_frequency_hz,
            "max_frequency_hz": annotation.max_frequency_hz,
        },
    )


def _score_plan(
    vessel: VesselProfile,
    zones: tuple[SlowdownZone, ...],
    binding_limit_kn: float,
    evaluated_speed_kn: float,
) -> MepcScore:
    """Compute the illustrative MEPC score for a routing plan."""
    zone_points: list[float] = []
    for zone in zones:
        limit = zone.recommended_speed_limit_kn
        if evaluated_speed_kn <= limit:
            zone_points.append(45.0)
        else:
            shortfall = (evaluated_speed_kn - limit) / limit
            zone_points.append(45.0 * max(0.0, 1.0 - shortfall))
    slowdown_points = sum(zone_points) / len(zone_points)
    reduction_db = source_level_reduction_db(vessel.reference_speed_kn, evaluated_speed_kn)
    noise_points = 45.0 * min(reduction_db / MEPC_FULL_CREDIT_REDUCTION_DB, 1.0)
    design_points = min(vessel.design_noise_reduction_db, MEPC_DESIGN_CREDIT_MAX_POINTS)
    total = round(min(max(slowdown_points + noise_points + design_points, 0.0), 100.0), 1)
    if total >= 85.0:
        rating = MepcRating.EXEMPLARY
    elif total >= 70.0:
        rating = MepcRating.COMPLIANT
    elif total >= 50.0:
        rating = MepcRating.PARTIAL
    else:
        rating = MepcRating.NON_COMPLIANT
    return MepcScore(
        score=total,
        rating=rating,
        components=MepcScoreBreakdown(
            slowdown_compliance_points=round(slowdown_points, 1),
            noise_reduction_points=round(noise_points, 1),
            design_credit_points=round(design_points, 1),
        ),
        reference_speed_kn=vessel.reference_speed_kn,
        evaluated_speed_kn=evaluated_speed_kn,
        binding_speed_limit_kn=binding_limit_kn,
        source_level_reduction_db=round(reduction_db, 2),
    )


def plan_slowdown_corridor(request: RoutingRequest) -> RoutingResult:
    """Build dynamic slow-down zones and score a routing plan.

    Parameters
    ----------
    request
        Cetacean detections, vessel profile, propagation model, and limits.

    Returns
    -------
    RoutingResult
        Zones, GeoJSON feature collection, propagation summary, and MEPC
        compliance score.
    """
    propagation = request.propagation
    water = propagation.water
    sound_speed = float(sound_speed_m_s(water.temperature_c, water.salinity_psu, water.depth_m))
    absorption = _absorption_db_per_km(water, propagation.frequency_hz)
    radius = propagation_radius_m(
        propagation.vessel_source_level_db,
        propagation.behavioural_threshold_db,
        frequency_hz=propagation.frequency_hz,
        water=water,
        spreading_log10=propagation.spreading_log10,
        max_range_m=propagation.max_range_m,
    )
    zones: list[SlowdownZone] = []
    features: list[GeoJsonFeature] = []
    for index, detection in enumerate(request.detections):
        group = classify_annotation(detection.annotation)
        limit_kn = request.limits.limit_for(group)
        zone = SlowdownZone(
            zone_id=f"DSZ-{index + 1:03d}",
            detection_index=index,
            annotation=detection.annotation,
            cetacean_group=group,
            latitude_deg=detection.latitude_deg,
            longitude_deg=detection.longitude_deg,
            radius_m=radius,
            recommended_speed_limit_kn=limit_kn,
            source_level_reduction_db=round(
                source_level_reduction_db(request.vessel.reference_speed_kn, limit_kn),
                2,
            ),
        )
        zones.append(zone)
        feature = _zone_feature(zone)
        detection_time = (
            detection.reported_at.isoformat() if detection.reported_at is not None else None
        )
        feature.properties["reported_at"] = detection_time
        features.append(feature)
    zone_tuple = tuple(zones)
    binding_limit = min(zone.recommended_speed_limit_kn for zone in zone_tuple)
    evaluated_speed = (
        request.vessel.planned_speed_kn
        if request.vessel.planned_speed_kn is not None
        else binding_limit
    )
    longitudes = [
        position[0] for feature in features for position in feature.geometry.coordinates[0]
    ]
    latitudes = [
        position[1] for feature in features for position in feature.geometry.coordinates[0]
    ]
    collection = GeoJsonFeatureCollection(
        features=features,
        bbox=(min(longitudes), min(latitudes), max(longitudes), max(latitudes)),
    )
    summary = PropagationSummary(
        frequency_hz=propagation.frequency_hz,
        sound_speed_m_s=sound_speed,
        absorption_db_per_km=absorption,
        spreading_log10=propagation.spreading_log10,
        vessel_source_level_db=propagation.vessel_source_level_db,
        behavioural_threshold_db=propagation.behavioural_threshold_db,
        transmission_loss_budget_db=(
            propagation.vessel_source_level_db - propagation.behavioural_threshold_db
        ),
        max_range_m=propagation.max_range_m,
        radius_m=radius,
    )
    score = _score_plan(request.vessel, zone_tuple, binding_limit, evaluated_speed)
    return RoutingResult(
        vessel_id=request.vessel.vessel_id,
        zones=zone_tuple,
        zone_geojson=collection,
        propagation=summary,
        binding_speed_limit_kn=binding_limit,
        recommended_vessel_speed_kn=binding_limit,
        evaluated_speed_kn=evaluated_speed,
        mepc_score=score,
        methodology=(
            "Zone radius: source level minus behavioural threshold converted to range with "
            "Francois-Garrison absorption (mariphony-physics) and the configured spreading law.",
            "Source-level reduction: Ross (1976) and MacGillivray et al. (2019), "
            "dSL = 60 log10(v_from / v_to) dB for fixed-pitch propellers.",
            "MEPC score: 45 points for zone speed compliance, 45 points for source-level "
            "reduction with full credit at 12 dB, and up to 10 points for quiet-ship design. "
            "Aligned with MEPC.1/Circ.906/Rev.1 (2024); not an official IMO certificate.",
        ),
    )


class BearingObservation(BaseModel):
    """Single vector-sensor 2D bearing observation in local ENU meters."""

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    sensor_x_m: float
    sensor_y_m: float
    azimuth_deg: float = Field(ge=0.0, lt=360.0)


class LocalizationCorridorRequest(BaseModel):
    """Closed-loop localized whale position or bearings to slowdown corridor."""

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    anchor_latitude_deg: float = Field(ge=-89.0, le=89.0)
    anchor_longitude_deg: float = Field(ge=-180.0, le=180.0)
    localized_enu_xyz_m: tuple[float, float, float] | None = None
    sigma_xy_m: float = Field(default=0.0, ge=0.0, le=50_000.0)
    bearings: list[BearingObservation] | None = Field(default=None, min_length=2)
    bearing_sigma_deg: float = Field(default=2.0, gt=0.0, le=45.0)
    padding_sigma_multiplier: float = Field(default=2.0, ge=0.0, le=5.0)
    cetacean_group: CetaceanGroup = CetaceanGroup.BALEEN_WHALE
    vessel: VesselProfile = Field(default_factory=VesselProfile)
    limits: SlowdownLimits = Field(default_factory=SlowdownLimits)
    propagation: PropagationModel = Field(default_factory=PropagationModel)

    @model_validator(mode="after")
    def _require_position_or_bearings(self) -> Self:
        if self.localized_enu_xyz_m is None and self.bearings is None:
            msg = "Provide either localized_enu_xyz_m or at least two bearings"
            raise ValueError(msg)
        return self


class LocalizationCorridorResult(BaseModel):
    """Uncertainty-padded whale-safe slowdown corridor from acoustic localization."""

    model_config = ConfigDict(extra="forbid")

    whale_latitude_deg: float
    whale_longitude_deg: float
    whale_depth_m: float
    base_radius_m: float = Field(gt=0.0)
    uncertainty_padding_m: float = Field(ge=0.0)
    padded_radius_m: float = Field(gt=0.0)
    recommended_speed_limit_kn: float = Field(gt=0.0)
    source_level_reduction_db: float
    corridor_geojson: GeoJsonFeatureCollection


def enu_to_wgs84(
    anchor_lat_deg: float,
    anchor_lon_deg: float,
    east_m: float,
    north_m: float,
) -> tuple[float, float]:
    """Convert local ENU meters (East, North) to WGS84 (lat, lon) degrees."""
    earth_r_m = 6_371_008.8
    d_lat = degrees(north_m / earth_r_m)
    cos_lat = max(cos(radians(anchor_lat_deg)), 1e-6)
    d_lon = degrees(east_m / (earth_r_m * cos_lat))
    lat = max(-90.0, min(90.0, anchor_lat_deg + d_lat))
    lon = ((anchor_lon_deg + d_lon + 180.0) % 360.0) - 180.0
    return lat, lon


def plan_corridor_from_localization(
    request: LocalizationCorridorRequest,
) -> LocalizationCorridorResult:
    """Build an uncertainty-padded GeoJSON slowdown corridor from a localized whale."""
    from mariphony_physics.localization import triangulate_bearings_2d

    if request.localized_enu_xyz_m is not None:
        east_m, north_m, up_m = request.localized_enu_xyz_m
        depth_m = abs(up_m)
        sigma_xy = request.sigma_xy_m
    else:
        assert request.bearings is not None
        sensors_xy = [[b.sensor_x_m, b.sensor_y_m] for b in request.bearings]
        azimuths = [b.azimuth_deg for b in request.bearings]
        tri = triangulate_bearings_2d(
            sensors_xy,
            azimuths,
            bearing_sigma_deg=request.bearing_sigma_deg,
        )
        east_m, north_m = tri.position_xy_m
        depth_m = 50.0
        sigma_xy = max(request.sigma_xy_m, tri.sigma_major_m)

    whale_lat, whale_lon = enu_to_wgs84(
        request.anchor_latitude_deg,
        request.anchor_longitude_deg,
        east_m,
        north_m,
    )

    prop = request.propagation
    base_radius = propagation_radius_m(
        prop.vessel_source_level_db,
        prop.behavioural_threshold_db,
        frequency_hz=prop.frequency_hz,
        water=prop.water,
        spreading_log10=prop.spreading_log10,
        max_range_m=prop.max_range_m,
    )
    padding_m = request.padding_sigma_multiplier * sigma_xy
    padded_radius = base_radius + padding_m

    limit_kn = request.limits.limit_for(request.cetacean_group)
    sl_red = round(
        source_level_reduction_db(request.vessel.reference_speed_kn, limit_kn),
        2,
    )
    coords = circle_polygon(whale_lat, whale_lon, padded_radius)
    lons = [pt[0] for pt in coords[0]]
    lats = [pt[1] for pt in coords[0]]
    feature = GeoJsonFeature(
        id="DSZ-LOC-001",
        geometry=GeoJsonPolygon(coordinates=coords),
        properties={
            "cetacean_group": request.cetacean_group.value,
            "base_radius_m": round(base_radius, 2),
            "uncertainty_padding_m": round(padding_m, 2),
            "padded_radius_m": round(padded_radius, 2),
            "recommended_speed_limit_kn": limit_kn,
            "source_level_reduction_db": sl_red,
        },
    )
    collection = GeoJsonFeatureCollection(
        features=[feature],
        bbox=(min(lons), min(lats), max(lons), max(lats)),
    )
    return LocalizationCorridorResult(
        whale_latitude_deg=whale_lat,
        whale_longitude_deg=whale_lon,
        whale_depth_m=depth_m,
        base_radius_m=base_radius,
        uncertainty_padding_m=padding_m,
        padded_radius_m=padded_radius,
        recommended_speed_limit_kn=limit_kn,
        source_level_reduction_db=sl_red,
        corridor_geojson=collection,
    )
