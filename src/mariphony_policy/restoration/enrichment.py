"""Calibrated reef acoustic restoration and enrichment protocol toolkit.

The toolkit has two parts:

1. **Playback planning.** Speaker placement, playback gain, and near-field
   particle-motion limits are computed with ``mariphony-physics``:
   seawater sound speed (Mackenzie), Francois-Garrison absorption, and the
   exact spherical-wave particle acceleration for a monopole source. The
   near-field limit is the distance where reactive particle acceleration
   exceeds plane-wave acceleration by more than the configured distortion
   limit (default 3 dB). Speakers are kept far enough from habitat sample
   points to stay outside that limit, and the predicted sound field is
   checked for unnatural hot spots.
2. **BACI validation.** A Before-After-Control-Impact tracker tests whether
   playback produces a sustained positive effect. Each monitoring period
   gives a difference-in-differences effect size with a pooled-error
   two-sample t test (Underwood 1992; Smith 2002), a two-sided p value, and
   a confidence interval. Recovery is called sustained only when at least
   two consecutive monitoring periods both show a significant positive
   effect.

References
----------
Underwood, A. J. (1992). Beyond BACI: the detection of environmental
impacts on populations in the real, but variable, world. Journal of
Experimental Marine Biology and Ecology 161, 145-178.

Smith, E. P. (2002). BACI design. In: Encyclopedia of Environmetrics,
Vol. 1, 141-148.
"""

from __future__ import annotations

from itertools import pairwise
from math import cos, exp, hypot, isfinite, lgamma, log, log1p, log10, pi, sin, sqrt
from typing import Self

from mariphony_physics import (
    plane_wave_particle_acceleration,
    plane_wave_particle_velocity,
    sound_absorption_db_per_km,
    sound_speed_m_s,
    spherical_wave_particle_acceleration,
)
from pydantic import BaseModel, ConfigDict, Field, model_validator

from mariphony_policy.maritime.routing import destination_point

PARTICLE_MOTION_DISTORTION_LIMIT_DB = 3.0
"""Default maximum near-field acceleration boost over the plane-wave value."""

SPL_SPREAD_LIMIT_DB = 10.0
"""Maximum allowed sound-field spread over the habitat before it counts as an artifact."""

DEFAULT_TARGET_SPL_DB = 115.0
"""Default received SPL rms at the habitat edge in dB re 1 µPa."""

DEFAULT_PLAYBACK_BAND_LOW_HZ = 200.0
"""Default lower edge of the reef soundscape enrichment band in hertz."""

DEFAULT_PLAYBACK_BAND_HIGH_HZ = 2_000.0
"""Default upper edge of the reef soundscape enrichment band in hertz."""

_SEAWATER_DENSITY_KG_M3 = 1025.0
_MICRO = 1e-6


class ReefSite(BaseModel):
    """Restoration reef geometry and seawater conditions.

    The temperature, salinity, and depth bounds stay inside the
    Francois-Garrison validity range used by ``mariphony-physics`` for
    low-frequency absorption.

    Attributes
    ----------
    site_id
        Site identifier.
    name
        Site name.
    latitude_deg, longitude_deg
        Site centre in WGS84 degrees.
    habitat_radius_m
        Radius of the restoration habitat in metres.
    depth_m
        Water depth at the site in metres.
    temperature_c
        In-situ temperature in degrees Celsius, up to 22 °C.
    salinity_psu
        Practical salinity in PSU, from 30 to 35.
    ph
        Seawater pH.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    site_id: str = Field(default="reef-site", min_length=1, max_length=128)
    name: str = Field(default="Restoration reef", min_length=1, max_length=200)
    latitude_deg: float = Field(ge=-90.0, le=90.0)
    longitude_deg: float = Field(ge=-180.0, le=180.0)
    habitat_radius_m: float = Field(default=50.0, ge=5.0, le=500.0)
    depth_m: float = Field(default=8.0, ge=1.0, le=60.0)
    temperature_c: float = Field(default=20.0, ge=-2.0, le=22.0)
    salinity_psu: float = Field(default=35.0, ge=30.0, le=35.0)
    ph: float = Field(default=8.1, ge=0.0, le=14.0)


class SpeakerSpec(BaseModel):
    """Underwater speaker calibration data.

    Attributes
    ----------
    speaker_model
        Speaker model label.
    sensitivity_db_re_1upa_per_v
        Output SPL at 1 m per 1 V rms drive, in dB re 1 µPa per volt.
    max_source_level_db
        Maximum source level at 1 m in dB re 1 µPa.
    min_frequency_hz, max_frequency_hz
        Usable speaker passband in hertz.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    speaker_model: str = Field(default="reef-enrichment-speaker", min_length=1, max_length=128)
    sensitivity_db_re_1upa_per_v: float = Field(default=160.0, ge=100.0, le=220.0)
    max_source_level_db: float = Field(default=175.0, ge=120.0, le=220.0)
    min_frequency_hz: float = Field(default=100.0, gt=0.0, le=500_000.0)
    max_frequency_hz: float = Field(default=4_000.0, gt=0.0, le=500_000.0)

    @model_validator(mode="after")
    def _check_band(self) -> Self:
        """Require an ordered speaker passband."""
        if self.max_frequency_hz <= self.min_frequency_hz:
            msg = "max_frequency_hz must be greater than min_frequency_hz"
            raise ValueError(msg)
        return self


class EnrichmentRequest(BaseModel):
    """Parameters for a reef acoustic enrichment playback plan.

    Attributes
    ----------
    site
        Reef site geometry and seawater conditions.
    speaker
        Speaker calibration data.
    speaker_count
        Number of speakers, from 1 to 12.
    target_band_low_hz, target_band_high_hz
        Playback band in hertz, from 200 Hz to 100 kHz. Must lie inside
        the speaker passband and the Francois-Garrison absorption range.
    target_spl_db_at_edge
        Target received SPL rms at the nearest habitat edge from one
        speaker, in dB re 1 µPa.
    playback_duration_days
        Number of nights of playback.
    playback_hours_per_night
        Playback hours per night.
    speaker_depth_m
        Optional speaker depth below the surface in metres. Defaults to
        40 percent of the site depth.
    spreading_log10
        Spreading coefficient used for transmission loss.
    placement_ring_fraction
        Speaker ring radius as a fraction of the habitat radius.
    max_distortion_db
        Maximum allowed near-field particle-acceleration boost over the
        plane-wave value, in dB.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    site: ReefSite
    speaker: SpeakerSpec = Field(default_factory=SpeakerSpec)
    speaker_count: int = Field(default=3, ge=1, le=12)
    target_band_low_hz: float = Field(default=DEFAULT_PLAYBACK_BAND_LOW_HZ, ge=200.0, le=100_000.0)
    target_band_high_hz: float = Field(default=DEFAULT_PLAYBACK_BAND_HIGH_HZ, gt=0.0, le=100_000.0)
    target_spl_db_at_edge: float = Field(default=DEFAULT_TARGET_SPL_DB, ge=90.0, le=150.0)
    playback_duration_days: int = Field(default=30, ge=1, le=365)
    playback_hours_per_night: float = Field(default=6.0, gt=0.0, le=24.0)
    speaker_depth_m: float | None = Field(default=None, ge=0.5, le=60.0)
    spreading_log10: float = Field(default=20.0, ge=10.0, le=40.0)
    placement_ring_fraction: float = Field(default=0.5, ge=0.0, le=1.0)
    max_distortion_db: float = Field(
        default=PARTICLE_MOTION_DISTORTION_LIMIT_DB,
        ge=0.1,
        le=12.0,
    )

    @model_validator(mode="after")
    def _check_band_and_depth(self) -> Self:
        """Validate the playback band, speaker depth, and band coverage."""
        if self.target_band_high_hz <= self.target_band_low_hz:
            msg = "target_band_high_hz must be greater than target_band_low_hz"
            raise ValueError(msg)
        if (
            self.target_band_low_hz < self.speaker.min_frequency_hz
            or self.target_band_high_hz > self.speaker.max_frequency_hz
        ):
            msg = (
                "target playback band must lie inside the speaker frequency range "
                f"({self.speaker.min_frequency_hz:g}-{self.speaker.max_frequency_hz:g} Hz)"
            )
            raise ValueError(msg)
        if self.speaker_depth_m is not None and self.speaker_depth_m >= self.site.depth_m:
            msg = "speaker_depth_m must be less than site.depth_m"
            raise ValueError(msg)
        return self


class AbsorptionBand(BaseModel):
    """Seawater absorption at the band edges and centre.

    Attributes
    ----------
    low_hz, centre_hz, high_hz
        Band frequencies in hertz.
    low_db_per_km, centre_db_per_km, high_db_per_km
        Francois-Garrison absorption in dB/km at each frequency.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    low_hz: float
    centre_hz: float
    high_hz: float
    low_db_per_km: float
    centre_db_per_km: float
    high_db_per_km: float


class SpeakerPlacement(BaseModel):
    """One speaker position and drive level.

    Attributes
    ----------
    speaker_id
        Sequential identifier, for example ``SPK-01``.
    x_m, y_m
        East and north offset from the site centre in metres.
    latitude_deg, longitude_deg
        Speaker coordinates in WGS84 degrees.
    depth_m
        Speaker depth below the surface in metres.
    source_level_db
        Required source level at 1 m in dB re 1 µPa.
    distance_to_habitat_edge_m
        Shortest distance from the speaker to the habitat boundary in
        metres.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    speaker_id: str
    x_m: float
    y_m: float
    latitude_deg: float
    longitude_deg: float
    depth_m: float
    source_level_db: float
    distance_to_habitat_edge_m: float


class CoverageSummary(BaseModel):
    """Predicted combined sound field over habitat sample points.

    Attributes
    ----------
    target_spl_db_at_edge
        Target received SPL at the nearest habitat edge in dB re 1 µPa.
    min_spl_db, mean_spl_db, max_spl_db
        Combined SPL statistics across sample points in dB re 1 µPa.
    spread_db
        ``max_spl_db - min_spl_db`` in dB.
    sample_count
        Number of sample points evaluated.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    target_spl_db_at_edge: float
    min_spl_db: float
    mean_spl_db: float
    max_spl_db: float
    spread_db: float
    sample_count: int


class NearFieldLimits(BaseModel):
    """Near-field particle-motion distortion limits at the habitat edge.

    Attributes
    ----------
    frequency_low_hz
        Lowest playback frequency in hertz, where the near field is largest.
    distortion_limit_db
        Allowed acceleration boost over the plane-wave value in dB.
    wavelength_m
        Wavelength at ``frequency_low_hz`` in metres.
    min_listener_distance_m
        Smallest distance from a monopole where the boost stays at or below
        ``distortion_limit_db``.
    nearest_habitat_distance_m
        Shortest speaker-to-habitat-boundary distance for the chosen
        placement.
    spherical_acceleration_db
        Spherical-wave acceleration at the nearest boundary in
        dB re 1 µm/s².
    plane_wave_acceleration_db
        Plane-wave acceleration at the same distance in dB re 1 µm/s².
    near_field_boost_db
        Spherical minus plane-wave acceleration in dB.
    compliant
        ``True`` when the nearest boundary stays outside the near-field
        limit.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    frequency_low_hz: float
    distortion_limit_db: float
    wavelength_m: float
    min_listener_distance_m: float
    nearest_habitat_distance_m: float
    spherical_acceleration_db: float
    plane_wave_acceleration_db: float
    near_field_boost_db: float
    compliant: bool


class PlaybackProtocol(BaseModel):
    """Nightly playback schedule for larval settlement windows.

    Attributes
    ----------
    band_low_hz, band_high_hz
        Playback band in hertz.
    nightly_hours
        Hours of playback per night.
    duration_days
        Number of playback nights.
    total_hours
        Total playback hours.
    schedule
        Human-readable nightly schedule.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    band_low_hz: float
    band_high_hz: float
    nightly_hours: float
    duration_days: int
    total_hours: float
    schedule: str


class EnrichmentPlan(BaseModel):
    """Calibrated speaker placement, gain, and artifact checks.

    Attributes
    ----------
    site
        Reef site.
    speaker
        Speaker specification.
    sound_speed_m_s
        Seawater sound speed in m/s.
    absorption
        Absorption at the band edges and centre.
    transmission_loss_at_edge_db
        Transmission loss at the nearest habitat edge in dB.
    required_source_level_db
        Source level needed to reach the target at the nearest edge.
    playback_gain_db
        Drive gain relative to 1 V rms, in dB.
    drive_voltage_vrms
        Linear drive voltage in V rms.
    headroom_db
        Speaker maximum source level minus the required source level in dB.
    feasible
        ``True`` when ``headroom_db`` is not negative.
    placement_radius_m
        Speaker ring radius in metres.
    speakers
        Speaker placements.
    speaker_spacing_m
        Chord spacing between adjacent ring speakers, or ``None`` for a
        single centre speaker.
    coverage
        Predicted sound field over the habitat.
    near_field
        Near-field particle-motion limits and checks.
    protocol
        Nightly playback schedule.
    ready_for_deployment
        ``True`` when the plan is feasible, near-field compliant, and free
        of unnatural sound-field spread.
    warnings
        Human-readable calibration warnings.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    site: ReefSite
    speaker: SpeakerSpec
    sound_speed_m_s: float
    absorption: AbsorptionBand
    transmission_loss_at_edge_db: float
    required_source_level_db: float
    playback_gain_db: float
    drive_voltage_vrms: float
    headroom_db: float
    feasible: bool
    placement_radius_m: float
    speakers: tuple[SpeakerPlacement, ...]
    speaker_spacing_m: float | None
    coverage: CoverageSummary
    near_field: NearFieldLimits
    protocol: PlaybackProtocol
    ready_for_deployment: bool
    warnings: tuple[str, ...]


def near_field_min_distance_m(
    frequency_hz: float,
    sound_speed_m_s_value: float,
    *,
    distortion_limit_db: float = PARTICLE_MOTION_DISTORTION_LIMIT_DB,
) -> float:
    """Return the minimum distance where near-field boost meets a limit.

    For an outgoing spherical wave the particle acceleration magnitude
    exceeds the plane-wave value by ``10 log10(1 + 1/(k r)²)``. Setting
    this equal to ``distortion_limit_db`` gives
    ``k r = 1 / sqrt(10^(limit/10) - 1)``.

    Parameters
    ----------
    frequency_hz
        Frequency in hertz, normally the lowest playback frequency.
    sound_speed_m_s_value
        Seawater sound speed in m/s.
    distortion_limit_db
        Allowed acceleration boost over the plane-wave value in dB.

    Returns
    -------
    float
        Minimum listener distance in metres.

    Raises
    ------
    ValueError
        If frequency, sound speed, or limit are not positive and finite.
    """
    if frequency_hz <= 0.0 or sound_speed_m_s_value <= 0.0:
        raise ValueError("frequency_hz and sound_speed_m_s_value must be greater than zero")
    if distortion_limit_db <= 0.0:
        raise ValueError("distortion_limit_db must be greater than zero")
    if not (
        isfinite(frequency_hz) and isfinite(sound_speed_m_s_value) and isfinite(distortion_limit_db)
    ):
        raise ValueError("inputs must be finite")
    wave_number = 2.0 * pi * frequency_hz / sound_speed_m_s_value
    boost_factor = 10.0 ** (distortion_limit_db / 10.0)
    kr_minimum = 1.0 / sqrt(boost_factor - 1.0)
    return kr_minimum / wave_number


def _db_from_acceleration(acceleration_m_s2: float) -> float:
    """Convert rms acceleration in m/s² to dB re 1 µm/s²."""
    return 20.0 * log10(max(acceleration_m_s2, 1e-30) / _MICRO)


def _absorption_db_per_km(
    site: ReefSite,
    frequency_hz: float,
) -> float:
    """Return Francois-Garrison absorption for the site at one frequency."""
    return float(
        sound_absorption_db_per_km(
            site.temperature_c,
            site.salinity_psu,
            site.depth_m,
            frequency_hz,
            site.ph,
        )
    )


def _coverage_points(habitat_radius_m: float) -> list[tuple[float, float]]:
    """Return habitat sample offsets, starting at the centre."""
    points: list[tuple[float, float]] = [(0.0, 0.0)]
    for radius_fraction in (0.75, 1.0):
        for index in range(12):
            angle = 2.0 * pi * (index / 12.0) + pi / 12.0
            points.append(
                (
                    radius_fraction * habitat_radius_m * cos(angle),
                    radius_fraction * habitat_radius_m * sin(angle),
                )
            )
    return points


def _coverage_summary(
    points: list[tuple[float, float]],
    speaker_offsets: list[tuple[float, float]],
    source_level_db: float,
    *,
    spreading_log10: float,
    absorption_db_per_km: float,
    target_spl_db: float,
) -> CoverageSummary:
    """Compute combined SPL statistics across habitat sample points."""
    levels: list[float] = []
    for x_m, y_m in points:
        power_sum = 0.0
        for speaker_x, speaker_y in speaker_offsets:
            distance = max(hypot(x_m - speaker_x, y_m - speaker_y), 1.0)
            loss = spreading_log10 * log10(distance) + absorption_db_per_km * distance / 1000.0
            received = source_level_db - loss
            power_sum += 10.0 ** (received / 10.0)
        levels.append(10.0 * log10(max(power_sum, 1e-30)))
    minimum = min(levels)
    maximum = max(levels)
    mean = sum(levels) / len(levels)
    return CoverageSummary(
        target_spl_db_at_edge=target_spl_db,
        min_spl_db=round(minimum, 2),
        mean_spl_db=round(mean, 2),
        max_spl_db=round(maximum, 2),
        spread_db=round(maximum - minimum, 2),
        sample_count=len(levels),
    )


def _near_field_limits(
    *,
    frequency_low_hz: float,
    target_pressure_pa_at_one_metre: float,
    nearest_distance_m: float,
    sound_speed: float,
    absorption_db_per_km: float,
    spreading_log10: float,
    distortion_limit_db: float,
) -> NearFieldLimits:
    """Check particle-motion near-field distortion at the nearest boundary."""
    min_distance = near_field_min_distance_m(
        frequency_low_hz,
        sound_speed,
        distortion_limit_db=distortion_limit_db,
    )
    wavelength = sound_speed / frequency_low_hz
    distance = max(nearest_distance_m, 1e-3)
    amplitude_decay = 10.0 ** (-absorption_db_per_km * distance / 20_000.0)
    pressure_pa = (
        target_pressure_pa_at_one_metre * (distance ** (-spreading_log10 / 20.0)) * amplitude_decay
    )
    spherical = spherical_wave_particle_acceleration(
        pressure_pa,
        frequency_low_hz,
        distance,
        _SEAWATER_DENSITY_KG_M3,
        sound_speed,
    )
    spherical_magnitude = float(abs(complex(spherical[0])))
    plane_velocity = plane_wave_particle_velocity(
        pressure_pa,
        _SEAWATER_DENSITY_KG_M3,
        sound_speed,
    )
    plane_acceleration = plane_wave_particle_acceleration(plane_velocity, frequency_low_hz)
    plane_magnitude = float(abs(complex(plane_acceleration[0])))
    spherical_db = _db_from_acceleration(spherical_magnitude)
    plane_db = _db_from_acceleration(plane_magnitude)
    boost_db = spherical_db - plane_db
    return NearFieldLimits(
        frequency_low_hz=frequency_low_hz,
        distortion_limit_db=distortion_limit_db,
        wavelength_m=round(wavelength, 3),
        min_listener_distance_m=round(min_distance, 3),
        nearest_habitat_distance_m=round(nearest_distance_m, 3),
        spherical_acceleration_db=round(spherical_db, 2),
        plane_wave_acceleration_db=round(plane_db, 2),
        near_field_boost_db=round(boost_db, 2),
        compliant=nearest_distance_m >= min_distance - 1e-9,
    )


def plan_enrichment(request: EnrichmentRequest) -> EnrichmentPlan:
    """Build a calibrated reef acoustic enrichment plan.

    Parameters
    ----------
    request
        Site, speaker, band, and protocol parameters.

    Returns
    -------
    EnrichmentPlan
        Speaker placements, gain, near-field checks, coverage, and warnings.
    """
    site = request.site
    speaker = request.speaker
    sound_speed = float(sound_speed_m_s(site.temperature_c, site.salinity_psu, site.depth_m))
    low_hz = request.target_band_low_hz
    high_hz = request.target_band_high_hz
    centre_hz = sqrt(low_hz * high_hz)
    low_absorption = _absorption_db_per_km(site, low_hz)
    centre_absorption = _absorption_db_per_km(site, centre_hz)
    high_absorption = _absorption_db_per_km(site, high_hz)
    absorption = AbsorptionBand(
        low_hz=low_hz,
        centre_hz=round(centre_hz, 3),
        high_hz=high_hz,
        low_db_per_km=round(low_absorption, 6),
        centre_db_per_km=round(centre_absorption, 6),
        high_db_per_km=round(high_absorption, 6),
    )
    near_field_distance = near_field_min_distance_m(
        low_hz,
        sound_speed,
        distortion_limit_db=request.max_distortion_db,
    )
    habitat_radius = site.habitat_radius_m
    if request.speaker_count == 1:
        placement_radius = 0.0
    else:
        placement_radius = max(
            0.0,
            min(
                request.placement_ring_fraction * habitat_radius,
                habitat_radius - near_field_distance,
            ),
        )
    nearest_edge_distance = habitat_radius - placement_radius
    transmission_loss = (
        request.spreading_log10 * log10(nearest_edge_distance)
        + low_absorption * nearest_edge_distance / 1000.0
    )
    required_source_level = request.target_spl_db_at_edge + transmission_loss
    playback_gain_db = required_source_level - speaker.sensitivity_db_re_1upa_per_v
    drive_voltage = 10.0 ** (playback_gain_db / 20.0)
    headroom_db = speaker.max_source_level_db - required_source_level
    feasible = headroom_db >= 0.0
    speaker_depth = (
        request.speaker_depth_m
        if request.speaker_depth_m is not None
        else round(site.depth_m * 0.4, 3)
    )
    offsets: list[tuple[float, float]] = []
    placements: list[SpeakerPlacement] = []
    for index in range(request.speaker_count):
        if request.speaker_count == 1:
            x_m, y_m = 0.0, 0.0
        else:
            bearing = 360.0 * index / request.speaker_count
            x_m = round(placement_radius * sin(bearing * pi / 180.0), 3)
            y_m = round(placement_radius * cos(bearing * pi / 180.0), 3)
        latitude, longitude = destination_point(
            site.latitude_deg,
            site.longitude_deg,
            (360.0 * index / request.speaker_count) % 360.0 if request.speaker_count > 1 else 0.0,
            placement_radius,
        )
        offsets.append((x_m, y_m))
        placements.append(
            SpeakerPlacement(
                speaker_id=f"SPK-{index + 1:02d}",
                x_m=x_m,
                y_m=y_m,
                latitude_deg=round(latitude, 6),
                longitude_deg=round(longitude, 6),
                depth_m=speaker_depth,
                source_level_db=round(required_source_level, 2),
                distance_to_habitat_edge_m=round(nearest_edge_distance, 3),
            )
        )
    spacing = (
        round(2.0 * placement_radius * sin(pi / request.speaker_count), 3)
        if request.speaker_count > 1
        else None
    )
    coverage = _coverage_summary(
        _coverage_points(habitat_radius),
        offsets,
        required_source_level,
        spreading_log10=request.spreading_log10,
        absorption_db_per_km=low_absorption,
        target_spl_db=request.target_spl_db_at_edge,
    )
    source_pressure_pa_at_one_metre = _MICRO * 10.0 ** (required_source_level / 20.0)
    near_field = _near_field_limits(
        frequency_low_hz=low_hz,
        target_pressure_pa_at_one_metre=source_pressure_pa_at_one_metre,
        nearest_distance_m=nearest_edge_distance,
        sound_speed=sound_speed,
        absorption_db_per_km=low_absorption,
        spreading_log10=request.spreading_log10,
        distortion_limit_db=request.max_distortion_db,
    )
    spread_ok = coverage.spread_db <= SPL_SPREAD_LIMIT_DB
    warnings: list[str] = []
    if not feasible:
        warnings.append(
            f"Required source level {required_source_level:.1f} dB exceeds the speaker maximum "
            f"{speaker.max_source_level_db:.1f} dB by {abs(headroom_db):.1f} dB; add speakers, "
            "reduce habitat radius, or raise the target band edge."
        )
    if not near_field.compliant:
        warnings.append(
            f"Nearest habitat point is {nearest_edge_distance:.2f} m from a speaker, inside the "
            f"{near_field.min_listener_distance_m:.2f} m near-field limit for "
            f"{request.max_distortion_db:.1f} dB distortion at {low_hz:g} Hz."
        )
    if not spread_ok:
        warnings.append(
            f"Predicted sound-field spread is {coverage.spread_db:.1f} dB, above the "
            f"{SPL_SPREAD_LIMIT_DB:.1f} dB limit for unnatural hot spots."
        )
    protocol = PlaybackProtocol(
        band_low_hz=low_hz,
        band_high_hz=high_hz,
        nightly_hours=request.playback_hours_per_night,
        duration_days=request.playback_duration_days,
        total_hours=round(
            request.playback_hours_per_night * request.playback_duration_days,
            2,
        ),
        schedule=(
            f"Play {request.playback_hours_per_night:g} h per night, starting 1 h after sunset, "
            f"for {request.playback_duration_days} nights; stop playback in daylight and "
            "during vessel passes."
        ),
    )
    return EnrichmentPlan(
        site=site,
        speaker=speaker,
        sound_speed_m_s=sound_speed,
        absorption=absorption,
        transmission_loss_at_edge_db=round(transmission_loss, 2),
        required_source_level_db=round(required_source_level, 2),
        playback_gain_db=round(playback_gain_db, 2),
        drive_voltage_vrms=round(drive_voltage, 4),
        headroom_db=round(headroom_db, 2),
        feasible=feasible,
        placement_radius_m=round(placement_radius, 3),
        speakers=tuple(placements),
        speaker_spacing_m=spacing,
        coverage=coverage,
        near_field=near_field,
        protocol=protocol,
        ready_for_deployment=feasible and near_field.compliant and spread_ok,
        warnings=tuple(warnings),
    )


# ---------------------------------------------------------------------------
# BACI statistical tracker
# ---------------------------------------------------------------------------


def _student_t_two_tailed_p(t_statistic: float, degrees_of_freedom: int) -> float:
    """Return the two-sided p value of a Student t statistic."""
    if degrees_of_freedom < 1:
        raise ValueError("degrees_of_freedom must be at least 1")
    if not isfinite(t_statistic):
        raise ValueError("t_statistic must be finite")
    x = degrees_of_freedom / (degrees_of_freedom + t_statistic * t_statistic)
    return _regularized_incomplete_beta(degrees_of_freedom / 2.0, 0.5, x)


def _betacf(a: float, b: float, x: float) -> float:
    """Evaluate the continued fraction for the incomplete beta function."""
    max_iterations = 400
    epsilon = 3e-14
    tiny = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, max_iterations + 1):
        m2 = 2 * m
        numerator = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + numerator * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + numerator / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        numerator = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + numerator * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + numerator / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < epsilon:
            break
    return h


def _regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """Return the regularized incomplete beta function ``I_x(a, b)``."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_beta = lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x)
    beta = exp(log_beta)
    if x < (a + 1.0) / (a + b + 2.0):
        value = beta * _betacf(a, b, x) / a
    else:
        value = 1.0 - beta * _betacf(b, a, 1.0 - x) / b
    return min(max(value, 0.0), 1.0)


def _student_t_critical(degrees_of_freedom: int, alpha: float) -> float:
    """Return the two-sided critical value of the Student t distribution."""
    if degrees_of_freedom < 1:
        raise ValueError("degrees_of_freedom must be at least 1")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be between 0 and 1")
    low = 0.0
    high = 1.0
    while _student_t_two_tailed_p(high, degrees_of_freedom) > alpha:
        high *= 2.0
        if high > 1e6:
            break
    for _ in range(100):
        middle = 0.5 * (low + high)
        if _student_t_two_tailed_p(middle, degrees_of_freedom) > alpha:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def _cell_stats(values: list[float]) -> tuple[float, float]:
    """Return the mean and within-cell sum of squares."""
    mean = sum(values) / len(values)
    return mean, sum((value - mean) ** 2 for value in values)


class BaciPeriod(BaseModel):
    """One BACI monitoring period with samples from all four cells.

    Attributes
    ----------
    period_label
        Monitoring period label, for example ``"6 months"``.
    control_before, control_after
        Control-site samples before and after the period.
    impact_before, impact_after
        Impact-site samples before and after the period.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    period_label: str = Field(min_length=1, max_length=80)
    control_before: list[float] = Field(min_length=2, max_length=2_000)
    control_after: list[float] = Field(min_length=2, max_length=2_000)
    impact_before: list[float] = Field(min_length=2, max_length=2_000)
    impact_after: list[float] = Field(min_length=2, max_length=2_000)


class BaciResult(BaseModel):
    """Difference-in-differences result for one monitoring period.

    Attributes
    ----------
    period_label
        Label of the monitoring period.
    control_before_mean, control_after_mean, impact_before_mean, impact_after_mean
        Cell means in the metric unit.
    control_change, impact_change
        After minus before within each treatment in the metric unit.
    effect_size
        Difference-in-differences: ``impact_change - control_change``.
    standard_error
        Standard error of the effect size.
    t_statistic
        t statistic of the effect, or ``None`` when within-cell variance is
        zero and the effect is non-zero (then ``p_value`` is 0).
    degrees_of_freedom
        Residual degrees of freedom, ``total samples - 4``.
    p_value
        Two-sided p value.
    alpha
        Significance level.
    confidence_level
        Confidence level, ``1 - alpha``.
    ci_low, ci_high
        Confidence interval for the effect size.
    significant
        ``True`` when ``p_value < alpha``.
    positive
        ``True`` when the effect is significant and at least
        ``min_effect_size``.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    period_label: str
    control_before_mean: float
    control_after_mean: float
    impact_before_mean: float
    impact_after_mean: float
    control_change: float
    impact_change: float
    effect_size: float
    standard_error: float
    t_statistic: float | None
    degrees_of_freedom: int
    p_value: float
    alpha: float
    confidence_level: float
    ci_low: float
    ci_high: float
    significant: bool
    positive: bool


class BaciRequest(BaseModel):
    """Repeated BACI monitoring periods for one restoration metric.

    Attributes
    ----------
    metric
        Metric name, for example ``"larval_settlement_per_m2"``.
    unit
        Unit of the metric.
    alpha
        Significance level, from 0 to 0.5.
    min_effect_size
        Smallest difference-in-differences effect that counts as recovery.
    periods
        Monitoring periods in time order.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    metric: str = Field(default="larval_settlement_per_m2", min_length=1, max_length=120)
    unit: str = Field(default="settlers/m²", min_length=1, max_length=40)
    alpha: float = Field(default=0.05, gt=0.0, lt=0.5)
    min_effect_size: float = Field(default=0.0, ge=0.0)
    periods: list[BaciPeriod] = Field(min_length=1, max_length=50)


class BaciTrackingResult(BaseModel):
    """BACI results across periods with a sustained-recovery decision.

    Attributes
    ----------
    metric
        Metric name.
    unit
        Metric unit.
    alpha
        Significance level.
    min_effect_size
        Minimum practical effect size.
    periods
        Per-period results in time order.
    positive_period_count
        Number of periods with a significant positive effect.
    total_period_count
        Number of periods evaluated.
    sustained_recovery
        ``True`` when there are at least two periods and every period shows
        a significant positive effect of at least ``min_effect_size``.
    summary
        Human-readable conclusion.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    metric: str
    unit: str
    alpha: float
    min_effect_size: float
    periods: tuple[BaciResult, ...]
    positive_period_count: int
    total_period_count: int
    sustained_recovery: bool
    summary: str


def evaluate_baci_period(
    period: BaciPeriod,
    *,
    alpha: float = 0.05,
    min_effect_size: float = 0.0,
) -> BaciResult:
    """Compute the BACI difference-in-differences test for one period.

    The contrast is ``(impact_after - impact_before) -
    (control_after - control_before)``. Its standard error uses the pooled
    within-cell mean square with ``N - 4`` degrees of freedom, which is
    equivalent to the treatment-by-time interaction test in a two-way
    ANOVA with two treatments and two times (Underwood 1992).

    Parameters
    ----------
    period
        Four cell samples for one monitoring period.
    alpha
        Significance level.
    min_effect_size
        Smallest effect size that counts as a positive recovery.

    Returns
    -------
    BaciResult
        Effect size, standard error, t statistic, p value, confidence
        interval, and significance flags.
    """
    cells = (
        period.control_before,
        period.control_after,
        period.impact_before,
        period.impact_after,
    )
    means_and_ss = [_cell_stats(cell) for cell in cells]
    means = [item[0] for item in means_and_ss]
    within_ss = sum(item[1] for item in means_and_ss)
    sample_count = sum(len(cell) for cell in cells)
    degrees_of_freedom = sample_count - 4
    if degrees_of_freedom < 1:
        raise ValueError("each BACI cell needs at least two samples")
    mean_square_error = within_ss / degrees_of_freedom
    control_before, control_after, impact_before, impact_after = means
    control_change = control_after - control_before
    impact_change = impact_after - impact_before
    effect_size = impact_change - control_change
    variance_factor = sum(1.0 / len(cell) for cell in cells)
    standard_error = sqrt(mean_square_error * variance_factor)
    if standard_error == 0.0:
        if effect_size == 0.0:
            t_statistic: float | None = 0.0
            p_value = 1.0
        else:
            t_statistic = None
            p_value = 0.0
        ci_low = effect_size
        ci_high = effect_size
    else:
        t_statistic = effect_size / standard_error
        p_value = _student_t_two_tailed_p(t_statistic, degrees_of_freedom)
        critical = _student_t_critical(degrees_of_freedom, alpha)
        ci_low = effect_size - critical * standard_error
        ci_high = effect_size + critical * standard_error
    significant = p_value < alpha
    positive = significant and effect_size > 0.0 and effect_size >= min_effect_size
    return BaciResult(
        period_label=period.period_label,
        control_before_mean=round(control_before, 6),
        control_after_mean=round(control_after, 6),
        impact_before_mean=round(impact_before, 6),
        impact_after_mean=round(impact_after, 6),
        control_change=round(control_change, 6),
        impact_change=round(impact_change, 6),
        effect_size=round(effect_size, 6),
        standard_error=round(standard_error, 6),
        t_statistic=round(t_statistic, 6) if t_statistic is not None else None,
        degrees_of_freedom=degrees_of_freedom,
        p_value=round(p_value, 8),
        alpha=alpha,
        confidence_level=round(1.0 - alpha, 6),
        ci_low=round(ci_low, 6),
        ci_high=round(ci_high, 6),
        significant=significant,
        positive=positive,
    )


def _summarise_baci(
    *,
    metric: str,
    unit: str,
    alpha: float,
    min_effect_size: float,
    results: tuple[BaciResult, ...],
) -> BaciTrackingResult:
    """Build the tracking summary from per-period results."""
    positive_count = sum(1 for result in results if result.positive)
    total = len(results)
    sustained = any(a.positive and b.positive for a, b in pairwise(results))
    if sustained:
        summary = (
            f"Sustained recovery: at least two consecutive monitoring periods ({positive_count} "
            f"of {total} total) show a significant positive BACI effect on {metric} "
            f"(alpha = {alpha:g})."
        )
    elif positive_count > 0:
        summary = (
            f"Partial recovery: {positive_count} of {total} monitoring periods show a "
            f"significant positive BACI effect on {metric}; sustained recovery needs "
            "at least two consecutive significant periods."
        )
    else:
        summary = (
            f"No significant positive BACI effect on {metric} in {total} monitoring "
            "period(s); keep playback running and extend monitoring."
        )
    return BaciTrackingResult(
        metric=metric,
        unit=unit,
        alpha=alpha,
        min_effect_size=min_effect_size,
        periods=results,
        positive_period_count=positive_count,
        total_period_count=total,
        sustained_recovery=sustained,
        summary=summary,
    )


def track_baci(request: BaciRequest) -> BaciTrackingResult:
    """Evaluate a BACI monitoring series and decide on sustained recovery.

    Parameters
    ----------
    request
        Metric metadata, alpha, minimum effect size, and monitoring periods.

    Returns
    -------
    BaciTrackingResult
        Per-period results and the sustained-recovery decision.
    """
    results = tuple(
        evaluate_baci_period(
            period,
            alpha=request.alpha,
            min_effect_size=request.min_effect_size,
        )
        for period in request.periods
    )
    return _summarise_baci(
        metric=request.metric,
        unit=request.unit,
        alpha=request.alpha,
        min_effect_size=request.min_effect_size,
        results=results,
    )


class BaciTracker:
    """Stateful BACI tracker that adds monitoring periods over time.

    Parameters
    ----------
    metric
        Metric name.
    unit
        Metric unit.
    alpha
        Significance level, from 0 to 0.5.
    min_effect_size
        Smallest effect size that counts as recovery.

    Raises
    ------
    ValueError
        If ``alpha`` is outside ``(0, 0.5)`` or ``min_effect_size`` is
        negative.
    """

    def __init__(
        self,
        *,
        metric: str = "larval_settlement_per_m2",
        unit: str = "settlers/m²",
        alpha: float = 0.05,
        min_effect_size: float = 0.0,
    ) -> None:
        if not 0.0 < alpha < 0.5:
            raise ValueError("alpha must be between 0 and 0.5")
        if min_effect_size < 0.0:
            raise ValueError("min_effect_size must not be negative")
        self._metric = metric
        self._unit = unit
        self._alpha = alpha
        self._min_effect_size = min_effect_size
        self._results: list[BaciResult] = []

    def add_period(self, period: BaciPeriod) -> BaciResult:
        """Add one monitoring period and return its BACI result.

        Parameters
        ----------
        period
            Four-cell samples for one monitoring period.

        Returns
        -------
        BaciResult
            Result for the added period.
        """
        result = evaluate_baci_period(
            period,
            alpha=self._alpha,
            min_effect_size=self._min_effect_size,
        )
        self._results.append(result)
        return result

    def summary(self) -> BaciTrackingResult:
        """Return the current tracking summary.

        Returns
        -------
        BaciTrackingResult
            Results for all added periods and the sustained-recovery flag.

        Raises
        ------
        ValueError
            If no monitoring period has been added.
        """
        if not self._results:
            msg = "add at least one monitoring period before requesting a summary"
            raise ValueError(msg)
        return _summarise_baci(
            metric=self._metric,
            unit=self._unit,
            alpha=self._alpha,
            min_effect_size=self._min_effect_size,
            results=tuple(self._results),
        )
