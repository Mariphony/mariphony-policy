"""Versioned acoustic impact rulebook for multi-taxa regulatory screening.

The rulebook is executable regulation: thresholds are data, and one
evaluator applies the same six criteria to every taxon group. Legacy
screening often stops at marine-mammal pressure criteria (peak sound
pressure level and cumulative sound exposure level). This rulebook also
screens:

* acoustic pressure (SPL rms, SPL peak, and cumulative SEL),
* particle motion and seabed vibration (particle acceleration in
  ``dB re 1 µm/s²``), and
* chronic communication-space masking (percent reduction in active
  acoustic space).

Ziphiidae (beaked whales) carry a strict behavioural and sonar ceiling in
addition to the tiered thresholds, because short sonar exposures at levels
below injury thresholds can still trigger dangerous behavioural responses.

The numeric thresholds are illustrative screening values adapted from the
cited guidance. They are not a substitute for a regulator-approved
assessment.
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import date
from enum import StrEnum
from math import isfinite
from types import MappingProxyType
from typing import Self

from pydantic import BaseModel, ConfigDict, Field, model_validator

from mariphony_policy.thresholds.weighting import (
    SpectralExposureInput,
    WeightedExposureAssessment,
    evaluate_weighted_spectrum,
)

RULEBOOK_VERSION = "2026.1"
"""Version identifier of the default screening rulebook."""

REFERENCE_SPREADING_LOG10_R = 15.0
"""Practical spreading law (``TL = 15 log10 R``) for communication space."""

ACTIVE_SPACE_DIMENSIONS = 2.0
"""The active acoustic space is treated as a two-dimensional habitat area."""

_THRESHOLD_PAIR_UNITS = {
    "spl_rms_db": "dB re 1 µPa rms",
    "spl_peak_db": "dB re 1 µPa peak",
    "sel_cum_db": "dB re 1 µPa²·s",
    "particle_acceleration_db": "dB re 1 µm/s² rms",
    "communication_space_loss_pct": "% active acoustic space lost",
}


class TaxonGroup(StrEnum):
    """Taxon groups with distinct acoustic sensitivity pathways.

    Attributes
    ----------
    LOW_FREQUENCY_CETACEAN
        Mysticetes (baleen whales), sensitive to low-frequency noise.
    MID_FREQUENCY_CETACEAN
        Delphinids, sperm whales, and other mid-frequency odontocetes.
    HIGH_FREQUENCY_CETACEAN
        Porpoises and river dolphins, sensitive to high-frequency noise.
    ZIPHIIDAE
        Deep-diving beaked whales with a strict behavioural and sonar
        ceiling.
    TELEOST_SWIM_BLADDER
        Teleost fishes that detect pressure with a swim bladder.
    TELEOST_NO_SWIM_BLADDER
        Teleost fishes that rely mainly on particle motion.
    BENTHIC_INVERTEBRATE
        Benthic crustaceans and cephalopods exposed to seabed vibration.
    PELAGIC_LARVAE
        Pelagic larval stages of fishes and invertebrates.
    """

    LOW_FREQUENCY_CETACEAN = "low_frequency_cetacean"
    MID_FREQUENCY_CETACEAN = "mid_frequency_cetacean"
    HIGH_FREQUENCY_CETACEAN = "high_frequency_cetacean"
    ZIPHIIDAE = "ziphiidae"
    TELEOST_SWIM_BLADDER = "teleost_swim_bladder"
    TELEOST_NO_SWIM_BLADDER = "teleost_no_swim_bladder"
    BENTHIC_INVERTEBRATE = "benthic_invertebrate"
    PELAGIC_LARVAE = "pelagic_larvae"


class EvaluationStatus(StrEnum):
    """Compliance state of a metric, a taxon, or a whole scenario.

    Attributes
    ----------
    PASS
        Measured value is at or below the caution threshold.
    CAUTION
        Measured value is above the caution threshold but at or below the
        fail threshold, or the behavioural ceiling is reached.
    FAIL
        Measured value is above the fail threshold.
    NOT_ASSESSED
        Metric data were not supplied, for example missing noise levels for
        the communication-space criterion.
    """

    PASS = "PASS"
    CAUTION = "CAUTION"
    FAIL = "FAIL"
    NOT_ASSESSED = "NOT_ASSESSED"


_SEVERITY = {
    EvaluationStatus.PASS: 0,
    EvaluationStatus.CAUTION: 1,
    EvaluationStatus.FAIL: 2,
    EvaluationStatus.NOT_ASSESSED: -1,
}


def communication_space_loss_pct(
    baseline_noise_db: float,
    exposed_noise_db: float,
    *,
    spreading_log10_r: float = REFERENCE_SPREADING_LOG10_R,
    dimensions: float = ACTIVE_SPACE_DIMENSIONS,
) -> float:
    """Compute chronic loss of active acoustic space in percent.

    A call is audible out to the range where its received level exceeds the
    band noise by the detection threshold. With practical spreading
    ``TL = n log10 R`` the audible radius shrinks by a factor
    ``10 ** (-delta / n)`` for a noise rise ``delta``. The active acoustic
    space area in ``dimensions`` dimensions therefore shrinks by
    ``10 ** (-dimensions * delta / n)``.

    Parameters
    ----------
    baseline_noise_db
        Baseline band noise level in dB re 1 µPa.
    exposed_noise_db
        Project band noise level in dB re 1 µPa.
    spreading_log10_r
        Spreading-law coefficient ``n`` in ``TL = n log10 R``. The default
        15 is a practical shelf-water value between cylindrical (10) and
        spherical (20) spreading.
    dimensions
        Number of spatial dimensions of the active space. The default 2
        treats the habitat as a horizontal area.

    Returns
    -------
    float
        Reduction in active acoustic space from 0 to 100 percent.

    Raises
    ------
    ValueError
        If a level is not finite, or the spreading coefficient or dimension
        count is not positive.
    """
    if not (isfinite(baseline_noise_db) and isfinite(exposed_noise_db)):
        raise ValueError("baseline_noise_db and exposed_noise_db must be finite")
    if spreading_log10_r <= 0.0 or not isfinite(spreading_log10_r):
        raise ValueError("spreading_log10_r must be finite and greater than zero")
    if dimensions <= 0.0 or not isfinite(dimensions):
        raise ValueError("dimensions must be finite and greater than zero")
    delta_db = exposed_noise_db - baseline_noise_db
    if delta_db <= 0.0:
        return 0.0
    loss = float((1.0 - 10.0 ** (-dimensions * delta_db / spreading_log10_r)) * 100.0)
    return float(min(max(loss, 0.0), 100.0))


class ThresholdPair(BaseModel):
    """Caution and fail thresholds for one metric.

    Attributes
    ----------
    caution
        Lowest value that triggers a CAUTION result.
    fail
        Lowest value that triggers a FAIL result. Must exceed ``caution``.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    caution: float
    fail: float

    @model_validator(mode="after")
    def _check_order(self) -> Self:
        """Require the fail threshold to be strictly above the caution threshold."""
        if self.fail <= self.caution:
            raise ValueError("fail threshold must be greater than caution threshold")
        return self


class TaxonThresholdRule(BaseModel):
    """Thresholds for one taxon group across all screening criteria.

    Attributes
    ----------
    group
        Taxon group this rule applies to.
    label
        Human-readable group name.
    description
        Short explanation of the sensitivity pathway.
    communication_band_hz
        Frequency band of the active communication space in hertz.
    spl_rms_db
        Sound pressure level rms thresholds in dB re 1 µPa.
    spl_peak_db
        Peak sound pressure level thresholds in dB re 1 µPa.
    sel_cum_db
        Cumulative sound exposure level thresholds in dB re 1 µPa²·s.
    particle_acceleration_db
        Particle acceleration thresholds in dB re 1 µm/s² rms.
    communication_space_loss_pct
        Active acoustic space loss thresholds in percent.
    behavioural_ceiling_spl_rms_db
        Optional strict behavioural or sonar ceiling in dB re 1 µPa rms.
        Reaching the ceiling is at least a CAUTION result, even when the
        value equals the caution threshold.
    references
        Sources supporting the thresholds for this group.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    group: TaxonGroup
    label: str = Field(min_length=1, max_length=160)
    description: str = Field(min_length=1, max_length=400)
    communication_band_hz: tuple[float, float]
    spl_rms_db: ThresholdPair
    spl_peak_db: ThresholdPair
    sel_cum_db: ThresholdPair
    particle_acceleration_db: ThresholdPair
    communication_space_loss_pct: ThresholdPair
    behavioural_ceiling_spl_rms_db: float | None = None
    references: tuple[str, ...] = ()

    @model_validator(mode="after")
    def _check_band(self) -> Self:
        """Require an ordered, positive communication band."""
        low_hz, high_hz = self.communication_band_hz
        if low_hz <= 0.0 or high_hz <= low_hz:
            raise ValueError("communication_band_hz must be positive and increasing")
        return self


class AcousticRulebook(BaseModel):
    """Versioned, immutable set of taxon thresholds.

    Attributes
    ----------
    version
        Rulebook version string.
    effective_date
        Date from which this version applies.
    title
        Short rulebook title.
    description
        Scope and screening approach.
    active_space_spreading_log10_r
        Spreading coefficient used for communication-space masking.
    rules
        Exactly one threshold rule for each :class:`TaxonGroup`.
    amendment_history
        Human-readable amendment notes, newest first.
    references
        Core references shared by the rulebook.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    version: str = Field(min_length=1, max_length=32)
    effective_date: date
    title: str = Field(min_length=1, max_length=200)
    description: str = Field(min_length=1, max_length=800)
    active_space_spreading_log10_r: float = Field(
        default=REFERENCE_SPREADING_LOG10_R,
        gt=0.0,
        le=30.0,
    )
    rules: dict[TaxonGroup, TaxonThresholdRule]
    amendment_history: tuple[str, ...] = ()
    references: tuple[str, ...] = ()

    @model_validator(mode="after")
    def _check_rules(self) -> Self:
        """Require one rule per taxon group, keyed by its own group."""
        missing = [group.value for group in TaxonGroup if group not in self.rules]
        if missing:
            msg = f"rulebook is missing threshold rules for: {', '.join(missing)}"
            raise ValueError(msg)
        for key, rule in self.rules.items():
            if key is not rule.group:
                msg = f"rule key '{key.value}' does not match rule group '{rule.group.value}'"
                raise ValueError(msg)
        return self

    def rule_for(self, group: TaxonGroup) -> TaxonThresholdRule:
        """Return the threshold rule for one taxon group.

        Parameters
        ----------
        group
            Taxon group to look up.

        Returns
        -------
        TaxonThresholdRule
            Thresholds for the group.
        """
        return self.rules[group]


class AcousticExposure(BaseModel):
    """Acoustic exposure metrics for one project scenario.

    Attributes
    ----------
    scenario_id
        Optional label for the scenario.
    spl_rms_db
        Sound pressure level rms in dB re 1 µPa.
    spl_peak_db
        Peak sound pressure level in dB re 1 µPa.
    sel_cum_db
        Cumulative sound exposure level in dB re 1 µPa²·s.
    particle_acceleration_db
        Particle acceleration rms in dB re 1 µm/s².
    baseline_band_noise_db
        Baseline noise in the communication band in dB re 1 µPa. Must be
        supplied together with ``exposed_band_noise_db``.
    exposed_band_noise_db
        Project noise in the communication band in dB re 1 µPa.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    scenario_id: str | None = Field(default=None, min_length=1, max_length=128)
    spl_rms_db: float
    spl_peak_db: float
    sel_cum_db: float
    particle_acceleration_db: float
    baseline_band_noise_db: float | None = None
    exposed_band_noise_db: float | None = None

    @model_validator(mode="after")
    def _check_noise_pair(self) -> Self:
        """Require both band noise levels or neither."""
        has_baseline = self.baseline_band_noise_db is not None
        has_exposed = self.exposed_band_noise_db is not None
        if has_baseline != has_exposed:
            msg = "baseline_band_noise_db and exposed_band_noise_db must be provided together"
            raise ValueError(msg)
        return self

    def active_space_loss_pct(
        self,
        *,
        spreading_log10_r: float = REFERENCE_SPREADING_LOG10_R,
    ) -> float | None:
        """Return chronic communication-space loss in percent, when noise data exist.

        Parameters
        ----------
        spreading_log10_r
            Spreading coefficient used for the active-space area.

        Returns
        -------
        float or None
            Loss from 0 to 100 percent, or ``None`` when band noise levels
            were not supplied.
        """
        if self.baseline_band_noise_db is None or self.exposed_band_noise_db is None:
            return None
        return communication_space_loss_pct(
            self.baseline_band_noise_db,
            self.exposed_band_noise_db,
            spreading_log10_r=spreading_log10_r,
        )


class MetricEvaluation(BaseModel):
    """Result of one criterion for one taxon group.

    Attributes
    ----------
    metric
        Metric identifier, for example ``spl_rms_db``.
    unit
        Unit of the measured value and limits.
    measured
        Measured value, or ``None`` when the criterion was not assessed.
    caution_limit
        Caution threshold.
    fail_limit
        Fail threshold.
    margin_to_fail
        ``fail_limit - measured``. A negative value exceeds the fail limit.
    status
        PASS, CAUTION, FAIL, or NOT_ASSESSED.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    metric: str
    unit: str
    measured: float | None
    caution_limit: float
    fail_limit: float
    margin_to_fail: float | None
    status: EvaluationStatus


class TaxonEvaluation(BaseModel):
    """Compliance result for one taxon group.

    Attributes
    ----------
    group
        Evaluated taxon group.
    label
        Human-readable group name.
    status
        Worst status across all checks, raised to at least CAUTION when the
        behavioural ceiling is reached.
    checks
        Individual metric results.
    governing_metric
        Metric with the smallest margin to its fail limit.
    governing_margin
        Smallest margin to a fail limit, in the metric's unit.
    behavioural_ceiling_exceeded
        ``True`` when the exposure reaches a strict behavioural ceiling.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    group: TaxonGroup
    label: str
    status: EvaluationStatus
    checks: tuple[MetricEvaluation, ...]
    governing_metric: str | None
    governing_margin: float | None
    behavioural_ceiling_exceeded: bool


class RulebookEvaluation(BaseModel):
    """Complete rulebook result for one exposure scenario.

    Attributes
    ----------
    rulebook_version
        Version of the rulebook that produced this result.
    effective_date
        Effective date of the rulebook.
    scenario
        The evaluated exposure.
    overall_status
        FAIL if any group fails, CAUTION if any group is caution, otherwise
        PASS.
    taxon_results
        Per-group evaluations in canonical taxon order.
    pass_count, caution_count, fail_count
        Number of groups with each PASS or worse status.
    failing_groups
        Groups with status FAIL.
    masking_loss_pct
        Communication-space loss applied to every group, if assessed.
    unassessed_metrics
        Metrics that had no input data.
    references
        References of the applied rulebook.
    """

    model_config = ConfigDict(frozen=True, extra="forbid", allow_inf_nan=False)

    rulebook_version: str
    effective_date: date
    scenario: AcousticExposure
    overall_status: EvaluationStatus
    taxon_results: tuple[TaxonEvaluation, ...]
    pass_count: int
    caution_count: int
    fail_count: int
    failing_groups: tuple[TaxonGroup, ...]
    masking_loss_pct: float | None
    unassessed_metrics: tuple[str, ...]
    weighted_assessments: tuple[WeightedExposureAssessment, ...] = ()
    references: tuple[str, ...]


def _pair(caution: float, fail: float) -> ThresholdPair:
    """Build a threshold pair from caution and fail values."""
    return ThresholdPair(caution=caution, fail=fail)


def _rule(
    *,
    group: TaxonGroup,
    label: str,
    description: str,
    band_hz: tuple[float, float],
    spl_rms: tuple[float, float],
    spl_peak: tuple[float, float],
    sel_cum: tuple[float, float],
    acceleration: tuple[float, float],
    masking: tuple[float, float],
    ceiling_db: float | None = None,
) -> TaxonThresholdRule:
    """Build one taxon rule with the shared rulebook references."""
    return TaxonThresholdRule(
        group=group,
        label=label,
        description=description,
        communication_band_hz=band_hz,
        spl_rms_db=_pair(*spl_rms),
        spl_peak_db=_pair(*spl_peak),
        sel_cum_db=_pair(*sel_cum),
        particle_acceleration_db=_pair(*acceleration),
        communication_space_loss_pct=_pair(*masking),
        behavioural_ceiling_spl_rms_db=ceiling_db,
        references=_CORE_REFERENCES,
    )


_CORE_REFERENCES: tuple[str, ...] = (
    "NOAA Fisheries (2024). Technical Guidance for Assessing the Effects of "
    "Anthropogenic Sound on Marine Mammal Hearing, Version 3.0 (NMFS-OPR-71).",
    "Popper, A. N. et al. (2014). ASA S3/SC1.4 TR-2014 Sound Exposure Guidelines for "
    "Fishes and Sea Turtles. Springer.",
    "Hawkins, A. D., Pembroke, A. E., and Popper, A. N. (2015). Information gaps in "
    "understanding the effects of noise on fishes and invertebrates. Reviews in Fish "
    "Biology and Fisheries 25, 39-64.",
    "Clark, C. W. et al. (2009). Acoustic masking in marine ecosystems: intuitions, "
    "analysis, and implication. Marine Ecology Progress Series 395, 201-222.",
    "Southall, B. L. et al. (2019). Marine mammal noise exposure criteria: updated "
    "scientific recommendations for residual hearing effects. Aquatic Mammals 45(2), 125-232.",
    "Tyack, P. L. et al. (2011). Beaked whales respond to simulated and actual navy sonar. "
    "PLoS ONE 6(3), e17009; DeRuiter, S. L. et al. (2013), Biol. Lett. 9, 20130223.",
)

_RULE_LIST: tuple[TaxonThresholdRule, ...] = (
    _rule(
        group=TaxonGroup.LOW_FREQUENCY_CETACEAN,
        label="Low-frequency cetaceans (mysticetes)",
        description=(
            "Baleen whales use low-frequency calls for long-range communication and "
            "are most exposed to shipping and seismic noise below 1 kHz."
        ),
        band_hz=(20.0, 1_000.0),
        spl_rms=(150.0, 180.0),
        spl_peak=(170.0, 222.0),
        sel_cum=(150.0, 183.0),
        acceleration=(120.0, 140.0),
        masking=(25.0, 50.0),
    ),
    _rule(
        group=TaxonGroup.MID_FREQUENCY_CETACEAN,
        label="High-frequency cetaceans (NOAA 2024 HF; delphinids, sperm whales)",
        description=(
            "Toothed whales using mid-frequency whistles and clicks; sensitive to "
            "sonar, vessel noise, and communication masking."
        ),
        band_hz=(150.0, 2_000.0),
        spl_rms=(150.0, 185.0),
        spl_peak=(175.0, 230.0),
        sel_cum=(150.0, 193.0),
        acceleration=(120.0, 140.0),
        masking=(25.0, 50.0),
    ),
    _rule(
        group=TaxonGroup.HIGH_FREQUENCY_CETACEAN,
        label="Very high-frequency cetaceans (NOAA 2024 VHF; porpoises, river dolphins)",
        description=(
            "Small odontocetes with high-frequency echolocation; narrowband noise "
            "above 20 kHz can mask foraging clicks."
        ),
        band_hz=(2_000.0, 150_000.0),
        spl_rms=(140.0, 165.0),
        spl_peak=(165.0, 202.0),
        sel_cum=(140.0, 159.0),
        acceleration=(120.0, 140.0),
        masking=(25.0, 50.0),
    ),
    _rule(
        group=TaxonGroup.ZIPHIIDAE,
        label="Ziphiidae (beaked whales) - strict sonar ceiling",
        description=(
            "Deep-diving beaked whales show strong behavioural avoidance of sonar and "
            "vessel noise. Reaching the behavioural ceiling of 120 dB re 1 µPa rms is "
            "at least a CAUTION result, and 140 dB rms is a FAIL result."
        ),
        band_hz=(1_000.0, 40_000.0),
        spl_rms=(120.0, 140.0),
        spl_peak=(135.0, 155.0),
        sel_cum=(120.0, 145.0),
        acceleration=(125.0, 140.0),
        masking=(15.0, 35.0),
        ceiling_db=120.0,
    ),
    _rule(
        group=TaxonGroup.TELEOST_SWIM_BLADDER,
        label="Teleost fishes with swim bladder",
        description=(
            "Swim-bladder fishes detect pressure and particle motion; drumming and "
            "hearing are sensitive to both pathways."
        ),
        band_hz=(50.0, 2_000.0),
        spl_rms=(150.0, 180.0),
        spl_peak=(170.0, 207.0),
        sel_cum=(145.0, 175.0),
        acceleration=(95.0, 115.0),
        masking=(20.0, 45.0),
    ),
    _rule(
        group=TaxonGroup.TELEOST_NO_SWIM_BLADDER,
        label="Teleost fishes without swim bladder",
        description=(
            "Fishes without a swim bladder hear mainly through particle motion; "
            "pressure levels can look safe while acceleration limits fail."
        ),
        band_hz=(50.0, 1_500.0),
        spl_rms=(170.0, 195.0),
        spl_peak=(190.0, 220.0),
        sel_cum=(160.0, 190.0),
        acceleration=(90.0, 110.0),
        masking=(15.0, 35.0),
    ),
    _rule(
        group=TaxonGroup.BENTHIC_INVERTEBRATE,
        label="Benthic crustaceans and cephalopods",
        description=(
            "Seabed invertebrates sense particle motion and vibration at low "
            "acceleration levels, so seabed vibration is the governing pathway."
        ),
        band_hz=(20.0, 800.0),
        spl_rms=(170.0, 195.0),
        spl_peak=(185.0, 215.0),
        sel_cum=(160.0, 190.0),
        acceleration=(85.0, 105.0),
        masking=(15.0, 35.0),
    ),
    _rule(
        group=TaxonGroup.PELAGIC_LARVAE,
        label="Pelagic larval stages",
        description=(
            "Larvae use reef and coastal soundscapes for orientation, settlement, "
            "and predator avoidance; both pressure and particle motion matter."
        ),
        band_hz=(100.0, 2_000.0),
        spl_rms=(160.0, 180.0),
        spl_peak=(175.0, 200.0),
        sel_cum=(150.0, 175.0),
        acceleration=(90.0, 108.0),
        masking=(12.0, 30.0),
    ),
)


DEFAULT_RULEBOOK: AcousticRulebook = AcousticRulebook(
    version=RULEBOOK_VERSION,
    effective_date=date(2026, 1, 1),
    title="Mariphony Multi-Taxa Underwater Acoustic Impact Rulebook",
    description=(
        "Screening thresholds for acoustic pressure, particle motion and seabed "
        "vibration, and chronic communication-space masking across eight taxon "
        "groups, including a strict behavioural and sonar ceiling for Ziphiidae."
    ),
    active_space_spreading_log10_r=REFERENCE_SPREADING_LOG10_R,
    rules={rule.group: rule for rule in _RULE_LIST},
    amendment_history=(
        "2026.1 - Initial multi-taxa rulebook: pressure, particle acceleration, "
        "communication-space masking, and Ziphiidae strict ceiling.",
    ),
    references=_CORE_REFERENCES,
)
"""Default rulebook used when no explicit version is requested."""

RULEBOOKS: MappingProxyType[str, AcousticRulebook] = MappingProxyType(
    {DEFAULT_RULEBOOK.version: DEFAULT_RULEBOOK}
)
"""Registry of available rulebook versions."""


def get_rulebook(version: str) -> AcousticRulebook:
    """Return a registered rulebook by version.

    Parameters
    ----------
    version
        Rulebook version string, for example ``"2026.1"``.

    Returns
    -------
    AcousticRulebook
        The registered rulebook.

    Raises
    ------
    KeyError
        If the version is not registered.
    """
    if version not in RULEBOOKS:
        available = ", ".join(sorted(RULEBOOKS))
        msg = f"rulebook version '{version}' is not registered; available: {available}"
        raise KeyError(msg)
    return RULEBOOKS[version]


def _evaluate_metric(
    metric: str,
    measured: float | None,
    limits: ThresholdPair,
) -> MetricEvaluation:
    """Classify one measured value against a caution/fail threshold pair."""
    unit = _THRESHOLD_PAIR_UNITS[metric]
    if measured is None:
        return MetricEvaluation(
            metric=metric,
            unit=unit,
            measured=None,
            caution_limit=limits.caution,
            fail_limit=limits.fail,
            margin_to_fail=None,
            status=EvaluationStatus.NOT_ASSESSED,
        )
    if measured > limits.fail:
        status = EvaluationStatus.FAIL
    elif measured > limits.caution:
        status = EvaluationStatus.CAUTION
    else:
        status = EvaluationStatus.PASS
    return MetricEvaluation(
        metric=metric,
        unit=unit,
        measured=measured,
        caution_limit=limits.caution,
        fail_limit=limits.fail,
        margin_to_fail=limits.fail - measured,
        status=status,
    )


def _worst_status(statuses: Sequence[EvaluationStatus]) -> EvaluationStatus:
    """Return the most severe assessed status."""
    assessed = [status for status in statuses if status is not EvaluationStatus.NOT_ASSESSED]
    if not assessed:
        return EvaluationStatus.NOT_ASSESSED
    return max(assessed, key=lambda status: _SEVERITY[status])


def _evaluate_taxon(
    rule: TaxonThresholdRule,
    exposure: AcousticExposure,
    masking_loss_pct: float | None,
) -> TaxonEvaluation:
    """Evaluate one exposure against one taxon rule."""
    checks = (
        _evaluate_metric("spl_rms_db", exposure.spl_rms_db, rule.spl_rms_db),
        _evaluate_metric("spl_peak_db", exposure.spl_peak_db, rule.spl_peak_db),
        _evaluate_metric("sel_cum_db", exposure.sel_cum_db, rule.sel_cum_db),
        _evaluate_metric(
            "particle_acceleration_db",
            exposure.particle_acceleration_db,
            rule.particle_acceleration_db,
        ),
        _evaluate_metric(
            "communication_space_loss_pct",
            masking_loss_pct,
            rule.communication_space_loss_pct,
        ),
    )
    status = _worst_status([check.status for check in checks])
    ceiling = rule.behavioural_ceiling_spl_rms_db
    ceiling_exceeded = ceiling is not None and exposure.spl_rms_db >= ceiling
    if ceiling_exceeded and _SEVERITY[status] < _SEVERITY[EvaluationStatus.CAUTION]:
        status = EvaluationStatus.CAUTION
    assessed = [check for check in checks if check.margin_to_fail is not None]
    governing = min(
        assessed,
        key=lambda check: (
            -_SEVERITY[check.status],
            (
                check.margin_to_fail / max(1e-9, check.fail_limit - check.caution_limit)
                if check.margin_to_fail is not None
                else float("inf")
            ),
        ),
        default=None,
    )
    return TaxonEvaluation(
        group=rule.group,
        label=rule.label,
        status=status,
        checks=checks,
        governing_metric=governing.metric if governing is not None else None,
        governing_margin=governing.margin_to_fail if governing is not None else None,
        behavioural_ceiling_exceeded=ceiling_exceeded,
    )


def evaluate_exposure(
    exposure: AcousticExposure,
    *,
    rulebook: AcousticRulebook | None = None,
    groups: Sequence[TaxonGroup] | None = None,
    spectrum: SpectralExposureInput | None = None,
) -> RulebookEvaluation:
    """Evaluate one acoustic exposure against the multi-taxa rulebook.

    Parameters
    ----------
    exposure
        Pressure, particle acceleration, and optional band noise metrics.
    rulebook
        Rulebook to apply. Defaults to :data:`DEFAULT_RULEBOOK`.
    groups
        Optional subset of taxon groups to evaluate. Defaults to every group
        in canonical order.

    Returns
    -------
    RulebookEvaluation
        Per-group results and the overall determination.

    Raises
    ------
    ValueError
        If ``groups`` is empty or contains duplicates.
    """
    active_rulebook = DEFAULT_RULEBOOK if rulebook is None else rulebook
    if groups is None:
        selected = tuple(TaxonGroup)
    else:
        selected = tuple(groups)
        if not selected:
            raise ValueError("at least one taxon group is required")
        if len(set(selected)) != len(selected):
            raise ValueError("taxon groups must not contain duplicates")
    masking_loss = exposure.active_space_loss_pct(
        spreading_log10_r=active_rulebook.active_space_spreading_log10_r
    )
    results = tuple(
        _evaluate_taxon(active_rulebook.rule_for(group), exposure, masking_loss)
        for group in selected
    )
    overall = _worst_status([result.status for result in results])
    pass_count = sum(1 for result in results if result.status is EvaluationStatus.PASS)
    caution_count = sum(1 for result in results if result.status is EvaluationStatus.CAUTION)
    fail_count = sum(1 for result in results if result.status is EvaluationStatus.FAIL)
    unassessed: tuple[str, ...] = (
        () if masking_loss is not None else ("communication_space_loss_pct",)
    )
    weighted = evaluate_weighted_spectrum(spectrum) if spectrum is not None else ()
    return RulebookEvaluation(
        rulebook_version=active_rulebook.version,
        effective_date=active_rulebook.effective_date,
        scenario=exposure,
        overall_status=overall,
        taxon_results=results,
        pass_count=pass_count,
        caution_count=caution_count,
        fail_count=fail_count,
        failing_groups=tuple(
            result.group for result in results if result.status is EvaluationStatus.FAIL
        ),
        masking_loss_pct=masking_loss,
        unassessed_metrics=unassessed,
        weighted_assessments=weighted,
        references=active_rulebook.references,
    )
