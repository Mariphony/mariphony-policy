"""Automated EIA and marine protected area acoustic zoning report generator.

The generator combines project metadata, acoustic footprints, multi-taxa
threshold evaluations from :mod:`mariphony_policy.thresholds.rulebook`, and
optional PCoD trajectories into one structured result with two rendered
artefacts:

* a regulatory Markdown report, and
* a self-contained, print-ready HTML report with inline CSS and no
  external resources or scripts.

Templates live in ``mariphony_policy/eia/templates`` and are rendered with
Jinja2. HTML autoescaping is enabled; Markdown is escaped only where needed
for table safety.
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import UTC, date, datetime
from math import pi
from pathlib import Path
from typing import Self

from jinja2 import Environment, FileSystemLoader
from pydantic import BaseModel, ConfigDict, Field, model_validator

from mariphony_policy.thresholds.rulebook import (
    RULEBOOK_VERSION,
    EvaluationStatus,
    TaxonEvaluation,
    TaxonGroup,
    get_rulebook,
)

_TEMPLATE_DIR = Path(__file__).resolve().parent / "templates"

_MARKDOWN_ENV = Environment(
    loader=FileSystemLoader(str(_TEMPLATE_DIR)),
    autoescape=False,
    trim_blocks=True,
    lstrip_blocks=True,
    keep_trailing_newline=True,
)
_HTML_ENV = Environment(
    loader=FileSystemLoader(str(_TEMPLATE_DIR)),
    autoescape=True,
    trim_blocks=True,
    lstrip_blocks=True,
    keep_trailing_newline=True,
)

_STATUS_SEVERITY = {
    EvaluationStatus.NOT_ASSESSED: -1,
    EvaluationStatus.PASS: 0,
    EvaluationStatus.CAUTION: 1,
    EvaluationStatus.FAIL: 2,
}


class ProjectMetadata(BaseModel):
    """Project and schedule information for an EIA report.

    Attributes
    ----------
    project_id
        Short project identifier.
    project_name
        Human-readable project name.
    developer
        Developer or operator name.
    activity_type
        Activity class, for example offshore wind construction.
    country
        Country name.
    region
        Marine region or site name.
    latitude_deg, longitude_deg
        Project centre in WGS84 degrees.
    start_date
        Planned start date.
    duration_days
        Planned duration in days.
    description
        Optional project description.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    project_id: str = Field(min_length=1, max_length=64)
    project_name: str = Field(min_length=1, max_length=200)
    developer: str = Field(min_length=1, max_length=200)
    activity_type: str = Field(min_length=1, max_length=160)
    country: str = Field(min_length=1, max_length=120)
    region: str = Field(min_length=1, max_length=160)
    latitude_deg: float = Field(ge=-90.0, le=90.0)
    longitude_deg: float = Field(ge=-180.0, le=180.0)
    start_date: date
    duration_days: int = Field(ge=1, le=3_650)
    description: str = Field(default="", max_length=2_000)


class AcousticFootprint(BaseModel):
    """One acoustic source footprint inside the project area.

    Attributes
    ----------
    footprint_id
        Short footprint identifier, unique within a report.
    label
        Source label, for example "Cable-lay vessel".
    source_type
        Source class, for example "vessel" or "impact pile driver".
    latitude_deg, longitude_deg
        Footprint centre in WGS84 degrees.
    frequency_min_hz, frequency_max_hz
        Dominant frequency band in hertz.
    source_level_db
        Source level at 1 m in dB re 1 µPa.
    radius_m
        Predicted impact radius in metres.
    area_km2
        Optional insonified area in square kilometres. When omitted, the
        circular area ``pi * radius_m² / 1e6`` is used.
    duration_hours
        Total operating duration in hours.
    schedule
        Free-text schedule, for example "night-time only".
    description
        Optional description.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    footprint_id: str = Field(min_length=1, max_length=64)
    label: str = Field(min_length=1, max_length=200)
    source_type: str = Field(min_length=1, max_length=160)
    latitude_deg: float = Field(ge=-90.0, le=90.0)
    longitude_deg: float = Field(ge=-180.0, le=180.0)
    frequency_min_hz: float = Field(gt=0.0, le=500_000.0)
    frequency_max_hz: float = Field(gt=0.0, le=500_000.0)
    source_level_db: float = Field(ge=0.0, le=280.0)
    radius_m: float = Field(gt=0.0, le=1_000_000.0)
    area_km2: float | None = Field(default=None, gt=0.0, le=1_000_000.0)
    duration_hours: float = Field(gt=0.0, le=87_600.0)
    schedule: str = Field(default="as scheduled", min_length=1, max_length=200)
    description: str = Field(default="", max_length=1_000)

    @model_validator(mode="after")
    def _check_band(self) -> Self:
        """Require an ordered frequency band."""
        if self.frequency_max_hz <= self.frequency_min_hz:
            msg = "frequency_max_hz must be greater than frequency_min_hz"
            raise ValueError(msg)
        return self

    def effective_area_km2(self) -> float:
        """Return the insonified area in square kilometres.

        Returns
        -------
        float
            Supplied ``area_km2`` or the area of a circle with ``radius_m``.
        """
        if self.area_km2 is not None:
            return self.area_km2
        return pi * self.radius_m**2 / 1_000_000.0


class ProtectedArea(BaseModel):
    """Marine protected area context and acoustic zoning for the report.

    Attributes
    ----------
    name
        Protected area name.
    designation
        Legal designation, for example "Marine Protected Area".
    acoustic_zone
        Acoustic zoning assignment for the project area.
    restrictions
        Management restrictions that apply inside the zone.
    """

    model_config = ConfigDict(extra="forbid")

    name: str = Field(min_length=1, max_length=200)
    designation: str = Field(min_length=1, max_length=160)
    acoustic_zone: str = Field(min_length=1, max_length=200)
    restrictions: tuple[str, ...] = ()


class PcodTrajectory(BaseModel):
    """Population Consequences of Disturbance trajectory for one scenario.

    Attributes
    ----------
    scenario_label
        Label of the scenario trajectory.
    years
        Strictly increasing calendar years.
    baseline_population
        Population without the project in each year.
    scenario_population
        Population with the project in each year.
    population_unit
        Unit of the population values, default ``"animals"``.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    scenario_label: str = Field(default="Project scenario", min_length=1, max_length=160)
    years: list[int] = Field(min_length=2, max_length=100)
    baseline_population: list[float] = Field(min_length=2, max_length=100)
    scenario_population: list[float] = Field(min_length=2, max_length=100)
    population_unit: str = Field(default="animals", min_length=1, max_length=40)

    @model_validator(mode="after")
    def _check_series(self) -> Self:
        """Require aligned, increasing years and non-negative populations."""
        if not (len(self.years) == len(self.baseline_population) == len(self.scenario_population)):
            msg = "years, baseline_population, and scenario_population must have equal length"
            raise ValueError(msg)
        if any(
            later <= earlier for earlier, later in zip(self.years, self.years[1:], strict=False)
        ):
            msg = "years must be strictly increasing"
            raise ValueError(msg)
        for label, values in (
            ("baseline_population", self.baseline_population),
            ("scenario_population", self.scenario_population),
        ):
            if any(value < 0.0 for value in values):
                msg = f"{label} must not contain negative values"
                raise ValueError(msg)
        return self

    def _change_pct(self, values: Sequence[float]) -> float | None:
        """Return percent change from first to last value, or None for a zero start."""
        if values[0] <= 0.0:
            return None
        return (values[-1] - values[0]) / values[0] * 100.0

    def scenario_change_pct(self) -> float | None:
        """Return percent population change in the project scenario.

        Returns
        -------
        float or None
            Percent change from the first to the last year, or ``None`` when
            the first value is zero.
        """
        return self._change_pct(self.scenario_population)

    def baseline_change_pct(self) -> float | None:
        """Return percent population change in the baseline.

        Returns
        -------
        float or None
            Percent change from the first to the last year, or ``None`` when
            the first value is zero.
        """
        return self._change_pct(self.baseline_population)

    def avoided_loss(self) -> float:
        """Return the final-year population difference between baseline and scenario.

        Returns
        -------
        float
            ``baseline_population[-1] - scenario_population[-1]`` in the
            population unit.
        """
        return self.baseline_population[-1] - self.scenario_population[-1]


class EiaRequest(BaseModel):
    """Inputs for an EIA and acoustic zoning report.

    Attributes
    ----------
    project
        Project metadata and schedule.
    footprints
        Acoustic footprints, at least one.
    evaluations
        Multi-taxa threshold evaluations, at least one per taxon group.
    pcod
        Optional PCoD trajectory.
    protected_area
        Optional marine protected area zoning context.
    rulebook_version
        Version of the rulebook used for the evaluations.
    """

    model_config = ConfigDict(extra="forbid")

    project: ProjectMetadata
    footprints: list[AcousticFootprint] = Field(min_length=1, max_length=50)
    evaluations: list[TaxonEvaluation] = Field(min_length=1, max_length=32)
    pcod: PcodTrajectory | None = None
    protected_area: ProtectedArea | None = None
    rulebook_version: str = RULEBOOK_VERSION

    @model_validator(mode="after")
    def _check_unique_ids(self) -> Self:
        """Reject duplicate footprint identifiers and taxon groups."""
        footprint_ids = [footprint.footprint_id for footprint in self.footprints]
        if len(set(footprint_ids)) != len(footprint_ids):
            msg = "footprints must not contain duplicate footprint_id values"
            raise ValueError(msg)
        groups = [evaluation.group for evaluation in self.evaluations]
        if len(set(groups)) != len(groups):
            msg = "evaluations must not contain duplicate taxon groups"
            raise ValueError(msg)
        return self


class EiaReport(BaseModel):
    """Structured EIA result with Markdown and HTML renderings.

    Attributes
    ----------
    report_id
        Deterministic report identifier.
    generated_at
        UTC generation time.
    rulebook_version
        Rulebook version applied to the evaluations.
    determination
        Worst status across all evaluations.
    pass_count, caution_count, fail_count
        Number of evaluations in each PASS or worse status.
    recommendations
        Actionable conditions derived from the evaluation margins.
    project
        Project metadata.
    footprints
        Acoustic footprints in request order.
    evaluations
        Multi-taxa evaluations in request order.
    pcod
        Optional PCoD trajectory.
    protected_area
        Optional marine protected area context.
    markdown
        Rendered regulatory Markdown report.
    html
        Self-contained, print-ready HTML report.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    report_id: str
    generated_at: datetime
    rulebook_version: str
    determination: EvaluationStatus
    pass_count: int
    caution_count: int
    fail_count: int
    recommendations: tuple[str, ...]
    project: ProjectMetadata
    footprints: tuple[AcousticFootprint, ...]
    evaluations: tuple[TaxonEvaluation, ...]
    pcod: PcodTrajectory | None
    protected_area: ProtectedArea | None
    markdown: str
    html: str


def _worst_status(statuses: Sequence[EvaluationStatus]) -> EvaluationStatus:
    """Return the most severe status across a sequence."""
    return max(statuses, key=lambda status: _STATUS_SEVERITY[status])


def _recommendations(evaluations: Sequence[TaxonEvaluation]) -> tuple[str, ...]:
    """Derive actionable conditions from evaluated taxon margins."""
    recommendations: list[str] = []
    for evaluation in evaluations:
        if evaluation.behavioural_ceiling_exceeded:
            recommendations.append(
                f"{evaluation.label}: keep received SPL rms below the strict behavioural "
                "ceiling of 120 dB re 1 µPa and avoid sonar exposure inside the detection zone."
            )
        if evaluation.status is EvaluationStatus.PASS:
            continue
        relevant = [
            check
            for check in evaluation.checks
            if check.status is evaluation.status and check.margin_to_fail is not None
        ]
        if not relevant:
            continue
        check = min(
            relevant,
            key=lambda item: (
                item.margin_to_fail if item.margin_to_fail is not None else float("inf")
            ),
        )
        margin = check.margin_to_fail if check.margin_to_fail is not None else 0.0
        if evaluation.status is EvaluationStatus.FAIL:
            recommendations.append(
                f"{evaluation.label}: reduce {check.metric} by at least {abs(margin):.1f} "
                f"{check.unit} to meet the fail limit of {check.fail_limit:g} {check.unit}."
            )
        else:
            measured = check.measured if check.measured is not None else 0.0
            caution_margin = check.caution_limit - measured
            recommendations.append(
                f"{evaluation.label}: hold {check.metric} at or below the caution limit of "
                f"{check.caution_limit:g} {check.unit}; the current margin to that limit is "
                f"{caution_margin:.1f} {check.unit}."
            )
    if recommendations:
        return tuple(recommendations)
    return (
        "No threshold exceedance in this screening. Maintain acoustic monitoring and report "
        "cetacean detections to the regulator within 24 hours.",
    )


def _format_generated_at(moment: datetime) -> str:
    """Format a UTC timestamp for report headers."""
    return moment.strftime("%Y-%m-%d %H:%M UTC")


def generate_eia_report(request: EiaRequest) -> EiaReport:
    """Generate a structured EIA report with Markdown and HTML renderings.

    Parameters
    ----------
    request
        Project metadata, footprints, evaluations, and optional PCoD and
        protected area context.

    Returns
    -------
    EiaReport
        Structured report with rendered Markdown and HTML documents.

    Raises
    ------
    KeyError
        If ``rulebook_version`` is not registered.
    """
    rulebook = get_rulebook(request.rulebook_version)
    generated_at = datetime.now(UTC)
    report_id = f"EIA-{request.project.project_id}-{generated_at:%Y%m%d}"
    determination = _worst_status([evaluation.status for evaluation in request.evaluations])
    pass_count = sum(
        1 for evaluation in request.evaluations if evaluation.status is EvaluationStatus.PASS
    )
    caution_count = sum(
        1 for evaluation in request.evaluations if evaluation.status is EvaluationStatus.CAUTION
    )
    fail_count = sum(
        1 for evaluation in request.evaluations if evaluation.status is EvaluationStatus.FAIL
    )
    recommendations = _recommendations(request.evaluations)
    total_area_km2 = sum(footprint.effective_area_km2() for footprint in request.footprints)
    max_radius_m = max(footprint.radius_m for footprint in request.footprints)
    context: dict[str, object] = {
        "report_id": report_id,
        "generated_at_iso": generated_at.isoformat(),
        "generated_at_human": _format_generated_at(generated_at),
        "rulebook_version": rulebook.version,
        "project": request.project,
        "footprints": request.footprints,
        "evaluations": request.evaluations,
        "pcod": request.pcod,
        "protected_area": request.protected_area,
        "determination": determination,
        "pass_count": pass_count,
        "caution_count": caution_count,
        "fail_count": fail_count,
        "recommendations": recommendations,
        "references": rulebook.references,
        "total_area_km2": total_area_km2,
        "max_radius_m": max_radius_m,
        "failing_labels": [
            evaluation.label
            for evaluation in request.evaluations
            if evaluation.status is EvaluationStatus.FAIL
        ],
        "caution_labels": [
            evaluation.label
            for evaluation in request.evaluations
            if evaluation.status is EvaluationStatus.CAUTION
        ],
        "unassessed_metrics": sorted(
            {
                check.metric
                for evaluation in request.evaluations
                for check in evaluation.checks
                if check.status is EvaluationStatus.NOT_ASSESSED
            }
        ),
        "group_order": [group.value for group in TaxonGroup],
    }
    markdown = _MARKDOWN_ENV.get_template("eia_report.md.j2").render(**context)
    html = _HTML_ENV.get_template("eia_report.html.j2").render(**context)
    return EiaReport(
        report_id=report_id,
        generated_at=generated_at,
        rulebook_version=rulebook.version,
        determination=determination,
        pass_count=pass_count,
        caution_count=caution_count,
        fail_count=fail_count,
        recommendations=recommendations,
        project=request.project,
        footprints=tuple(request.footprints),
        evaluations=tuple(request.evaluations),
        pcod=request.pcod,
        protected_area=request.protected_area,
        markdown=markdown,
        html=html,
    )
