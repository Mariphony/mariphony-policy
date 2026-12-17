"""HTTP API for the Mariphony Policy service on port 8004."""

from __future__ import annotations

import os

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, ConfigDict, Field

from mariphony_policy.eia import EiaReport, EiaRequest, generate_eia_report
from mariphony_policy.maritime.routing import (
    LocalizationCorridorRequest,
    LocalizationCorridorResult,
    RoutingRequest,
    RoutingResult,
    plan_corridor_from_localization,
    plan_slowdown_corridor,
)
from mariphony_policy.restoration import (
    BaciRequest,
    BaciTrackingResult,
    EnrichmentPlan,
    EnrichmentRequest,
    plan_enrichment,
    track_baci,
)
from mariphony_policy.thresholds import (
    RULEBOOK_VERSION,
    AcousticExposure,
    RulebookEvaluation,
    SpectralExposureInput,
    TaxonGroup,
    evaluate_exposure,
    get_rulebook,
)


class APIModel(BaseModel):
    """Shared API-model configuration."""

    model_config = ConfigDict(extra="forbid")


class HealthResponse(APIModel):
    """Service status.

    Attributes
    ----------
    status
        Liveness marker.
    service
        Service name.
    rulebook_version
        Default rulebook version served by this process.
    """

    status: str
    service: str
    rulebook_version: str


class ThresholdEvaluationRequest(APIModel):
    """Exposure and rulebook selection for a screening evaluation.

    Attributes
    ----------
    exposure
        Acoustic exposure metrics.
    rulebook_version
        Registered rulebook version to apply.
    taxon_groups
        Optional subset of taxon groups. Defaults to all groups.
    """

    exposure: AcousticExposure
    rulebook_version: str = Field(default=RULEBOOK_VERSION, min_length=1, max_length=32)
    taxon_groups: list[TaxonGroup] | None = Field(default=None, min_length=1, max_length=8)
    spectrum: SpectralExposureInput | None = None


class RestorationPlanAndTrackRequest(APIModel):
    """Enrichment plan request with optional BACI monitoring data.

    Attributes
    ----------
    plan
        Reef acoustic enrichment plan parameters.
    monitoring
        Optional repeated BACI monitoring periods.
    """

    plan: EnrichmentRequest
    monitoring: BaciRequest | None = None


class RestorationPlanAndTrackResponse(APIModel):
    """Calibrated enrichment plan and optional BACI tracking summary.

    Attributes
    ----------
    plan
        Speaker placement, gain, near-field, and coverage results.
    tracking
        BACI tracking summary, or ``None`` when no monitoring data were
        supplied.
    """

    plan: EnrichmentPlan
    tracking: BaciTrackingResult | None


def _cors_origins() -> list[str]:
    """Read allowed CORS origins from ``MARIPHONY_CORS_ORIGINS``."""
    return [
        origin.strip()
        for origin in os.environ.get(
            "MARIPHONY_CORS_ORIGINS",
            "http://localhost:5173,http://127.0.0.1:5173",
        ).split(",")
        if origin.strip()
    ]


def create_app() -> FastAPI:
    """Create the Mariphony Policy FastAPI application.

    Returns
    -------
    FastAPI
        Application with health, thresholds, maritime, EIA, and restoration
        endpoints.
    """
    application = FastAPI(
        title="Mariphony Policy API",
        description=(
            "Conservation and regulatory engineering: multi-taxa acoustic rulebook, "
            "whale-safe routing, EIA reporting, and reef acoustic restoration."
        ),
        version="0.2.0",
    )
    application.add_middleware(
        CORSMiddleware,
        allow_origins=_cors_origins(),
        allow_credentials=False,
        allow_methods=["GET", "POST"],
        allow_headers=["Content-Type"],
    )

    @application.get("/health", response_model=HealthResponse, tags=["service"])
    def health() -> HealthResponse:
        """Report that the API process is responsive."""
        return HealthResponse(
            status="ok",
            service="mariphony-policy",
            rulebook_version=RULEBOOK_VERSION,
        )

    @application.post(
        "/v1/thresholds/evaluate",
        response_model=RulebookEvaluation,
        tags=["thresholds"],
    )
    def evaluate_thresholds(payload: ThresholdEvaluationRequest) -> RulebookEvaluation:
        """Evaluate an exposure against the multi-taxa rulebook."""
        try:
            rulebook = get_rulebook(payload.rulebook_version)
            return evaluate_exposure(
                payload.exposure,
                rulebook=rulebook,
                groups=payload.taxon_groups,
                spectrum=payload.spectrum,
            )
        except (KeyError, ValueError) as error:
            raise HTTPException(
                status_code=422,
                detail=str(error),
            ) from error

    @application.post(
        "/v1/maritime/slowdown-corridor",
        response_model=RoutingResult,
        tags=["maritime"],
    )
    def slowdown_corridor(payload: RoutingRequest) -> RoutingResult:
        """Build dynamic slow-down zones and an MEPC compliance score."""
        return plan_slowdown_corridor(payload)

    @application.post(
        "/v1/maritime/corridor-from-localization",
        response_model=LocalizationCorridorResult,
        tags=["maritime"],
    )
    def corridor_from_localization(
        payload: LocalizationCorridorRequest,
    ) -> LocalizationCorridorResult:
        """Build an uncertainty-padded slowdown corridor from a localized whale."""
        try:
            return plan_corridor_from_localization(payload)
        except ValueError as error:
            raise HTTPException(status_code=422, detail=str(error)) from error

    @application.post(
        "/v1/eia/generate",
        response_model=EiaReport,
        tags=["eia"],
    )
    def generate_eia(payload: EiaRequest) -> EiaReport:
        """Render a structured EIA report with Markdown and HTML output."""
        try:
            return generate_eia_report(payload)
        except KeyError as error:
            raise HTTPException(
                status_code=422,
                detail=str(error),
            ) from error

    @application.post(
        "/v1/restoration/plan-and-track",
        response_model=RestorationPlanAndTrackResponse,
        tags=["restoration"],
    )
    def plan_and_track(payload: RestorationPlanAndTrackRequest) -> RestorationPlanAndTrackResponse:
        """Calibrate a reef playback plan and evaluate optional BACI data."""
        plan = plan_enrichment(payload.plan)
        tracking = track_baci(payload.monitoring) if payload.monitoring is not None else None
        return RestorationPlanAndTrackResponse(plan=plan, tracking=tracking)

    return application


app = create_app()
