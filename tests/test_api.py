"""API tests for the Mariphony Policy service."""

from __future__ import annotations

import asyncio

import httpx
import pytest
from api.main import create_app
from fastapi import FastAPI
from mariphony_spec import AcousticAnnotation

from mariphony_policy.eia import AcousticFootprint, PcodTrajectory, ProjectMetadata, ProtectedArea
from mariphony_policy.thresholds import AcousticExposure, evaluate_exposure

_REQUIRED_PATHS = {
    "/health",
    "/v1/thresholds/evaluate",
    "/v1/maritime/slowdown-corridor",
    "/v1/eia/generate",
    "/v1/restoration/plan-and-track",
}


def _request(
    application: FastAPI,
    method: str,
    path: str,
    *,
    payload: dict[str, object] | None = None,
    headers: dict[str, str] | None = None,
) -> httpx.Response:
    """Issue a request through ASGI without Starlette's deprecated TestClient."""

    async def send() -> httpx.Response:
        transport = httpx.ASGITransport(app=application)
        async with httpx.AsyncClient(transport=transport, base_url="http://testserver") as client:
            return await client.request(method, path, json=payload, headers=headers)

    return asyncio.run(send())


def _exposure_payload() -> dict[str, object]:
    return {
        "scenario_id": "api-particle-motion",
        "spl_rms_db": 105.0,
        "spl_peak_db": 110.0,
        "sel_cum_db": 105.0,
        "particle_acceleration_db": 118.0,
    }


def _annotation_payload(annotation: AcousticAnnotation) -> dict[str, object]:
    payload: dict[str, object] = annotation.model_dump(mode="json")
    return payload


def _strong_period_payload(label: str = "6 months") -> dict[str, object]:
    return {
        "period_label": label,
        "control_before": [10.1, 10.3, 9.9, 10.2],
        "control_after": [10.4, 10.2, 10.6, 10.3],
        "impact_before": [10.0, 10.2, 9.8, 10.1],
        "impact_after": [15.1, 15.4, 14.9, 15.2],
    }


def _eia_payload(
    evaluations: list[dict[str, object]],
    project: ProjectMetadata,
    footprints: list[AcousticFootprint],
    pcod: PcodTrajectory,
    protected_area: ProtectedArea,
    *,
    rulebook_version: str = "2026.1",
) -> dict[str, object]:
    return {
        "project": project.model_dump(mode="json"),
        "footprints": [footprint.model_dump(mode="json") for footprint in footprints],
        "evaluations": evaluations,
        "pcod": pcod.model_dump(mode="json"),
        "protected_area": protected_area.model_dump(mode="json"),
        "rulebook_version": rulebook_version,
    }


def test_health_and_openapi_routes() -> None:
    application = create_app()
    health = _request(application, "GET", "/health")
    assert health.status_code == 200
    assert health.json() == {
        "status": "ok",
        "service": "mariphony-policy",
        "rulebook_version": "2026.1",
    }
    schema = _request(application, "GET", "/openapi.json")
    assert schema.status_code == 200
    assert set(schema.json()["paths"]) >= _REQUIRED_PATHS


def test_thresholds_endpoint_evaluates_and_rejects_bad_input() -> None:
    application = create_app()
    response = _request(
        application,
        "POST",
        "/v1/thresholds/evaluate",
        payload={"exposure": _exposure_payload()},
    )
    assert response.status_code == 200, response.text
    result = response.json()
    assert result["overall_status"] == "FAIL"
    assert result["rulebook_version"] == "2026.1"
    assert len(result["taxon_results"]) == 8
    assert set(result["failing_groups"]) == {
        "teleost_swim_bladder",
        "teleost_no_swim_bladder",
        "benthic_invertebrate",
        "pelagic_larvae",
    }
    assert result["unassessed_metrics"] == ["communication_space_loss_pct"]

    unknown_version = _request(
        application,
        "POST",
        "/v1/thresholds/evaluate",
        payload={"exposure": _exposure_payload(), "rulebook_version": "1999.0"},
    )
    assert unknown_version.status_code == 422
    assert "not registered" in unknown_version.json()["detail"]

    duplicate_groups = _request(
        application,
        "POST",
        "/v1/thresholds/evaluate",
        payload={
            "exposure": _exposure_payload(),
            "taxon_groups": ["ziphiidae", "ziphiidae"],
        },
    )
    assert duplicate_groups.status_code == 422

    missing_field = _request(
        application,
        "POST",
        "/v1/thresholds/evaluate",
        payload={"exposure": {"spl_rms_db": 110.0}},
    )
    assert missing_field.status_code == 422


def test_maritime_endpoint_builds_slowdown_geojson_and_score(
    baleen_annotation: AcousticAnnotation,
    beaked_annotation: AcousticAnnotation,
) -> None:
    application = create_app()
    payload: dict[str, object] = {
        "detections": [
            {
                "annotation": _annotation_payload(baleen_annotation),
                "latitude_deg": 44.1,
                "longitude_deg": -63.2,
                "reported_at": "2026-06-01T12:00:00Z",
            },
            {
                "annotation": _annotation_payload(beaked_annotation),
                "latitude_deg": 44.4,
                "longitude_deg": -62.8,
            },
        ],
        "vessel": {
            "vessel_id": "MV-API",
            "reference_speed_kn": 14.0,
            "planned_speed_kn": 10.0,
        },
    }
    response = _request(application, "POST", "/v1/maritime/slowdown-corridor", payload=payload)
    assert response.status_code == 200, response.text
    result = response.json()
    assert result["vessel_id"] == "MV-API"
    assert len(result["zones"]) == 2
    assert [zone["recommended_speed_limit_kn"] for zone in result["zones"]] == [10.0, 8.0]
    assert result["zone_geojson"]["type"] == "FeatureCollection"
    assert len(result["zone_geojson"]["features"]) == 2
    ring = result["zone_geojson"]["features"][0]["geometry"]["coordinates"][0]
    assert ring[0] == ring[-1]
    assert result["binding_speed_limit_kn"] == 8.0
    assert result["evaluated_speed_kn"] == 10.0
    assert result["mepc_score"]["rating"] == "COMPLIANT"
    assert 0.0 <= result["mepc_score"]["score"] <= 100.0
    assert result["propagation"]["radius_m"] > 0.0

    bad_code = dict(payload)
    bad_code["detections"] = [
        {
            "annotation": {
                **_annotation_payload(baleen_annotation),
                "taxon_id": "GEO.OCEAN.WAVES",
            },
            "latitude_deg": 44.1,
            "longitude_deg": -63.2,
        }
    ]
    rejected = _request(application, "POST", "/v1/maritime/slowdown-corridor", payload=bad_code)
    assert rejected.status_code == 422


def test_eia_endpoint_returns_structured_and_rendered_reports(
    sample_project: ProjectMetadata,
    sample_footprints: list[AcousticFootprint],
    sample_pcod: PcodTrajectory,
    sample_protected_area: ProtectedArea,
) -> None:
    application = create_app()
    threshold_response = _request(
        application,
        "POST",
        "/v1/thresholds/evaluate",
        payload={"exposure": _exposure_payload()},
    )
    evaluations = threshold_response.json()["taxon_results"]
    payload = _eia_payload(
        evaluations,
        sample_project,
        sample_footprints,
        sample_pcod,
        sample_protected_area,
    )
    response = _request(application, "POST", "/v1/eia/generate", payload=payload)
    assert response.status_code == 200, response.text
    report = response.json()
    assert report["determination"] == "FAIL"
    assert report["rulebook_version"] == "2026.1"
    assert report["project"]["project_id"] == "NS-OWF-07"
    assert len(report["footprints"]) == 2
    assert len(report["evaluations"]) == 8
    assert report["pass_count"] == 4
    assert report["fail_count"] == 4
    assert len(report["recommendations"]) == 4
    assert report["pcod"]["years"][-1] == 2046
    assert report["protected_area"]["name"] == "Gully Marine Protected Area"
    assert report["markdown"].startswith("# Environmental Impact Assessment")
    assert "Scotian Shelf Offshore Wind Phase 1" in report["markdown"]
    assert report["html"].startswith("<!DOCTYPE html>")
    assert "@media print" in report["html"]
    assert "<script" not in report["html"].lower()

    bad_version = _request(
        application,
        "POST",
        "/v1/eia/generate",
        payload=_eia_payload(
            evaluations,
            sample_project,
            sample_footprints,
            sample_pcod,
            sample_protected_area,
            rulebook_version="1999.0",
        ),
    )
    assert bad_version.status_code == 422
    assert "not registered" in bad_version.json()["detail"]

    empty_footprints = dict(payload)
    empty_footprints["footprints"] = []
    rejected = _request(application, "POST", "/v1/eia/generate", payload=empty_footprints)
    assert rejected.status_code == 422


def test_restoration_endpoint_plans_and_tracks(
    sample_project: ProjectMetadata,
    sample_footprints: list[AcousticFootprint],
    sample_pcod: PcodTrajectory,
    sample_protected_area: ProtectedArea,
) -> None:
    application = create_app()
    payload: dict[str, object] = {
        "plan": {
            "site": {"latitude_deg": 44.6, "longitude_deg": -63.5},
        },
        "monitoring": {
            "metric": "larval_settlement_per_m2",
            "unit": "settlers/m²",
            "periods": [
                _strong_period_payload("6 months"),
                _strong_period_payload("12 months"),
            ],
        },
    }
    response = _request(
        application,
        "POST",
        "/v1/restoration/plan-and-track",
        payload=payload,
    )
    assert response.status_code == 200, response.text
    result = response.json()
    plan = result["plan"]
    assert plan["ready_for_deployment"] is True
    assert plan["feasible"] is True
    assert len(plan["speakers"]) == 3
    assert plan["near_field"]["compliant"] is True
    assert plan["coverage"]["spread_db"] <= 10.0
    tracking = result["tracking"]
    assert tracking["sustained_recovery"] is True
    assert tracking["positive_period_count"] == 2
    assert tracking["periods"][0]["p_value"] < 0.05

    tracking_only = _request(
        application,
        "POST",
        "/v1/restoration/plan-and-track",
        payload={"plan": {"site": {"latitude_deg": 44.6, "longitude_deg": -63.5}}},
    )
    assert tracking_only.status_code == 200
    assert tracking_only.json()["tracking"] is None

    bad_band = _request(
        application,
        "POST",
        "/v1/restoration/plan-and-track",
        payload={
            "plan": {
                "site": {"latitude_deg": 44.6, "longitude_deg": -63.5},
                "target_band_low_hz": 50.0,
            }
        },
    )
    assert bad_band.status_code == 422

    eia_again = _eia_payload(
        [
            evaluation.model_dump(mode="json")
            for evaluation in evaluate_exposure(
                AcousticExposure(
                    spl_rms_db=110.0,
                    spl_peak_db=115.0,
                    sel_cum_db=110.0,
                    particle_acceleration_db=70.0,
                )
            ).taxon_results
        ],
        sample_project,
        sample_footprints,
        sample_pcod,
        sample_protected_area,
    )
    evaluation_roundtrip = _request(application, "POST", "/v1/eia/generate", payload=eia_again)
    assert evaluation_roundtrip.status_code == 200
    assert evaluation_roundtrip.json()["determination"] == "PASS"


def test_cors_origins_are_environment_configurable(monkeypatch: pytest.MonkeyPatch) -> None:
    default_app = create_app()
    allowed = _request(
        default_app,
        "OPTIONS",
        "/v1/thresholds/evaluate",
        headers={
            "Origin": "http://localhost:5173",
            "Access-Control-Request-Method": "POST",
        },
    )
    assert allowed.status_code == 200
    assert allowed.headers["access-control-allow-origin"] == "http://localhost:5173"

    monkeypatch.setenv(
        "MARIPHONY_CORS_ORIGINS", "https://studio.example.org, https://ops.example.org"
    )
    configured_app = create_app()
    configured = _request(
        configured_app,
        "OPTIONS",
        "/v1/thresholds/evaluate",
        headers={
            "Origin": "https://studio.example.org",
            "Access-Control-Request-Method": "POST",
        },
    )
    assert configured.status_code == 200
    assert configured.headers["access-control-allow-origin"] == "https://studio.example.org"
    rejected = _request(
        configured_app,
        "OPTIONS",
        "/v1/thresholds/evaluate",
        headers={
            "Origin": "http://localhost:5173",
            "Access-Control-Request-Method": "POST",
        },
    )
    assert "access-control-allow-origin" not in rejected.headers
