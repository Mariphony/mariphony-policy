"""Tests for closed-loop localized whale -> uncertainty-padded slowdown corridor."""

from __future__ import annotations

import math

from api.main import app
from fastapi.testclient import TestClient

from mariphony_policy.maritime.routing import (
    BearingObservation,
    LocalizationCorridorRequest,
    plan_corridor_from_localization,
)


def test_corridor_uncertainty_padding_increases_radius() -> None:
    """Increasing localization sigma_xy_m pads corridor radius by 2 * sigma_xy."""
    base_req = LocalizationCorridorRequest(
        anchor_latitude_deg=44.0,
        anchor_longitude_deg=-63.0,
        localized_enu_xyz_m=(400.0, 300.0, -150.0),
        sigma_xy_m=0.0,
    )
    padded_req = LocalizationCorridorRequest(
        anchor_latitude_deg=44.0,
        anchor_longitude_deg=-63.0,
        localized_enu_xyz_m=(400.0, 300.0, -150.0),
        sigma_xy_m=250.0,
        padding_sigma_multiplier=2.0,
    )
    r0 = plan_corridor_from_localization(base_req)
    r1 = plan_corridor_from_localization(padded_req)

    assert abs(r1.padded_radius_m - (r0.base_radius_m + 500.0)) < 1e-6
    assert r1.whale_latitude_deg > 44.0
    assert r1.whale_longitude_deg > -63.0
    assert r1.source_level_reduction_db > 0.0
    assert len(r1.corridor_geojson.features) == 1


def test_corridor_from_vector_bearings_api() -> None:
    """POST /v1/maritime/corridor-from-localization triangulates 2+ bearings."""
    client = TestClient(app)
    true_x, true_y = 300.0, 400.0
    sensors = [(0.0, 0.0), (600.0, 0.0)]
    bearings = [
        {
            "sensor_x_m": sx,
            "sensor_y_m": sy,
            "azimuth_deg": math.degrees(math.atan2(true_x - sx, true_y - sy)) % 360.0,
        }
        for sx, sy in sensors
    ]
    resp = client.post(
        "/v1/maritime/corridor-from-localization",
        json={
            "anchor_latitude_deg": 48.5,
            "anchor_longitude_deg": -123.5,
            "bearings": bearings,
            "bearing_sigma_deg": 2.0,
        },
    )
    assert resp.status_code == 200
    body = resp.json()
    assert body["uncertainty_padding_m"] > 0.0
    assert body["padded_radius_m"] > body["base_radius_m"]
    assert len(body["corridor_geojson"]["features"]) == 1
    assert isinstance(BearingObservation(**bearings[0]), BearingObservation)
