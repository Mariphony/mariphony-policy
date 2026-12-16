"""Unit and API tests for NMFS 2024 v3.0 & Southall 2019 auditory weighting."""

from __future__ import annotations

import asyncio

import httpx
import numpy as np
import pytest
from api.main import create_app

from mariphony_policy.thresholds import (
    AcousticExposure,
    GuidanceStandard,
    HearingGroup,
    SourceImpulsivity,
    SpectralExposureInput,
    auditory_weighting_db,
    compute_weighted_sel_24h_db,
    evaluate_exposure,
    evaluate_weighted_spectrum,
)


def test_auditory_weighting_curves_peak_near_zero_db_across_standards() -> None:
    freqs = np.geomspace(10.0, 250_000.0, 1000)
    for std in GuidanceStandard:
        for grp in HearingGroup:
            w = auditory_weighting_db(freqs, grp, std)
            peak_db = float(np.max(w))
            # Gain constant C normalizes passband peak to ~0 dB (within +/- 0.5 dB)
            assert -0.5 <= peak_db <= 0.5
            # Weighting rolls off steeply at ultrasonic/infrasonic extremes
            assert float(w[0]) < -5.0 or float(w[-1]) < -5.0


def test_lf_vs_vhf_weighting_frequency_selectivity() -> None:
    # At 100 Hz, LF cetaceans are far more sensitive than VHF porpoises
    w_lf_100 = float(auditory_weighting_db(100.0, HearingGroup.LF, GuidanceStandard.NMFS_2024_V3))
    w_vhf_100 = float(auditory_weighting_db(100.0, HearingGroup.VHF, GuidanceStandard.NMFS_2024_V3))
    assert w_lf_100 > w_vhf_100 + 30.0

    # At 100 kHz, VHF porpoises are far more sensitive than LF baleen whales
    w_lf_100k = float(
        auditory_weighting_db(100_000.0, HearingGroup.LF, GuidanceStandard.NMFS_2024_V3)
    )
    w_vhf_100k = float(
        auditory_weighting_db(100_000.0, HearingGroup.VHF, GuidanceStandard.NMFS_2024_V3)
    )
    assert w_vhf_100k > w_lf_100k + 40.0


def test_weighted_sel_24h_and_peak_impulsive_evaluation() -> None:
    freqs = [100.0, 500.0, 2000.0, 10_000.0, 50_000.0]
    levels = [125.0, 128.0, 124.0, 120.0, 115.0]
    sel_lf = compute_weighted_sel_24h_db(
        freqs, levels, HearingGroup.LF, duration_s=3600.0, standard=GuidanceStandard.NMFS_2024_V3
    )
    assert 150.0 < sel_lf < 190.0

    spec = SpectralExposureInput(
        frequencies_hz=freqs,
        band_levels_db=levels,
        duration_s=86_400.0,
        unweighted_peak_db=225.0,
        impulsivity=SourceImpulsivity.IMPULSIVE,
    )
    assessments = evaluate_weighted_spectrum(spec)
    # 5 hearing groups x 2 standards = 10 assessments
    assert len(assessments) == 10
    lf_nmfs = next(
        a
        for a in assessments
        if a.standard is GuidanceStandard.NMFS_2024_V3 and a.hearing_group is HearingGroup.LF
    )
    # Peak 225 dB exceeds NMFS 2024 LF impulsive injury peak limit (222 dB) -> FAIL
    assert lf_nmfs.peak_margin_to_injury_db == pytest.approx(-3.0)
    assert lf_nmfs.status == "FAIL"


def test_thresholds_api_accepts_spectrum_and_returns_weighted_margins() -> None:
    app = create_app()
    payload = {
        "exposure": {
            "scenario_id": "nmfs-v3-spectrum-check",
            "spl_rms_db": 122.0,
            "spl_peak_db": 140.0,
            "sel_cum_db": 170.0,
            "particle_acceleration_db": 95.0,
        },
        "spectrum": {
            "frequencies_hz": [63.0, 125.0, 250.0, 1000.0, 4000.0],
            "band_levels_db": [116.0, 118.0, 115.0, 110.0, 102.0],
            "duration_s": 86400.0,
            "impulsivity": "non_impulsive",
        },
    }

    async def send() -> httpx.Response:
        transport = httpx.ASGITransport(app=app)
        async with httpx.AsyncClient(transport=transport, base_url="http://testserver") as client:
            return await client.post("/v1/thresholds/evaluate", json=payload)

    resp = asyncio.run(send())
    assert resp.status_code == 200, resp.text
    body = resp.json()
    assert len(body["weighted_assessments"]) == 10
    standards = {item["standard"] for item in body["weighted_assessments"]}
    assert standards == {"nmfs_2024_v3", "southall_2019"}

    # Direct Python evaluate_exposure with spectrum returns identical assessment count
    direct = evaluate_exposure(
        AcousticExposure(
            scenario_id="direct",
            spl_rms_db=122.0,
            spl_peak_db=140.0,
            sel_cum_db=170.0,
            particle_acceleration_db=95.0,
        ),
        spectrum=SpectralExposureInput(
            frequencies_hz=[63.0, 125.0, 250.0, 1000.0, 4000.0],
            band_levels_db=[116.0, 118.0, 115.0, 110.0, 102.0],
        ),
    )
    assert len(direct.weighted_assessments) == 10
