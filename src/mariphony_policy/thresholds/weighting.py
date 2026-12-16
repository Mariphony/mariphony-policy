"""Auditory frequency-weighting functions and SEL_24h / L_p,0-pk criteria.

Implements exact mathematical auditory frequency-weighting functions ``W_aud(f)``
and exposure thresholds aligned with ISO 18405:2017 for both:

* **NOAA / NMFS (2024) Technical Guidance Version 3.0** (NOAA Technical
  Memorandum NMFS-OPR-71): Low-Frequency (``LF``), High-Frequency (``HF``),
  Very High-Frequency (``VHF``), Phocid Pinnipeds in Water (``PCW``), and
  Otariid Pinnipeds in Water (``OCW``) Auditory Injury (``AUD INJ``) and
  Temporary Threshold Shift (``TTS``) criteria.
* **Southall et al. (2019)** (*Aquatic Mammals*, 45(2), 125-232,
  DOI: 10.1578/AM.45.2.2019.125): ``LF``, ``HF``, ``VHF``, ``PCW``, and ``OCW``
  PTS and TTS criteria for impulsive and non-impulsive sources.
"""

from __future__ import annotations

import math
from enum import StrEnum
from types import MappingProxyType

import numpy as np
from numpy.typing import NDArray
from pydantic import BaseModel, ConfigDict, Field


class GuidanceStandard(StrEnum):
    """Supported marine mammal auditory weighting & exposure standards."""

    NMFS_2024_V3 = "nmfs_2024_v3"
    SOUTHALL_2019 = "southall_2019"


class HearingGroup(StrEnum):
    """Standardized marine mammal auditory weighting groups (ISO 18405 / NMFS v3.0)."""

    LF = "LF"
    HF = "HF"
    VHF = "VHF"
    PCW = "PCW"
    OCW = "OCW"


class SourceImpulsivity(StrEnum):
    """Acoustic source temporal classification."""

    IMPULSIVE = "impulsive"
    NON_IMPULSIVE = "non_impulsive"


class WeightingParameters(BaseModel):
    """Parameters of the auditory frequency-weighting filter ``W_aud(f)``."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    standard: GuidanceStandard
    hearing_group: HearingGroup
    label: str
    a: float = Field(gt=0.0)
    b: float = Field(gt=0.0)
    f1_khz: float = Field(gt=0.0)
    f2_khz: float = Field(gt=0.0)
    c_gain_db: float
    impulsive_tts_sel_db: float
    impulsive_injury_sel_db: float
    impulsive_tts_peak_db: float
    impulsive_injury_peak_db: float
    non_impulsive_tts_sel_db: float
    non_impulsive_injury_sel_db: float


class SpectralExposureInput(BaseModel):
    """Broadband or 1/3-octave band spectrum for weighted ``SEL_24h`` evaluation."""

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    frequencies_hz: list[float] = Field(min_length=1)
    band_levels_db: list[float] = Field(min_length=1)
    duration_s: float = Field(default=86_400.0, gt=0.0, le=86_400.0)
    unweighted_peak_db: float | None = Field(default=None, ge=80.0, le=280.0)
    impulsivity: SourceImpulsivity = SourceImpulsivity.NON_IMPULSIVE
    standards: list[GuidanceStandard] = Field(
        default_factory=lambda: [GuidanceStandard.NMFS_2024_V3, GuidanceStandard.SOUTHALL_2019]
    )


class WeightedExposureAssessment(BaseModel):
    """Weighted ``SEL_24h`` and unweighted ``L_p,0-pk`` margins for one group/standard."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    standard: GuidanceStandard
    hearing_group: HearingGroup
    label: str
    impulsivity: SourceImpulsivity
    weighted_sel_24h_db: float
    tts_sel_limit_db: float
    injury_sel_limit_db: float
    sel_margin_to_injury_db: float
    unweighted_peak_db: float | None
    injury_peak_limit_db: float | None
    peak_margin_to_injury_db: float | None
    status: str


_NMFS_2024_PARAMS: dict[HearingGroup, WeightingParameters] = {
    HearingGroup.LF: WeightingParameters(
        standard=GuidanceStandard.NMFS_2024_V3,
        hearing_group=HearingGroup.LF,
        label="Low-Frequency Cetaceans (LF)",
        a=0.99,
        b=5.0,
        f1_khz=0.168,
        f2_khz=26.6,
        c_gain_db=0.12,
        impulsive_tts_sel_db=168.0,
        impulsive_injury_sel_db=183.0,
        impulsive_tts_peak_db=216.0,
        impulsive_injury_peak_db=222.0,
        non_impulsive_tts_sel_db=177.0,
        non_impulsive_injury_sel_db=197.0,
    ),
    HearingGroup.HF: WeightingParameters(
        standard=GuidanceStandard.NMFS_2024_V3,
        hearing_group=HearingGroup.HF,
        label="High-Frequency Cetaceans (HF)",
        a=1.55,
        b=5.0,
        f1_khz=1.73,
        f2_khz=129.0,
        c_gain_db=0.32,
        impulsive_tts_sel_db=178.0,
        impulsive_injury_sel_db=193.0,
        impulsive_tts_peak_db=224.0,
        impulsive_injury_peak_db=230.0,
        non_impulsive_tts_sel_db=181.0,
        non_impulsive_injury_sel_db=201.0,
    ),
    HearingGroup.VHF: WeightingParameters(
        standard=GuidanceStandard.NMFS_2024_V3,
        hearing_group=HearingGroup.VHF,
        label="Very High-Frequency Cetaceans (VHF)",
        a=2.23,
        b=5.0,
        f1_khz=5.93,
        f2_khz=186.0,
        c_gain_db=0.91,
        impulsive_tts_sel_db=144.0,
        impulsive_injury_sel_db=159.0,
        impulsive_tts_peak_db=196.0,
        impulsive_injury_peak_db=202.0,
        non_impulsive_tts_sel_db=161.0,
        non_impulsive_injury_sel_db=181.0,
    ),
    HearingGroup.PCW: WeightingParameters(
        standard=GuidanceStandard.NMFS_2024_V3,
        hearing_group=HearingGroup.PCW,
        label="Phocid Pinnipeds in Water (PCW)",
        a=1.63,
        b=5.0,
        f1_khz=0.81,
        f2_khz=68.3,
        c_gain_db=0.29,
        impulsive_tts_sel_db=168.0,
        impulsive_injury_sel_db=183.0,
        impulsive_tts_peak_db=217.0,
        impulsive_injury_peak_db=223.0,
        non_impulsive_tts_sel_db=175.0,
        non_impulsive_injury_sel_db=195.0,
    ),
    HearingGroup.OCW: WeightingParameters(
        standard=GuidanceStandard.NMFS_2024_V3,
        hearing_group=HearingGroup.OCW,
        label="Otariid Pinnipeds in Water (OCW)",
        a=1.58,
        b=5.0,
        f1_khz=2.53,
        f2_khz=43.8,
        c_gain_db=1.37,
        impulsive_tts_sel_db=170.0,
        impulsive_injury_sel_db=185.0,
        impulsive_tts_peak_db=224.0,
        impulsive_injury_peak_db=230.0,
        non_impulsive_tts_sel_db=179.0,
        non_impulsive_injury_sel_db=199.0,
    ),
}

_SOUTHALL_2019_PARAMS: dict[HearingGroup, WeightingParameters] = {
    HearingGroup.LF: WeightingParameters(
        standard=GuidanceStandard.SOUTHALL_2019,
        hearing_group=HearingGroup.LF,
        label="Low-Frequency Cetaceans (LF)",
        a=1.0,
        b=2.0,
        f1_khz=0.20,
        f2_khz=19.0,
        c_gain_db=0.13,
        impulsive_tts_sel_db=168.0,
        impulsive_injury_sel_db=183.0,
        impulsive_tts_peak_db=213.0,
        impulsive_injury_peak_db=219.0,
        non_impulsive_tts_sel_db=179.0,
        non_impulsive_injury_sel_db=199.0,
    ),
    HearingGroup.HF: WeightingParameters(
        standard=GuidanceStandard.SOUTHALL_2019,
        hearing_group=HearingGroup.HF,
        label="High-Frequency Cetaceans (HF)",
        a=1.6,
        b=2.0,
        f1_khz=8.8,
        f2_khz=110.0,
        c_gain_db=1.20,
        impulsive_tts_sel_db=170.0,
        impulsive_injury_sel_db=185.0,
        impulsive_tts_peak_db=224.0,
        impulsive_injury_peak_db=230.0,
        non_impulsive_tts_sel_db=178.0,
        non_impulsive_injury_sel_db=198.0,
    ),
    HearingGroup.VHF: WeightingParameters(
        standard=GuidanceStandard.SOUTHALL_2019,
        hearing_group=HearingGroup.VHF,
        label="Very High-Frequency Cetaceans (VHF)",
        a=1.8,
        b=2.0,
        f1_khz=12.0,
        f2_khz=140.0,
        c_gain_db=1.36,
        impulsive_tts_sel_db=140.0,
        impulsive_injury_sel_db=155.0,
        impulsive_tts_peak_db=196.0,
        impulsive_injury_peak_db=202.0,
        non_impulsive_tts_sel_db=153.0,
        non_impulsive_injury_sel_db=173.0,
    ),
    HearingGroup.PCW: WeightingParameters(
        standard=GuidanceStandard.SOUTHALL_2019,
        hearing_group=HearingGroup.PCW,
        label="Phocid Carnivores in Water (PCW)",
        a=1.0,
        b=2.0,
        f1_khz=1.9,
        f2_khz=30.0,
        c_gain_db=0.75,
        impulsive_tts_sel_db=170.0,
        impulsive_injury_sel_db=185.0,
        impulsive_tts_peak_db=212.0,
        impulsive_injury_peak_db=218.0,
        non_impulsive_tts_sel_db=181.0,
        non_impulsive_injury_sel_db=201.0,
    ),
    HearingGroup.OCW: WeightingParameters(
        standard=GuidanceStandard.SOUTHALL_2019,
        hearing_group=HearingGroup.OCW,
        label="Other Marine Carnivores in Water (OCW)",
        a=2.0,
        b=2.0,
        f1_khz=0.94,
        f2_khz=25.0,
        c_gain_db=0.64,
        impulsive_tts_sel_db=188.0,
        impulsive_injury_sel_db=203.0,
        impulsive_tts_peak_db=226.0,
        impulsive_injury_peak_db=232.0,
        non_impulsive_tts_sel_db=199.0,
        non_impulsive_injury_sel_db=219.0,
    ),
}

WEIGHTING_CATALOG = MappingProxyType(
    {
        GuidanceStandard.NMFS_2024_V3: MappingProxyType(_NMFS_2024_PARAMS),
        GuidanceStandard.SOUTHALL_2019: MappingProxyType(_SOUTHALL_2019_PARAMS),
    }
)


def get_weighting_parameters(
    hearing_group: HearingGroup,
    standard: GuidanceStandard = GuidanceStandard.NMFS_2024_V3,
) -> WeightingParameters:
    """Return published weighting parameters for a hearing group and standard."""
    return WEIGHTING_CATALOG[standard][hearing_group]


def auditory_weighting_db(
    frequency_hz: float | NDArray[np.float64],
    hearing_group: HearingGroup,
    standard: GuidanceStandard = GuidanceStandard.NMFS_2024_V3,
) -> NDArray[np.float64]:
    r"""Evaluate auditory weighting amplitude ``W_aud(f)`` in decibels.

    Implements Southall et al. (2019) and NOAA/NMFS (2024) Technical Guidance
    v3.0 (NMFS-OPR-71):

    .. math::

        W(f) = C + 10 \log_{10} \left\{
            \frac{(f / f_1)^{2a}}{\left[1 + (f / f_1)^2\right]^a
            \left[1 + (f / f_2)^2\right]^b}
        \right\}

    Parameters
    ----------
    frequency_hz
        Scalar or array of acoustic frequencies in Hz (strictly positive).
    hearing_group
        Marine mammal auditory weighting group (``LF``, ``HF``, ``VHF``,
        ``PCW``, or ``OCW``).
    standard
        Guidance standard (``NMFS_2024_V3`` or ``SOUTHALL_2019``).

    Returns
    -------
    numpy.ndarray
        Auditory weighting gain in dB (<= 0 dB near passband peak).
    """
    f_hz = np.asarray(frequency_hz, dtype=np.float64)
    if np.any(f_hz <= 0.0) or not np.all(np.isfinite(f_hz)):
        raise ValueError("frequency_hz must contain strictly positive finite values")

    p = get_weighting_parameters(hearing_group, standard)
    f_khz = f_hz / 1000.0
    r1 = f_khz / p.f1_khz
    r2 = f_khz / p.f2_khz
    num = np.power(r1, 2.0 * p.a)
    den = np.power(1.0 + r1 * r1, p.a) * np.power(1.0 + r2 * r2, p.b)
    w_db = p.c_gain_db + 10.0 * np.log10(np.maximum(num / den, 1e-300))
    return np.asarray(w_db, dtype=np.float64)


def compute_weighted_sel_24h_db(
    frequencies_hz: list[float] | NDArray[np.float64],
    band_levels_db: list[float] | NDArray[np.float64],
    hearing_group: HearingGroup,
    *,
    duration_s: float = 86_400.0,
    standard: GuidanceStandard = GuidanceStandard.NMFS_2024_V3,
) -> float:
    """Compute frequency-weighted 24-hour cumulative SEL (``L_E,p,24h``).

    Sums band energies ``10^((L_i + W_aud(f_i)) / 10)`` across all supplied
    bands and integrates over ``duration_s`` (up to 86,400 s).
    """
    freqs = np.asarray(frequencies_hz, dtype=np.float64)
    levels = np.asarray(band_levels_db, dtype=np.float64)
    if freqs.ndim != 1 or levels.ndim != 1 or freqs.shape != levels.shape or freqs.size == 0:
        raise ValueError("frequencies_hz and band_levels_db must be matching non-empty 1-D arrays")
    if not np.all(np.isfinite(levels)):
        raise ValueError("band_levels_db must contain finite values")
    if not math.isfinite(duration_s) or duration_s <= 0.0:
        raise ValueError("duration_s must be finite and strictly positive")

    w_db = auditory_weighting_db(freqs, hearing_group, standard)
    weighted_bands = levels + w_db
    # Log-sum-exp in base 10 for numerical stability
    max_band = float(np.max(weighted_bands))
    broadband_weighted_spl = max_band + 10.0 * math.log10(
        float(np.sum(np.power(10.0, (weighted_bands - max_band) / 10.0)))
    )
    return float(broadband_weighted_spl + 10.0 * math.log10(duration_s))


def evaluate_weighted_spectrum(
    spectrum: SpectralExposureInput,
    *,
    hearing_groups: tuple[HearingGroup, ...] = tuple(HearingGroup),
) -> tuple[WeightedExposureAssessment, ...]:
    """Evaluate a band spectrum against NMFS 2024 v3.0 and Southall 2019 limits."""
    if len(spectrum.frequencies_hz) != len(spectrum.band_levels_db):
        raise ValueError("frequencies_hz and band_levels_db must have equal length")

    results: list[WeightedExposureAssessment] = []
    for std in spectrum.standards:
        for grp in hearing_groups:
            p = get_weighting_parameters(grp, std)
            sel_w = compute_weighted_sel_24h_db(
                spectrum.frequencies_hz,
                spectrum.band_levels_db,
                grp,
                duration_s=spectrum.duration_s,
                standard=std,
            )
            if spectrum.impulsivity is SourceImpulsivity.IMPULSIVE:
                tts_lim = p.impulsive_tts_sel_db
                inj_lim = p.impulsive_injury_sel_db
                peak_lim: float | None = p.impulsive_injury_peak_db
            else:
                tts_lim = p.non_impulsive_tts_sel_db
                inj_lim = p.non_impulsive_injury_sel_db
                peak_lim = None

            sel_margin = inj_lim - sel_w
            peak_margin: float | None = (
                peak_lim - spectrum.unweighted_peak_db
                if (peak_lim is not None and spectrum.unweighted_peak_db is not None)
                else None
            )

            if sel_w > inj_lim or (peak_margin is not None and peak_margin < 0.0):
                status = "FAIL"
            elif sel_w > tts_lim or (
                spectrum.impulsivity is SourceImpulsivity.IMPULSIVE
                and spectrum.unweighted_peak_db is not None
                and spectrum.unweighted_peak_db > p.impulsive_tts_peak_db
            ):
                status = "CAUTION"
            else:
                status = "PASS"

            results.append(
                WeightedExposureAssessment(
                    standard=std,
                    hearing_group=grp,
                    label=p.label,
                    impulsivity=spectrum.impulsivity,
                    weighted_sel_24h_db=round(sel_w, 3),
                    tts_sel_limit_db=tts_lim,
                    injury_sel_limit_db=inj_lim,
                    sel_margin_to_injury_db=round(sel_margin, 3),
                    unweighted_peak_db=spectrum.unweighted_peak_db,
                    injury_peak_limit_db=peak_lim,
                    peak_margin_to_injury_db=(
                        round(peak_margin, 3) if peak_margin is not None else None
                    ),
                    status=status,
                )
            )
    return tuple(results)
