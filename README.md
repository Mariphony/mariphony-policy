# mariphony-policy

Conservation and regulatory engineering for the Mariphony ecosystem. It turns
acoustic measurements, `mariphony-spec` detections, and `mariphony-physics`
propagation into defensible decisions: threshold screening, whale-safe routing,
EIA reports, and reef restoration protocols.

## Modules

| Module | What it does |
| --- | --- |
| `thresholds/rulebook.py` | Versioned, code-as-regulation rulebook. Screens **pressure** (SPL rms, SPL peak, cumulative SEL), **particle motion and seabed vibration** (particle acceleration, dB re 1 µm/s²), and **chronic communication-space masking** (% loss of active acoustic space). Eight taxon groups, including a strict behavioural/sonar ceiling for Ziphiidae (beaked whales). |
| `maritime/routing.py` | Turns live `AcousticAnnotation` cetacean detections into dynamic slow-down exclusion zones. Zone radii come from `mariphony-physics` sound speed and Francois-Garrison absorption. Outputs GeoJSON polygons, speed limits (8 kn beaked whale, 10 kn baleen whale), Ross / Wales-Heitmeyer speed-to-noise dB savings, and an illustrative IMO MEPC underwater radiated noise score (0–100). |
| `eia/generator.py` | Automated EIA and marine protected area acoustic zoning report. Renders Markdown and self-contained print-ready HTML through Jinja2 templates, with actionable conditions derived from the threshold margins. |
| `restoration/enrichment.py` | Calibrated reef acoustic enrichment plan: speaker ring placement, required source level and playback gain, near-field particle-motion distortion check with spherical-wave physics, predicted sound-field spread, and a BACI tracker for sustained larval settlement and biodiversity recovery. |
| `api/main.py` | FastAPI service on port 8004 with configurable CORS (`MARIPHONY_CORS_ORIGINS`). |

## Quick start

```bash
uv sync --extra dev
uv run uvicorn api.main:app --host 127.0.0.1 --port 8004
```

The project depends on the sibling checkouts `../mariphony-spec` and
`../mariphony-physics` through `[tool.uv.sources]`.

Checks:

```bash
uv run ruff format . && uv run ruff check . && uv run mypy src tests && uv run pytest
```

## API

| Method | Path | Purpose |
| --- | --- | --- |
| GET | `/health` | Service status and default rulebook version |
| POST | `/v1/thresholds/evaluate` | Multi-taxa rulebook evaluation |
| POST | `/v1/maritime/slowdown-corridor` | Slow-down zones, GeoJSON, and MEPC score |
| POST | `/v1/eia/generate` | Structured EIA with rendered Markdown and HTML |
| POST | `/v1/restoration/plan-and-track` | Enrichment plan with optional BACI tracking |

Examples:

```bash
curl -s http://127.0.0.1:8004/health

curl -s -X POST http://127.0.0.1:8004/v1/thresholds/evaluate \
  -H 'Content-Type: application/json' \
  -d '{
    "exposure": {
      "spl_rms_db": 105, "spl_peak_db": 110, "sel_cum_db": 105,
      "particle_acceleration_db": 118,
      "baseline_band_noise_db": 100, "exposed_band_noise_db": 101.5
    }
  }'

curl -s -X POST http://127.0.0.1:8004/v1/restoration/plan-and-track \
  -H 'Content-Type: application/json' \
  -d '{ "plan": { "site": { "latitude_deg": 44.6, "longitude_deg": -63.5 } } }'
```

`POST /v1/eia/generate` accepts `project`, `footprints`, `evaluations` (the
`taxon_results` from `/v1/thresholds/evaluate`), optional `pcod`, optional
`protected_area`, and `rulebook_version`. The response contains the structured
report plus `markdown` and `html` fields.

## Method notes and limits

- **Thresholds are illustrative screening values** adapted from NOAA Fisheries
  (2024), Popper et al. (2014), Hawkins et al. (2015), Clark et al. (2009),
  and Southall et al. (2007). A regulator sets final limits.
- **Communication-space loss** treats active acoustic space as a 2-D area with
  practical spreading: a `delta` dB noise rise shrinks the area by
  `10 ** (-2 * delta / 15)`.
- **Zone radius** solves `source level - TL(R) = behavioural threshold` with
  `mariphony-physics` absorption and the configured spreading law.
- **Speed-to-noise scaling** uses `dSL = 60 log10(v_from / v_to)` dB (Ross
  1976; Wales-Heitmeyer 2002) for fixed-pitch propellers.
- **MEPC score** is 45 points for zone speed compliance, 45 points for
  source-level reduction (full credit at 12 dB), and up to 10 points for
  quiet-ship design. It is aligned with MEPC.1/Circ.833 but is **not** an
  official IMO certificate.
- **Enrichment playback** stays in the 200 Hz–1 MHz Francois-Garrison
  absorption range. The near-field limit is the distance where spherical-wave
  particle acceleration exceeds the plane-wave value by the configured
  distortion limit. A plan is ready only when the source level is feasible,
  the nearest habitat boundary is outside the near-field limit, and the
  predicted sound-field spread is at most 10 dB.
- **BACI** tests the difference-in-differences contrast
  `(impact_after - impact_before) - (control_after - control_before)` with a
  pooled-error t test (`N - 4` degrees of freedom) and a two-sided p value.
  Recovery is called sustained only when at least two monitoring periods all
  show a significant positive effect (and meet `min_effect_size` when set).

## Layout

```text
api/main.py                                  FastAPI app (port 8004)
src/mariphony_policy/thresholds/rulebook.py  Rulebook and evaluator
src/mariphony_policy/maritime/routing.py     Slow-down zones, Ross scaling, MEPC score
src/mariphony_policy/eia/generator.py        EIA models and rendering
src/mariphony_policy/eia/templates/          Markdown and HTML Jinja2 templates
src/mariphony_policy/restoration/enrichment.py  Enrichment plan and BACI tracker
tests/                                       Pytest suite
.github/                                     CI workflow and agent rules
```
