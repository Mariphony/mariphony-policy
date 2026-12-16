# Engineering rules for AI agents: mariphony-policy

This repository holds conservation and regulatory engineering tools for the
Mariphony ecosystem: a versioned acoustic impact rulebook, whale-safe
routing, EIA report generation, and reef acoustic restoration. Every output
can end up in a regulatory filing or a vessel bridge order, so correctness
and traceability matter more than cleverness.

## Required check before every commit

Run all four commands and keep them green:

```bash
uv run ruff format . && uv run ruff check . && uv run mypy src tests && uv run pytest
```

`uv run mypy src tests api` must also pass when `api/main.py` changes. Do
not weaken thresholds, skip tests, or add blanket lint ignores to make a
check pass.

## Non-negotiable rules

1. Target Python 3.11 and newer. Do not use syntax or standard-library APIs
   that need a newer version.
2. Write strict type hints on every function, method, and class attribute.
   `mypy --strict` must pass with no unexplained `# type: ignore`.
3. Model data with Pydantic v2. Use `ConfigDict(extra="forbid")`,
   `model_validator`, and `field_validator`. Do not use Pydantic v1 patterns
   (`class Config`, `@validator`, `.dict()`, `.json()`).
4. Keep SI units in field names: `_db`, `_hz`, `_kn`, `_m`, `_km2`, `_s`.
   Pressure is dB re 1 µPa, particle acceleration is dB re 1 µm/s², particle
   velocity is dB re 1 µm/s. State the reference in docstrings.
5. Write docstrings in NumPy style: summary line (ends with a period),
   `Parameters`, `Returns`, and `Raises` when useful.
6. Never invent thresholds silently. A threshold change updates the rulebook
   version, `amendment_history`, references, and tests in the same change.
7. Reuse `mariphony-physics` for sound speed, absorption, and particle
   motion, and `mariphony-spec` for annotations and ontology codes. Do not
   duplicate those equations or registries here.
8. Do not add placeholder logic, `TODO` comments, stub functions, or fake
   success responses. Offline behaviour must be explicit.
9. Never claim that an illustrative screening value or the MEPC score is an
   official regulatory limit or IMO certificate. Keep the disclaimers.

## Module boundaries

- `src/mariphony_policy/thresholds/rulebook.py`: threshold data, masking
  math, and the evaluator. No I/O, no web framework imports.
- `src/mariphony_policy/maritime/routing.py`: spec annotation classification,
  propagation radius with `mariphony-physics`, Ross speed scaling, GeoJSON
  zones, and the MEPC score.
- `src/mariphony_policy/eia/generator.py` plus `templates/`: EIA models and
  Jinja2 rendering only. The HTML template must stay self-contained: inline
  CSS, no scripts, no external links or assets, print styles included.
- `src/mariphony_policy/restoration/enrichment.py`: physics-driven speaker
  placement, gain, near-field checks, and the BACI statistics tracker.
- `api/main.py`: thin FastAPI layer on port 8004 only. Request and response
  models stay typed; no domain math in handlers.

## Testing

- Use `pytest`. Put one test module per source module.
- Cover boundary values and reject paths: rulebook thresholds at caution and
  fail limits, Ziphiidae ceiling equality, particle-motion failures with safe
  pressure, masking losses, Ross speed savings, MEPC score ordering, BACI
  effect size and p value, and valid Markdown/HTML output.
- Test the reject path for every validator. Use fixtures from
  `tests/conftest.py`; do not copy sample documents into several modules.
- Keep tests deterministic and offline. Do not call the network or depend on
  test order.

## Changing thresholds or adding rulebook versions

1. Edit the rule data; do not edit the evaluator to special-case a taxon.
2. Add a new `AcousticRulebook` entry and register it in `RULEBOOKS`.
3. Update the amendment history and add a reference for the source.
4. Add tests that prove the version lookup and the changed thresholds.
5. Announce the change in the pull request: Studio and downstream reports
   show the rulebook version.
