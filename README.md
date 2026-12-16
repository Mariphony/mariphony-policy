# mariphony-policy

**Multi-taxa marine noise threshold rulebook (pressure + particle motion + masking), dynamic whale-safe ship routing API, automated EIA report generator, and coral reef acoustic enrichment tools.**

Legacy marine noise regulations focus almost exclusively on pressure-only hearing injury thresholds for marine mammals, overlooking particle-motion impacts on fishes and invertebrates, communication-space masking, and operational speed-reduction compliance. `mariphony-policy` codifies Rulebook `2026.1` across 8 taxonomic groups, plans real-time whale-safe slowdown corridors with IMO MEPC scoring, generates submission-ready Markdown/HTML Environmental Impact Assessments, and plans BACI reef acoustic restoration playbacks via FastAPI (`:8004`).

---

## Visual Overview

### Live Policy & Routing Workspace
![Policy & Routing cockpit with Multi-Taxa Compliance Matrix, Whale-Safe Slowdown Corridor, and Automated EIA Draft](docs/assets/policy-routing.png)
*Live `mariphony-studio` Policy & Routing workspace connected to `mariphony-policy :8004`: simultaneous SPL, particle acceleration, and communication-space loss screening alongside live corridor GeoJSON and one-click EIA report drafting.*

### Vessel Speed Slowdown & Multi-Taxa Thresholds
![Vessel speed slowdown vs broadband source-level reduction curve](docs/assets/ross_speed_noise_curve.png)
*Broadband source-level reduction following the Ross / MacGillivray speed-scaling relationship ($\Delta \text{SL} = 60 \log_{10}(v_0 / v)$): slowing from 18 kn to 10 kn reduces radiated source level by ~15.3 dB.*

![Multi-taxa pressure, particle-motion, and masking thresholds in Rulebook 2026.1](docs/assets/multitaxa_threshold_matrix.png)
*Side-by-side comparison of Pressure SPL, Particle Acceleration, and Communication-Space Loss ceilings across cetaceans, `Ziphiidae`, fishes, benthic invertebrates, and plankton/larvae.*

---

## Architecture

```mermaid
flowchart LR
    SPEC["mariphony-spec<br/>Annotations & Units"] --> RB["thresholds/rulebook.py<br/>Rulebook 2026.1 (8 Taxa)"]
    PHY["mariphony-physics<br/>Transmission Loss + Absorption"] --> RT["maritime/routing.py<br/>Slowdown Corridors + IMO MEPC"]
    RB & RT --> EIA["eia/generator.py<br/>Jinja2 Markdown / HTML EIA Reports"]
    PHY --> REST["restoration/enrichment.py<br/>Reef Playback + BACI Recovery"]
    RB & RT & EIA & REST --> API["FastAPI :8004<br/>/v1/thresholds · /v1/routing · /v1/eia · /v1/restoration"]
```

---

## Quickstart & API

```bash
uv sync --extra dev
uv run pytest -q

# Start Policy & Routing FastAPI service on port 8004
uv run uvicorn api.main:app --host 127.0.0.1 --port 8004
```

| Endpoint | Method | Description |
| :--- | :--- | :--- |
| `/health` | `GET` | Service readiness probe |
| `/v1/thresholds/evaluate` | `POST` | Evaluates SPL, particle acceleration, and masking across all 8 taxonomic groups (`2026.1`) |
| `/v1/routing/slowdown-corridor` | `POST` | Generates whale-safe slowdown polygons (GeoJSON), speed benefit (dB), and IMO MEPC compliance score |
| `/v1/eia/generate` | `POST` | Renders regulatory Markdown and HTML Environmental Impact Assessment reports |
| `/v1/restoration/enrichment-plan` | `POST` | Plans acoustic enrichment playback SPL/near-field limits and evaluates BACI reef recovery |

---

## Scientific References

| Implemented Module / Rule | Reference |
| :--- | :--- |
| Marine mammal hearing groups & acoustic exposure criteria (`thresholds/rulebook.py`) | Southall, B. L., Finneran, J. J., Reichmuth, C., Nachtigall, P. E., Ketten, D. R., Bowles, A. E., Ellison, W. T., Nowacek, D. P., & Tyack, P. L. (2019). Marine Mammal Noise Exposure Criteria: Updated Scientific Recommendations for Residual Hearing Effects. *Aquatic Mammals*, 45(2), 125–232. https://doi.org/10.1578/AM.45.2.2019.125 |
| Fish & invertebrate particle-motion regulatory criteria | Popper, A. N., & Hawkins, A. D. (2018). The importance of particle motion to fishes and invertebrates. *The Journal of the Acoustical Society of America*, 143(1), 470–488. https://doi.org/10.1121/1.5021594; Nedelec, S. L., et al. (2016). *Methods in Ecology and Evolution*, 7(7), 836–842. https://doi.org/10.1111/2041-210X.12544 |
| Commercial vessel speed slowdown & radiated noise reduction (`maritime/routing.py`) | MacGillivray, A. O., Li, Z., Hannay, D. E., Trounce, K. B., & Robinson, O. M. (2019). Slowing deep-sea commercial vessels reduces underwater radiated noise. *The Journal of the Acoustical Society of America*, 146(1), 340–351. https://doi.org/10.1121/1.5116140; Ross, D. (1976). *Mechanics of Underwater Noise*. Pergamon Press. |
| Coral reef acoustic enrichment & fish recruitment recovery (`restoration/enrichment.py`) | Gordon, T. A. C., Radford, A. N., Davidson, I. K., Barnes, K., McCloskey, K., Nedelec, S. L., Meekan, M. G., McCormick, M. I., & Simpson, S. D. (2019). Acoustic enrichment can enhance fish community development on degraded coral reef habitat. *Nature Communications*, 10(1), 5414. https://doi.org/10.1038/s41467-019-13186-2 |

---

## Mariphony Ecosystem

Part of the 8-repository [**Mariphony**](https://github.com/Mariphony) ecosystem:
[`mariphony-spec`](https://github.com/Mariphony/mariphony-spec) ·
[`mariphony-physics`](https://github.com/Mariphony/mariphony-physics) ·
[`mariphony-vault`](https://github.com/Mariphony/mariphony-vault) ·
[`mariphony-ai`](https://github.com/Mariphony/mariphony-ai) ·
[`mariphony-twin`](https://github.com/Mariphony/mariphony-twin) ·
[**`mariphony-policy`**](https://github.com/Mariphony/mariphony-policy) ·
[`mariphony-hw`](https://github.com/Mariphony/mariphony-hw) ·
[`mariphony-studio`](https://github.com/Mariphony/mariphony-studio)

## License

Licensed under the [Apache License 2.0](LICENSE).
