# mariphony-policy

<p>
  <img src="https://img.shields.io/badge/release-v0.1.1-0F0F12?style=flat-square&labelColor=09090B&color=38BDF8" alt="v0.1.1" />
  <img src="https://img.shields.io/badge/service-FastAPI%20%3A8004-0F0F12?style=flat-square&labelColor=09090B&color=F43F5E" alt="FastAPI :8004" />
  <img src="https://img.shields.io/badge/rulebook-2026.1%20(8%20Taxa)-0F0F12?style=flat-square&labelColor=09090B&color=F59E0B" alt="Rulebook 2026.1" />
  <img src="https://img.shields.io/badge/tests-53%20passing-0F0F12?style=flat-square&labelColor=09090B&color=10B981" alt="53 tests" />
</p>

**Multi-taxa marine noise threshold rulebook (pressure + particle motion + masking), dynamic whale-safe ship routing API, automated EIA generator, and coral reef acoustic enrichment tools.**

![Policy & Routing cockpit with Multi-Taxa Compliance Matrix, Whale-Safe Slowdown Corridor, and Automated EIA Draft](docs/assets/policy-routing.png)

Legacy marine noise regulations focus almost exclusively on pressure-only hearing injury limits for marine mammals. `mariphony-policy` codifies Rulebook `2026.1` across 8 taxonomic groups, computes real-time whale-safe slowdown corridors with IMO MEPC scoring, renders Markdown/HTML Environmental Impact Assessments, and plans BACI reef acoustic enrichment.

---

## Scientific Figures & Live Demo

![Vessel speed slowdown vs broadband source-level reduction curve](docs/assets/ross_speed_noise_curve.png)
*Broadband source-level reduction following the Ross / MacGillivray speed-scaling relationship ($\Delta \text{SL} = 60 \log_{10}(v_0 / v)$): slowing from 18 kn to 10 kn reduces radiated source level by ~15.3 dB.*

![Multi-taxa pressure, particle-motion, and masking thresholds in Rulebook 2026.1](docs/assets/multitaxa_threshold_matrix.png)
*Side-by-side comparison of Pressure SPL, Particle Acceleration, and Communication-Space Loss ceilings across cetaceans, `Ziphiidae`, fishes, benthic invertebrates, and plankton/larvae.*

![Live Ocean Twin & Policy Slowdown Corridor Demo](docs/assets/demo-twin-policy.gif)

---

## Quickstart & API

```bash
uv sync --extra dev
uv run pytest -q
uv run uvicorn api.main:app --host 127.0.0.1 --port 8004
```

<details>
<summary><strong>REST API Endpoints (<code>:8004</code>)</strong></summary>

| Endpoint | Method | Description |
| :--- | :--- | :--- |
| `/health` | `GET` | Service readiness probe |
| `/v1/thresholds/evaluate` | `POST` | Evaluates SPL, particle acceleration, and masking across all 8 taxonomic groups (`2026.1`) |
| `/v1/routing/slowdown-corridor` | `POST` | Generates whale-safe slowdown polygons (GeoJSON), speed benefit (dB), and IMO MEPC score |
| `/v1/eia/generate` | `POST` | Renders regulatory Markdown and HTML Environmental Impact Assessment reports |
| `/v1/restoration/enrichment-plan` | `POST` | Plans acoustic enrichment playback SPL/near-field limits and evaluates BACI reef recovery |

</details>

---

## Scientific References

| Implemented Module / Rule | Reference |
| :--- | :--- |
| Marine mammal hearing groups & acoustic exposure criteria (`thresholds/rulebook.py`) | Southall, B. L., Finneran, J. J., Reichmuth, C., Nachtigall, P. E., Ketten, D. R., Bowles, A. E., Ellison, W. T., Nowacek, D. P., & Tyack, P. L. (2019). Marine Mammal Noise Exposure Criteria: Updated Scientific Recommendations for Residual Hearing Effects. *Aquatic Mammals*, 45(2), 125–232. https://doi.org/10.1578/AM.45.2.2019.125 |
| Fish & invertebrate particle-motion regulatory criteria | Popper, A. N., & Hawkins, A. D. (2018). The importance of particle motion to fishes and invertebrates. *The Journal of the Acoustical Society of America*, 143(1), 470–488. https://doi.org/10.1121/1.5021594; Nedelec, S. L., et al. (2016). *Methods in Ecology and Evolution*, 7(7), 836–842. https://doi.org/10.1111/2041-210X.12544 |
| Commercial vessel speed slowdown & radiated noise reduction (`maritime/routing.py`) | MacGillivray, A. O., Li, Z., Hannay, D. E., Trounce, K. B., & Robinson, O. M. (2019). Slowing deep-sea commercial vessels reduces underwater radiated noise. *The Journal of the Acoustical Society of America*, 146(1), 340–351. https://doi.org/10.1121/1.5116140; Ross, D. (1976). *Mechanics of Underwater Noise*. Pergamon Press. |
| Coral reef acoustic enrichment & fish recruitment recovery (`restoration/enrichment.py`) | Gordon, T. A. C., Radford, A. N., Davidson, I. K., Barnes, K., McCloskey, K., Nedelec, S. L., Meekan, M. G., McCormick, M. I., & Simpson, S. D. (2019). Acoustic enrichment can enhance fish community development on degraded coral reef habitat. *Nature Communications*, 10(1), 5414. https://doi.org/10.1038/s41467-019-13186-2 |

---

**Mariphony Ecosystem:** [`mariphony-spec`](https://github.com/Mariphony/mariphony-spec) · [`mariphony-physics`](https://github.com/Mariphony/mariphony-physics) · [`mariphony-vault`](https://github.com/Mariphony/mariphony-vault) · [`mariphony-ai`](https://github.com/Mariphony/mariphony-ai) · [`mariphony-twin`](https://github.com/Mariphony/mariphony-twin) · [**`mariphony-policy`**](https://github.com/Mariphony/mariphony-policy) · [`mariphony-hw`](https://github.com/Mariphony/mariphony-hw) · [`mariphony-studio`](https://github.com/Mariphony/mariphony-studio) · [Apache-2.0](LICENSE)
