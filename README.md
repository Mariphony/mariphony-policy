# mariphony-policy

<p>
  <img src="https://img.shields.io/badge/release-v0.2.0--dev-0F0F12?style=flat-square&labelColor=09090B&color=38BDF8" alt="v0.2.0-dev" /> [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25317159.svg)](https://doi.org/10.5281/zenodo.25317159)
  <img src="https://img.shields.io/badge/service-FastAPI%20%3A8004-0F0F12?style=flat-square&labelColor=09090B&color=F43F5E" alt="FastAPI :8004" />
  <img src="https://img.shields.io/badge/weighting-NMFS%202024%20v3.0%20%2B%20Southall%202019-0F0F12?style=flat-square&labelColor=09090B&color=38BDF8" alt="NMFS 2024 v3.0 + Southall 2019" />
  <img src="https://img.shields.io/badge/rulebook-2026.1%20(8%20Taxa)-0F0F12?style=flat-square&labelColor=09090B&color=F59E0B" alt="Rulebook 2026.1" />
  <img src="https://img.shields.io/badge/license-Apache--2.0-0F0F12?style=flat-square&labelColor=09090B&color=A1A1AA" alt="Apache-2.0" />
</p>

**Multi-taxa marine noise threshold rulebook (pressure + particle motion + masking), exact NOAA/NMFS (2024) v3.0 & Southall (2019) auditory weighting (`W_aud(f)`), dynamic whale-safe ship routing API, automated EIA generator, and coral reef acoustic enrichment tools.**

![Policy & Routing cockpit with Multi-Taxa Compliance Matrix, Whale-Safe Slowdown Corridor, and Automated EIA Draft](docs/assets/policy-routing.png)

Legacy marine noise regulations focus almost exclusively on pressure-only hearing injury limits for marine mammals. `mariphony-policy` implements exact auditory frequency-weighting functions (`LF`, `HF`, `VHF`, `PCW`, `OCW`) for both **NOAA/NMFS (2024) Technical Guidance v3.0 (NMFS-OPR-71)** and **Southall et al. (2019)** alongside Rulebook `2026.1` across 8 taxonomic groups, whale-safe slowdown corridors, automated EIA reports, and BACI coral reef enrichment.

---

## Scientific Figures & Reproducible Case Studies

![NOAA/NMFS 2024 v3.0 and Southall 2019 auditory frequency weighting curves for LF, HF, VHF, PCW, and OCW](docs/assets/auditory_weighting_curves.png)
*Exact mathematical auditory frequency-weighting curves $W_{\mathrm{aud}}(f)$ (`LF`, `HF`, `VHF`, `PCW`, `OCW`) comparing NOAA/NMFS (2024) Technical Guidance v3.0 (`NMFS-OPR-71`, $b=5.0$) and Southall et al. (2019, $b=2.0$).*

![Vessel speed slowdown vs broadband source-level reduction curve](docs/assets/ross_speed_noise_curve.png)
*Broadband source-level reduction following the Ross / MacGillivray speed-scaling relationship ($\Delta \text{SL} = 60 \log_{10}(v_0 / v)$): slowing from 18 kn to 10 kn reduces radiated source level by ~15.3 dB.*

![Multi-taxa pressure, particle-motion, and masking thresholds in Rulebook 2026.1](docs/assets/multitaxa_threshold_matrix.png)
*Side-by-side comparison of Pressure SPL, Particle Acceleration, and Communication-Space Loss ceilings across cetaceans, `Ziphiidae`, fishes, benthic invertebrates, and plankton/larvae.*

![Live Ocean Twin & Policy Slowdown Corridor Demo](docs/assets/demo-twin-policy.gif)

### Reproducible Case Studies (`examples/case_studies/`)

| Case Study | Script | Generated Report | Scientific Basis |
| :--- | :--- | :--- | :--- |
| 01. Shipping Slowdown Corridor | [`01_shipping_slowdown_corridor.py`](examples/case_studies/01_shipping_slowdown_corridor.py) | [`01_shipping_slowdown_corridor.md`](examples/case_studies/01_shipping_slowdown_corridor.md) | MacGillivray et al. (2019) + NMFS 2024 v3.0 LF/HF `SEL_24h` |
| 02. Deep-Sea Mining Multi-Taxa EIA | [`02_deep_sea_mining_eia.py`](examples/case_studies/02_deep_sea_mining_eia.py) | [`02_deep_sea_mining_eia.md`](examples/case_studies/02_deep_sea_mining_eia.md) | Williams et al. (2022) + Rulebook `2026.1` |
| 03. Coral Reef Acoustic Enrichment BACI | [`03_coral_reef_enrichment_baci.py`](examples/case_studies/03_coral_reef_enrichment_baci.py) | [`03_coral_reef_enrichment_baci.md`](examples/case_studies/03_coral_reef_enrichment_baci.md) | Gordon et al. (2019) near-field particle motion + BACI |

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
| `/v1/thresholds/evaluate` | `POST` | Evaluates SPL, particle acceleration, masking (`2026.1`), and optional band spectra against NMFS 2024 v3.0 + Southall 2019 weighted `SEL_24h` / `L_p,0-pk` |
| `/v1/maritime/slowdown-corridor` | `POST` | Generates whale-safe slowdown polygons (GeoJSON), speed benefit (dB), and IMO MEPC score |
| `/v1/maritime/corridor-from-localization` | `POST` | Converts localized ENU whale fixes or 2+ vector-sensor bearings into `2σ` uncertainty-padded WGS84 GeoJSON slowdown corridors + Ross dB savings |
| `/v1/eia/generate` | `POST` | Renders regulatory Markdown and HTML Environmental Impact Assessment reports |
| `/v1/restoration/plan-and-track` | `POST` | Plans acoustic enrichment playback SPL/near-field limits and evaluates BACI reef recovery |

</details>

---

## Scientific References & Citation

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata (CFF 1.2.0).

| Implemented Module / Rule | Reference |
| :--- | :--- |
| NOAA/NMFS (2024) Technical Guidance v3.0 (`LF/HF/VHF/PCW/OCW`, `AUD INJ` & `TTS`) | National Marine Fisheries Service (NMFS) (2024). *Update to: Technical Guidance for Assessing the Effects of Anthropogenic Sound on Marine Mammal Hearing (Version 3.0): Underwater and In-Air Criteria for Onset of Auditory Injury and Temporary Threshold Shifts*. U.S. Dept. of Commerce, NOAA Technical Memorandum NMFS-OPR-71, 182 p. |
| Marine mammal auditory weighting & exposure criteria (`thresholds/weighting.py`) | Southall, B. L., Finneran, J. J., Reichmuth, C., Nachtigall, P. E., Ketten, D. R., Bowles, A. E., Ellison, W. T., Nowacek, D. P., & Tyack, P. L. (2019). Marine Mammal Noise Exposure Criteria: Updated Scientific Recommendations for Residual Hearing Effects. *Aquatic Mammals*, 45(2), 125–232. https://doi.org/10.1578/AM.45.2.2019.125 |
| Fish & invertebrate particle-motion regulatory criteria | Popper, A. N., & Hawkins, A. D. (2018). The importance of particle motion to fishes and invertebrates. *The Journal of the Acoustical Society of America*, 143(1), 470–488. https://doi.org/10.1121/1.5021594; Nedelec, S. L., et al. (2016). *Methods in Ecology and Evolution*, 7(7), 836–842. https://doi.org/10.1111/2041-210X.12544 |
| Commercial vessel speed slowdown & radiated noise reduction (`maritime/routing.py`) | MacGillivray, A. O., Li, Z., Hannay, D. E., Trounce, K. B., & Robinson, O. M. (2019). Slowing deep-sea commercial vessels reduces underwater radiated noise. *The Journal of the Acoustical Society of America*, 146(1), 340–351. https://doi.org/10.1121/1.5116140; Ross, D. (1976). *Mechanics of Underwater Noise*. Pergamon Press. |
| Coral reef acoustic enrichment & fish recruitment recovery (`restoration/enrichment.py`) | Gordon, T. A. C., Radford, A. N., Davidson, I. K., Barnes, K., McCloskey, K., Nedelec, S. L., Meekan, M. G., McCormick, M. I., & Simpson, S. D. (2019). Acoustic enrichment can enhance fish community development on degraded coral reef habitat. *Nature Communications*, 10(1), 5414. https://doi.org/10.1038/s41467-019-13186-2 |

---

**Mariphony Ecosystem:** [`mariphony-spec`](https://github.com/Mariphony/mariphony-spec) · [`mariphony-physics`](https://github.com/Mariphony/mariphony-physics) · [`mariphony-vault`](https://github.com/Mariphony/mariphony-vault) · [`mariphony-ai`](https://github.com/Mariphony/mariphony-ai) · [`mariphony-twin`](https://github.com/Mariphony/mariphony-twin) · [**`mariphony-policy`**](https://github.com/Mariphony/mariphony-policy) · [`mariphony-hw`](https://github.com/Mariphony/mariphony-hw) · [`mariphony-studio`](https://github.com/Mariphony/mariphony-studio) · [Apache-2.0](LICENSE)
