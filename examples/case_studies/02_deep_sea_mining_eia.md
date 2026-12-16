# Case Study 02: Deep-Sea Mining Multi-Taxa EIA (Williams et al., 2022)

- **Scenario:** `ccz-nodule-mining-2km` (2 km horizontal range)
- **Overall Rulebook 2026.1 Status:** **FAIL**
- **Communication-Space Masking Loss:** `100.0%`
- **Failing Groups (8/8):** `low_frequency_cetacean`, `mid_frequency_cetacean`, `high_frequency_cetacean`, `ziphiidae`, `teleost_swim_bladder`, `teleost_no_swim_bladder`, `benthic_invertebrate`, `pelagic_larvae`

## NMFS 2024 v3.0 & Southall 2019 Weighted SEL_24h Margins

| Standard | Group | Weighted SEL_24h (dB) | Injury Limit (dB) | Margin (dB) | Status |
| :--- | :--- | ---: | ---: | ---: | :--- |
| `nmfs_2024_v3` | `LF` | `184.51` | `197.0` | `+12.49` | **CAUTION** |
| `nmfs_2024_v3` | `HF` | `171.97` | `201.0` | `+29.03` | **PASS** |
| `nmfs_2024_v3` | `VHF` | `157.82` | `181.0` | `+23.18` | **PASS** |
| `nmfs_2024_v3` | `PCW` | `176.97` | `195.0` | `+18.03` | **CAUTION** |
| `nmfs_2024_v3` | `OCW` | `169.73` | `199.0` | `+29.27` | **PASS** |
| `southall_2019` | `LF` | `184.16` | `199.0` | `+14.84` | **CAUTION** |
| `southall_2019` | `HF` | `157.77` | `198.0` | `+40.23` | **PASS** |
| `southall_2019` | `VHF` | `152.54` | `173.0` | `+20.46` | **PASS** |
| `southall_2019` | `PCW` | `175.12` | `201.0` | `+25.88` | **PASS** |
| `southall_2019` | `OCW` | `175.12` | `219.0` | `+43.88` | **PASS** |

**References:** Williams et al. (2022), *Science*, 377(6602), 157-158 (https://doi.org/10.1126/science.abo2804); Popper & Hawkins (2018), *JASA*, 143(1), 470-488 (https://doi.org/10.1121/1.5021594).
