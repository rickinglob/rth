# Time Is Relative to the Measured Speed of Light — code and data

Scripts and outputs for the manuscript *"Time Is Relative to the Measured Speed of Light:
A Testable Hypothesis with Evidence from Clocks, Light Delay and Black-Hole Shadows"*.
Every computed number in the paper is produced here.

## Quick start

```bash
pip install -r requirements.txt
./run_all.sh            # runs all scripts, prints results, writes results/*.txt and data/*.csv
```

Tested with Python 3.12, NumPy, SciPy, mpmath and SymPy (see `requirements.txt`). Run time: under two minutes.

## What each script computes

| Script | Paper section | Output |
|---|---|---|
| `src/01_first_order_tests.py` | 2.1, 4.1, 4.5 | Solar-limb deflection (1.751″), Shapiro round-trip delay (≈282 µs), GPS clock terms (−7.1, +45.7, net +38.5 µs/day), Pound–Rebka gh/c², clock–light-speed exponent 0.499995 ± 0.000006, body table (`data/time_light_speed_bodies.csv`) |
| `src/02_second_order_deflection.py` | 4.2 | Deflection series coefficients: GR 15π/4 = 11.781, index metric 4π = 12.566; solar-limb difference 0.73 µas |
| `src/03_shadow_isco_escape.py` | 4.2, 4.4 | Shadow critical impact parameter (5.196 vs 5.437 GM/c²), photon sphere, ISCO, throat, escape-cone table (`data/escape_cone.csv`) |
| `src/04_eht_comparison.py` | 4.3 | Predicted δ = +0.046; distance to each EHT measurement in σ; Sgr A* diameters (`data/eht_comparison.csv`) |
| `src/05_einstein_tensor.py` | 4.6 | Symbolic Einstein tensor of the exponential metric, G^t_t = G^θ_θ = −G^r_r = m²e^(−2m/r)/r⁴, and the check □_g U = 0 for U = m/r |
| `src/06_void_light_speed.py` | 4.7 | Potential differences of voids, light-speed differences, time saved (`data/voids.csv`); Sachs–Wolfe estimate |

`results/` holds the printed output of each script (the expected output).

## Inputs and assumptions

- Constants: CODATA/IAU values in `src/constants.py`. Cosmology: H₀ = 67.4 km/s/Mpc, Ω_m = 0.31.
- Shapiro delay: Earth–Sun–probe geometry with the probe at 8.43 AU and closest approach 1.6 R☉; formula
  Δt = (4GM/c³)[ln(4 r₁r₂/b²) + 1].
- GPS: circular orbit radius 26,560 km, ground clock on the equator (Earth rotation included).
- EHT δ values are as reported in EHT Sgr A* Paper VI (and as quoted there for M87*). The "alternative analysis"
  rows come from a secondary compilation; take them from the original papers before reuse.
- Void estimates use an uncompensated-sphere approximation and are upper bounds.
- The Mercury perihelion value in the paper follows from β = γ = 1 and is **not** integrated here.

## Data files

| File | Columns |
|---|---|
| `data/time_light_speed_bodies.csv` | body, U = GM/(rc²), light-speed deficit 1−v/c, same in km/s, clock-rate deficit |
| `data/escape_cone.csv` | model, areal emission radius (GM/c²), escape-cone half-angle (degrees) |
| `data/eht_comparison.csv` | measurement, δ, error minus/plus, distance from prediction in σ (one-sided and symmetric) |
| `data/voids.csv` | void radius (Mpc), δ, ΔU, fractional light-speed excess, km/s, years saved |

## Licence

Code: MIT (see `LICENSE`). Data files: CC BY 4.0. Change these before publishing if your journal or
institution requires otherwise.

## Citation

See `CITATION.cff`. Replace the placeholders (author, repository URL, DOI) when you deposit the repository,
for example on Zenodo (to obtain a DOI) or GitHub.

## Use of AI tools

The calculations and scripts were developed with the assistance of an AI system (Claude, Anthropic). The
author is responsible for the content.
