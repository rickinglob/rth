"""Comparison of the predicted shadow deviation with EHT constraints (Section 4.3).
delta values are as reported in EHT Sgr A* Paper VI (and as quoted there for M87*);
the alternative-analysis values come from a secondary compilation (see paper)."""
import csv, numpy as np
pred = 2 * np.e / (3 * np.sqrt(3)) - 1
print("predicted delta = %.4f" % pred)
data = [   # name, delta, lower error (-), upper error (+)
    ("M87* (stellar-dynamics prior)", -0.01, 0.17, 0.17),
    ("Sgr A* VLTI prior", -0.08, 0.09, 0.09),
    ("Sgr A* Keck prior", -0.04, 0.10, 0.09),
    ("Sgr A* VLTI, alternative analysis", -0.17, 0.10, 0.11),
    ("Sgr A* Keck, alternative analysis", -0.13, 0.11, 0.11),
]
rows = []
for name, d, lo, hi in data:
    sigma = hi if pred > d else lo               # one-sided error toward the prediction
    sym = 0.5 * (lo + hi)
    rows.append([name, d, lo, hi, (pred - d) / sigma, (pred - d) / sym])
    print("%-36s delta=%+.2f  distance = %.2f sigma (one-sided), %.2f sigma (symmetric mean)"
          % (name, d, rows[-1][4], rows[-1][5]))
with open("../data/eht_comparison.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["measurement", "delta", "err_minus", "err_plus", "sigma_one_sided", "sigma_symmetric"])
    w.writerows(rows)
# Critical-curve diameters for Sgr A* (theta_g in micro-arcsec)
for lab, tg in [("VLTI", 5.125), ("Keck", 4.92)]:
    print("Sgr A* %s: diameter Schwarzschild %.1f uas, index %.1f uas"
          % (lab, 2 * 3 * np.sqrt(3) * tg, 2 * 2 * np.e * tg))
