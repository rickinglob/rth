"""Potential differences between regions and the resulting light-speed differences (Section 4.7)."""
import csv, numpy as np
from constants import *
RH = c / H0 / MPC          # Hubble radius in Mpc
print("Hubble radius %.0f Mpc" % RH)
rows = []
for R, d in [(30, -0.3), (100, -0.3), (300, -0.2)]:
    dU = 0.75 * OMEGA_M * d * (R / RH) ** 2           # uncompensated-sphere estimate (upper bound)
    dv = 2 * abs(dU)                                   # light faster by e^{2 dU} - 1 ~ 2|dU|
    t_cross = R * MPC / c / YEAR                       # years to cross one radius
    rows.append([R, d, dU, dv, dv * c / 1e3, dv * t_cross])
    print("void R=%3d Mpc delta=%.1f: dU=%.1e  faster by %.1e (%.1f km/s)  saves %.0f yr over %.2e yr"
          % (R, d, dU, dv, dv * c / 1e3, dv * t_cross, t_cross))
with open("../data/voids.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["radius_Mpc", "delta", "dU", "light_faster_by", "km_per_s", "years_saved_crossing_one_radius"])
    w.writerows(rows)
print("CMB: rms dT/T = 1.1e-5  ->  |Phi|/c^2 ~ %.1e  (Sachs-Wolfe, dT/T = Phi/3c^2)" % (3 * 1.1e-5))
print("cosmic potential at the centre of a uniform sphere of radius c/H0: %.3f" % (0.75 * OMEGA_M))
