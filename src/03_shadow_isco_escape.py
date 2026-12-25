"""Photon sphere, shadow, ISCO and escape cones for Schwarzschild and the index metric
(Sections 4.2 and 4.4).  Index metric: ds^2 = -e^{-2m/r} dt^2 + e^{2m/r}(dr^2 + r^2 dOmega^2),
areal radius R = r e^{m/r}.  Units: m = GM/c^2 = 1."""
import csv, numpy as np
from scipy.optimize import brentq, minimize_scalar

bc_s = 3 * np.sqrt(3)       # Schwarzschild critical impact parameter
bc_e = 2 * np.e             # index metric: min_r r e^{2/r} = 2e at r = 2
print("shadow critical impact parameter: Schwarzschild %.4f, index %.4f, ratio-1 = %.4f"
      % (bc_s, bc_e, bc_e / bc_s - 1))
print("photon-sphere areal radius: Schwarzschild 3.000, index %.4f" % (2 * np.exp(0.5)))
print("throat (minimum areal radius) of the index metric: e = %.4f at r = 1" % np.e)

# ISCO of the index metric
def L2(r):
    A = lambda r: np.exp(-2 / r); dA = lambda r: 2 / r**2 * np.exp(-2 / r)
    R = lambda r: r * np.exp(1 / r); dR = lambda r: np.exp(1 / r) * (1 - 1 / r)
    Om2 = dA(r) / (2 * R(r) * dR(r))
    return R(r) ** 4 * Om2 / (A(r) - R(r) ** 2 * Om2)
res = minimize_scalar(L2, bounds=(2.05, 30), method="bounded")
print("ISCO areal radius: Schwarzschild 6.000, index %.3f (r = %.3f)" % (res.x * np.exp(1 / res.x), res.x))

# Escape cone half-angle (deg) from the outward direction, versus areal emission radius R
rows = []
for R in [2.01, 2.03, 2.05, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.5, 4.0]:
    b = R / np.sqrt(1 - 2 / R)
    ang = 90.0 if R >= 3 else np.degrees(np.arcsin(min(1, bc_s / b)))
    rows.append(["Schwarzschild", R, round(float(ang), 1)])
for R in [2.72, 2.75, 2.8, 2.9, 3.0, 3.1, 3.2, 3.297, 3.5, 4.0]:
    r = brentq(lambda r: r * np.exp(1 / r) - R, 1.0, 50)
    b = r * np.exp(2 / r)
    ang = 90.0 if R >= 3.297 else np.degrees(np.arcsin(min(1, bc_e / b)))
    rows.append(["Index model", R, round(float(ang), 1)])
with open("../data/escape_cone.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["model", "areal_radius_GM_c2", "cone_half_angle_deg"]); w.writerows(rows)
for r_ in rows:
    print(r_)

# Redshift factor of an escaping photon in Schwarzschild: sqrt(1 - 2m/R)
for R in [6.0, 3.0, 2.5, 2.1, 2.01]:
    print("R = %.2f  observed energy fraction %.2f" % (R, np.sqrt(1 - 2 / R)))
