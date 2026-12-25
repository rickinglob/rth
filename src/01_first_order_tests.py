"""First-order tests: deflection, Shapiro delay, GPS clocks, Pound-Rebka,
time-light-speed relation and its exponent (Sections 2.1, 4.1, 4.5)."""
import csv, numpy as np
from constants import *

out = {}
m_sun = gm_over_c2(GM_SUN)
out["GM_sun/c^2 [m]"] = m_sun

# Light deflection at the solar limb (index n = exp(2U), first order: 4 GM / c^2 b)
out["deflection at limb [arcsec]"] = 4 * m_sun / R_SUN * ARCSEC

# Shapiro round-trip delay, Earth - Sun - probe at 8.43 AU, closest approach 1.6 R_sun
r1, r2, b = 1.0 * AU, 8.43 * AU, 1.6 * R_SUN
dt = 4 * GM_SUN / c**3 * (np.log(4 * r1 * r2 / b**2) + 1)
out["Shapiro round trip [microsec]"] = dt * 1e6

# Pound-Rebka, 22.5 m
out["g h / c^2 (22.5 m)"] = 9.80665 * 22.5 / c**2

# GPS clock rates (circular orbit r = 26,560 km, ground clock on equator)
r_gps = 2.6560e7
we = 7.2921159e-5
v = np.sqrt(M_EARTH_GM / r_gps)
day = 86400.0
sr = -0.5 * ((v**2 - (we * R_EARTH) ** 2) / c**2) * day * 1e6
gr = M_EARTH_GM / c**2 * (1 / R_EARTH - 1 / r_gps) * day * 1e6
out["GPS speed term [microsec/day]"] = sr
out["GPS gravitational term [microsec/day]"] = gr
out["GPS net [microsec/day]"] = sr + gr

# Time - light-speed relation: dtau/dt = (v/c)^(1/(1+gamma_PPN)); Cassini: gamma-1 = (2.1 +/- 2.3)e-5
g1, dg = 2.1e-5, 2.3e-5
out["exponent 1/(1+gamma)"] = 1 / (2 + g1)
out["exponent uncertainty"] = dg / 4

# Body table: U, coordinate light-speed deficit 1 - exp(-2U), clock deficit 1 - exp(-U)
bodies = [
    ("Earth surface", 3.986004418e14, 6.371e6),
    ("Sun surface", GM_SUN, R_SUN),
    ("White dwarf (0.6 Msun, 8.8e6 m)", 0.6 * GM_SUN, 8.8e6),
    ("Neutron star (1.4 Msun, 12 km)", 1.4 * GM_SUN, 1.2e4),
]
rows = []
for name, gm, r in bodies:
    U = gm / (r * c**2)
    rows.append([name, U, 1 - np.exp(-2 * U), (1 - np.exp(-2 * U)) * c / 1e3, 1 - np.exp(-U)])
with open("../data/time_light_speed_bodies.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["body", "U", "light_speed_deficit", "light_speed_deficit_km_s", "clock_rate_deficit"])
    w.writerows(rows)

for k, val in out.items():
    print(f"{k:42s} {val:.6g}")
print()
for r_ in rows:
    print(f"{r_[0]:34s} U={r_[1]:.2e}  1-v/c={r_[2]:.2e} ({r_[3]:.3g} km/s)  1-clock={r_[4]:.2e}")
