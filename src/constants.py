"""Physical constants and shared helpers (SI units unless noted)."""
import numpy as np

G = 6.67430e-11            # m^3 kg^-1 s^-2
c = 299792458.0            # m/s
GM_SUN = 1.32712440018e20  # m^3 s^-2
R_SUN = 6.957e8            # m
AU = 1.495978707e11        # m
M_EARTH_GM = 3.986004418e14
R_EARTH = 6.378137e6
ARCSEC = 180.0 / np.pi * 3600.0          # rad -> arcsec
MICROARCSEC = ARCSEC * 1e6               # rad -> micro-arcsec
MPC = 3.0856775814913673e22              # m
H0 = 67.4e3 / MPC                        # s^-1 (Planck-like)
OMEGA_M = 0.31
YEAR = 3.15576e7                         # s

def gm_over_c2(gm):
    """Gravitational radius GM/c^2 in metres."""
    return gm / c**2
