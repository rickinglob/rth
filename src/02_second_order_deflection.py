"""Second-order light deflection: alpha = c1 (m/b) + c2 (m/b)^2 + ...
for Schwarzschild and the exponential (index) metric (Section 4.2)."""
import mpmath as mp
mp.mp.dps = 30

def integral(F, u0):
    """2*int_0^u0 du / sqrt(F(u)) via u = u0 (1 - s^2), removing the endpoint singularity."""
    dF = mp.diff(F, u0)
    lim = 4 * u0 / mp.sqrt(-dF * u0)
    def f(s):
        if s < mp.mpf(10) ** -12:
            return lim
        return 4 * u0 * s / mp.sqrt(F(u0 * (1 - s**2)))
    return mp.quad(f, [0, 1])

def defl_index(eps):      # (du/dphi)^2 = exp(4 m u)/b^2 - u^2 ; b = 1, m = eps
    F = lambda u: mp.e ** (4 * eps * u) - u**2
    u0 = mp.findroot(F, 1 - 2 * eps)
    return integral(F, u0) - mp.pi

def defl_schw(eps):       # (du/dphi)^2 = 1/b^2 - u^2 (1 - 2 m u)
    F = lambda u: 1 - u**2 * (1 - 2 * eps * u)
    u0 = mp.findroot(F, 1 - eps)
    return integral(F, u0) - mp.pi

def coeffs(fn):
    xs = [mp.mpf(k) / 1000 for k in (1, 2, 3, 4)]
    ys = [fn(x) for x in xs]
    A = mp.matrix([[x**k for k in (1, 2, 3, 4)] for x in xs])
    return mp.lu_solve(A, mp.matrix(ys))

cs, ce = coeffs(defl_schw), coeffs(defl_index)
print("Schwarzschild coefficients:", [mp.nstr(v, 8) for v in cs], " 15*pi/4 =", mp.nstr(15 * mp.pi / 4, 8))
print("Index-metric coefficients :", [mp.nstr(v, 8) for v in ce], " 4*pi    =", mp.nstr(4 * mp.pi, 8))

x = 1476.625 / 6.957e8                       # GM/c^2 / R_sun at the solar limb
microas = 180 / mp.pi * 3600 * 1e6
print("solar limb m/b = %.3e: second order GR = %.2f uas, index = %.2f uas, difference = %.2f uas"
      % (x, cs[1] * x**2 * microas, ce[1] * x**2 * microas, (ce[1] - cs[1]) * x**2 * microas))
