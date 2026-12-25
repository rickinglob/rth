"""Symbolic Einstein tensor of the exponential metric and check of the ghost-scalar
field equation (Section 4.6).  Requires sympy."""
import sympy as sp
t, r, th, ph, m = sp.symbols("t r theta phi m", positive=True)
x = [t, r, th, ph]
A, B = sp.exp(-2 * m / r), sp.exp(2 * m / r)
g = sp.diag(-A, B, B * r**2, B * r**2 * sp.sin(th) ** 2)
gi = g.inv()
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(4)) / 2
         for c in range(4)] for b in range(4)] for a in range(4)]
Ric = sp.zeros(4, 4)
for b in range(4):
    for c in range(4):
        Ric[b, c] = (sum(sp.diff(Gam[a][b][c], x[a]) for a in range(4))
                     - sum(sp.diff(Gam[a][b][a], x[c]) for a in range(4))
                     + sum(Gam[a][a][d] * Gam[d][b][c] for a in range(4) for d in range(4))
                     - sum(Gam[a][c][d] * Gam[d][b][a] for a in range(4) for d in range(4)))
Ric = sp.simplify(Ric)
Rs = sp.simplify(sum(gi[a, a] * Ric[a, a] for a in range(4)))
Ein = sp.simplify(Ric - Rs * g / 2)
mixed = [sp.simplify(gi[a, a] * Ein[a, a]) for a in range(4)]
print("G^t_t   =", mixed[0]); print("G^r_r   =", mixed[1]); print("G^th_th =", mixed[2]); print("R       =", Rs)
print("G^t_t - G^th_th =", sp.simplify(mixed[0] - mixed[2]), "; G^t_t + G^r_r =", sp.simplify(mixed[0] + mixed[1]))

# Scalar U = m/r: check (1/sqrt(-g)) d_r( sqrt(-g) g^rr U' ) = 0 and G^t_t = -2 * ( -1/2 g^rr U'^2 )
U = m / r
sqrtg = sp.exp(2 * m / r) * r**2        # sqrt(-g)/sin(theta)
box = sp.simplify(sp.diff(sqrtg * gi[1, 1] * sp.diff(U, r), r) / sqrtg)
print("box_g U =", box)
print("G^t_t - g^rr U'^2 =", sp.simplify(mixed[0] - gi[1, 1] * sp.diff(U, r) ** 2))
