#!/usr/bin/env python3
# Check of the k_T hard parts with the Dirac amplitude of arXiv:1309.7337, Eqs. (2.8)-(2.10), and the projections
# of Eqs. (3.8)-(3.10):
#   1. octet Gamma_8 (Eq. (3.35)) against (B18), for 3S1, 1S0, 3PJ
#   2. boost invariance
#   3. singlet 3S1 against (B2a); open c cbar pairs for k1 -> 0 against open_charm/
#   4. the collinear limit (angular average of Gamma_8/k1^2) against (B19), i.e. color_octet/
#   5, 6. the C++ hard parts of ccbar_kt and jpsi_octet_kt
# Light-cone vectors (a+, a-, ax, ay), a.b = a+ b- + a- b+ - a_T.b_T.
# Usage (from the repository root, after building): python3 kt_factorization/check_hard_parts.py
import os, subprocess
import numpy as np
rng = np.random.default_rng(1)
m = 1.5

# Dirac matrices
I2, Z2 = np.eye(2), np.zeros((2, 2))
sx, sy, sz = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])
g0 = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
g1, g2, g3 = [np.block([[Z2, s], [-s, Z2]]).astype(complex) for s in (sx, sy, sz)]
g5 = 1j * g0 @ g1 @ g2 @ g3
gp, gm = (g0 + g3) / np.sqrt(2), (g0 - g3) / np.sqrt(2)
ONE = np.eye(4)


def vec(plus, minus, x, y):
    return np.array([plus, minus, x, y], dtype=complex)

def slash(a):
    return gp * a[1] + gm * a[0] - g1 * a[2] - g2 * a[3]

def dot(a, b):
    return a[0] * b[1] + a[1] * b[0] - a[2] * b[2] - a[3] * b[3]

def onshell(plus, x, y, mass):
    return vec(plus, (x * x + y * y + mass * mass) / (2 * plus), x, y)

def d(a, b):              # transverse dot product
    return a[0] * b[0] + a[1] * b[1]


# Amplitude, Eqs. (2.9): quark Q, antiquark Qb, gluon k1 from the proton, k to the quark from the target
def Tqq(Q, Qb, k1, k):
    a = Q - vec(0, 0, *k)
    b = a - vec(0, 0, *k1)
    den = 2 * Qb[0] * (a[2]**2 + a[3]**2 + m * m) + 2 * Q[0] * (b[2]**2 + b[3]**2 + m * m)
    return gp @ (slash(a) + m * ONE) @ gm @ (slash(b) + m * ONE) @ gp / den

def Tg(p, k1):            # Lipatov vertex over p^2
    k12 = d(k1, k1)
    CL = vec(p[0] - k12 / p[1], ((p[2] - k1[0])**2 + (p[3] - k1[1])**2) / p[0] - p[1], p[2] - 2 * k1[0], p[3] - 2 * k1[1])
    return slash(CL) / dot(p, p)


# Quarkonium: Q = p/2 + q, Qb = p/2 - q, spin projector of Eq. (3.10)
def polarizations(p, M):
    """the three polarization vectors of a vector particle with momentum p and mass M"""
    E, pv = ((p[0] + p[1]) / np.sqrt(2)).real, np.array([p[2], p[3], (p[0] - p[1]) / np.sqrt(2)]).real
    eps = []
    for n in np.eye(3):                     # rest-frame vector (0, n) boosted to p
        e0, ev = pv @ n / M, n + (pv @ n) / (M * (E + M)) * pv
        eps.append(vec((e0 + ev[2]) / np.sqrt(2), (e0 - ev[2]) / np.sqrt(2), ev[0], ev[1]))
    return eps

def F(p, q, k1, k, spin, octet):
    """Tr[Pi T]: amplitude projected on the spin matrix spin; the singlet has only T_qq"""
    Pi = (slash(p / 2 - q) - m * ONE) @ spin @ (slash(p / 2 + q) + m * ONE) / np.sqrt(8 * m**3)
    T = Tqq(p / 2 + q, p / 2 - q, k1, k)
    if octet:
        T = T + Tg(p, k1)
    return np.trace(Pi @ T)

def Gamma8(state, pT, k1, k, pplus=7.3):
    p = onshell(pplus, pT[0], pT[1], 2 * m)
    q0 = vec(0, 0, 0, 0)
    eps = polarizations(p, 2 * m)
    if state == "1S0":
        return abs(F(p, q0, k1, k, g5, True))**2
    if state == "3S1":
        return sum(abs(F(p, q0, k1, k, slash(np.conj(e)), True))**2 for e in eps) / 3
    # 3PJ: (1/9) sum over spin and orbital polarizations of |e_orb* . dF/dq|^2 (derivative at q = 0)
    h, tot = 1e-5, 0
    for es in eps:
        dF = np.array([(F(p, h * u, k1, k, slash(np.conj(es)), True) - F(p, -h * u, k1, k, slash(np.conj(es)), True)) / (2 * h)
                       for u in np.eye(4)])
        tot += sum(abs(np.conj(eo) @ dF)**2 for eo in eps)
    return tot / 9


# Formulas in octet_kt.cpp: Gamma_8 (B18) (here times k1^2) and its collinear limit (B19) (color_octet/dipoles.cpp)
def B18(state, pT, k1, k):
    q = (pT[0] - k1[0], pT[1] - k1[1])
    l = (k[0] - q[0] / 2, k[1] - q[1] / 2)
    k12, l2, m2 = d(k1, k1), d(l, l), m * m
    X = l2 + k12 / 4 + m2
    kl, pl, pk = d(k1, l), d(q, l), d(k1, pT)
    A = k12 * l2 - kl * kl
    B = k12 * pl + 4 * m2 * kl
    if state == "3S1":
        P2 = d(pT, pT)
        return (2 * k12 * (d(q, q) + 4 * m2) / (3 * m**3 * (P2 + 4 * m2)) - 4 * k12 * (d(q, q) + pk + 4 * m2) / (3 * m * X * (P2 + 4 * m2))
                + k12 * (k12 + 4 * m2) / (6 * m * X * X))
    if state == "1S0":
        return 2 * A / (m * X * X)
    if state == "3P0":
        return 2 * kl**2 / (3 * m**3 * X**2) + 2 * kl * B / (3 * m**3 * X**3) + B**2 / (6 * m**3 * X**4)
    if state == "3P1":
        return (4 * A / (3 * m**3) * (1 / X**2 - 2 * m2 / X**3)
                + (k12**2 * l2 + k12 * (pl * d((pT[0] - 3 * k1[0], pT[1] - 3 * k1[1]), l) + 4 * m2 * l2) - 4 * m2 * kl**2) / (3 * m * X**4))
    if state == "3P2":
        return (4 * kl**2 / (15 * m**3 * X**2) + 4 * kl * (k12 * pl - 2 * m2 * kl) / (15 * m**3 * X**3)
                + (k12**2 * (pl**2 + 3 * m2 * l2) + k12 * m2 * (pl * d((3 * pT[0] - k1[0], 3 * pT[1] - k1[1]), l) + 12 * m2 * l2)
                   + 4 * m**4 * kl**2) / (15 * m**3 * X**4))
    if state == "3PJ":
        return ((4 * k12 * l2 - 2 * kl**2) / (9 * m**3 * X**2) + (2 * k12 * kl * pl - 8 * m2 * A) / (9 * m**3 * X**3)
                + k12 * (k12 + 4 * m2) * (pl**2 + 4 * m2 * l2) / (18 * m**3 * X**4))
    if state == "1P1":
        return ((pk**2 - k12 * d(pT, pT)) / (6 * m**3 * X**2) + 2 * pl * (k12 * d(pT, l) - kl * pk) / (3 * m**3 * X**3)
                - 2 * A * (pl**2 + 4 * m2 * l2) / (3 * m**3 * X**4))

def B19(state, pT, k):
    l = (k[0] - pT[0] / 2, k[1] - pT[1] / 2)
    l2, m2 = d(l, l), m * m
    X = l2 + m2
    if state == "3S1": return 2 / (3 * m**3) * (1 - m2 / X)**2
    if state == "1S0": return l2 / (m * X * X)
    if state == "3PJ": return l2 / (3 * m**3 * X**2) * (1 - 4 * m2 / (3 * X) + 2 * m2 / 3 * (4 * m2 + d(pT, l)**2 / l2) / X**2)


def angular_average(f, k1=1e-3):
    """<f(k1)> over the direction of k1, divided by k1^2"""
    th = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    return np.mean([f((k1 * np.cos(t), k1 * np.sin(t))) for t in th]) / k1**2


print("1. Octet Gamma_8, amplitude / (B18):")
for state in ["3S1", "1S0", "3PJ"]:
    r = []
    for _ in range(6):
        pT, k1, k = rng.normal(0, 3, 2), rng.normal(0, 2, 2), rng.normal(0, 3, 2)
        r.append(Gamma8(state, pT, k1, k) / B18(state, pT, k1, k))
    print(f"   {state}: " + " ".join(f"{x:.6f}" for x in r))
pT, k1, k = rng.normal(0, 3, 2), rng.normal(0, 2, 2), rng.normal(0, 3, 2)
G = {s: B18(s, pT, k1, k) for s in ["3P0", "3P1", "3P2", "3PJ"]}
print("   (9 G(3PJ) - G(3P0) - 3 G(3P1) - 5 G(3P2)) / G(3PJ) =", (9 * G["3PJ"] - G["3P0"] - 3 * G["3P1"] - 5 * G["3P2"]) / G["3PJ"])

print("2. Boost invariance, 3S1 octet at p+ = 7.3 / p+ = 0.4:", Gamma8("3S1", pT, k1, k, 7.3) / Gamma8("3S1", pT, k1, k, 0.4))

# 3a. Singlet 3S1: W(k, k') = sum_pol F(k) F*(k'). (B2a) leaves out terms independent of k or k', which cancel in
# the mixed difference W(a, c) - W(a, d) - W(b, c) + W(b, d)
def W_amp(pT, k1, k, kp):
    p = onshell(7.3, pT[0], pT[1], 2 * m)
    q0 = vec(0, 0, 0, 0)
    return sum(F(p, q0, k1, k, slash(np.conj(e)), False) * np.conj(F(p, q0, k1, kp, slash(np.conj(e)), False))
               for e in polarizations(p, 2 * m)).real / 3

def W_B2a(pT, k1, k, kp):
    q = (pT[0] - k1[0], pT[1] - k1[1])
    l, lp = (k[0] - q[0] / 2, k[1] - q[1] / 2), (kp[0] - q[0] / 2, kp[1] - q[1] / 2)
    k12 = d(k1, k1)
    return k12 * (k12 + 4 * m * m) / (6 * m * (d(l, l) + k12 / 4 + m * m) * (d(lp, lp) + k12 / 4 + m * m))

print("3a. Singlet 3S1, amplitude / (B2a), mixed difference:", end="")
for _ in range(4):
    pT, k1 = rng.normal(0, 3, 2), rng.normal(0, 2, 2)
    a, b, c, e = [rng.normal(0, 3, 2) for _ in range(4)]
    mixed = lambda W: W(pT, k1, a, c) - W(pT, k1, a, e) - W(pT, k1, b, c) + W(pT, k1, b, e)
    print(f" {mixed(W_amp) / mixed(W_B2a):.6f}", end="")
print()

# 3b. Open pairs: Xi of FW Eq. (2), quark z P + kappa, antiquark (1-z) P - kappa, k to the quark
def Xi(P, kap, z, k1, k, pplus=5.1):
    Q = onshell(z * pplus, z * P[0] + kap[0], z * P[1] + kap[1], m)
    Qb = onshell((1 - z) * pplus, (1 - z) * P[0] - kap[0], (1 - z) * P[1] - kap[1], m)
    T = Tqq(Q, Qb, k1, k) + Tg(Q + Qb, k1)
    return np.trace((slash(Q) + m * ONE) @ T @ (slash(Qb) - m * ONE) @ g0 @ T.conj().T @ g0).real

def Xi_collinear(P, kap, z, k):
    """open_charm/integrand.cpp: Xi/(z(1-z)), k to the antiquark"""
    D2 = d(kap, kap) + m * m
    a = ((1 - z) * P[0] - kap[0] - k[0], (1 - z) * P[1] - kap[1] - k[1])
    A2 = d(a, a) + m * m
    v = (a[0] / A2 + kap[0] / D2, a[1] / A2 + kap[1] / D2)
    return 8 * ((z * z + (1 - z)**2) * d(v, v) + m * m * (1 / A2 - 1 / D2)**2) / (z * (1 - z))

print("3b. Open pairs, <Xi(k1)>/k1^2 at k1 -> 0 / open_charm/, should be [z(1-z)]^2:")
for _ in range(5):
    P, kap, k, z = rng.normal(0, 3, 2), rng.normal(0, 2, 2), rng.normal(0, 3, 2), rng.uniform(0.1, 0.9)
    avg = angular_average(lambda k1: Xi(P, kap, z, k1, (P[0] - k[0], P[1] - k[1])))
    print(f"   z = {z:.3f}: {avg / Xi_collinear(P, kap, z, k) / (z * (1 - z))**2:.6f}")
P, kap, k1 = rng.normal(0, 3, 2), rng.normal(0, 2, 2), rng.normal(0, 2, 2)
print("   no target (k = 0, P = k1):", Xi(k1, kap, 0.3, k1, (0, 0)), " vs with target", Xi(P, kap, 0.3, k1, (0.5, 0.2)))

print("4. Collinear limit, <Gamma_8>/k1^2 at k1 -> 0 / (B19):")
for state in ["3S1", "1S0", "3PJ"]:
    pT, k = rng.normal(0, 3, 2), rng.normal(0, 3, 2)
    print(f"   {state}: {angular_average(lambda k1: B18(state, pT, k1, k)) / B19(state, pT, k):.6f}")

# 5, 6. C++ hard parts at the fixed kinematics of their "test" mode
if os.path.exists("build/bin/ccbar_kt"):
    cpp = float(subprocess.run(["build/bin/ccbar_kt", "test"], capture_output=True, text=True).stdout)
    print("5. ccbar_kt Xi / Python:", cpp / Xi((2.1, 0), (0.7, -0.4), 0.3, (0.9, 0.35), (1.3, -0.6)))
if os.path.exists("build/bin/jpsi_octet_kt"):
    cpp = [float(a) for a in subprocess.run(["build/bin/jpsi_octet_kt", "test"], capture_output=True, text=True).stdout.split()]
    names = ["3S1", "3P0", "3P1", "3P2", "3PJ", "1S0", "1P1"]
    py = [B18(s, (2.3, 0), (0.8, -0.45), (1.1, 0.6)) / (0.8**2 + 0.45**2) for s in names]
    print("6. jpsi_octet_kt Gamma_8/k1^2 / (B18):", " ".join(f"{s} {a / b:.10f}" for s, a, b in zip(names, cpp, py)))
