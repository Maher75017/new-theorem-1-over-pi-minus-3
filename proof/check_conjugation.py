"""Exact checks (SymPy) for the link between the proofs of A and A-half.

The operator M2 of the proof of A-half (note/proof_log.tex) is the operator L2 of the proof
of A (note/proof_pi.tex) conjugated by z^(1/2):  M2 Y = 2 z^(1/2) L2(z^(-1/2) Y).
Hence the algebraic solutions of A-half are K = (1/2) z^(1/2) H1 and P = -(1/2) z^(1/2) H2,
and their Wronskian is -(z/4) times that of H1, H2.

Requires: sympy.   Usage:  python3 check_conjugation.py   (a few seconds)
"""
import sympy as sp

ok_all = True
def check(label, cond):
    global ok_all
    ok_all &= bool(cond)
    print(("OK   " if cond else "FAIL ") + label)

z = sp.symbols("z", positive=True)
f = sp.Function("f")(z)
th = lambda g: z*sp.diff(g, z)

def L2(y):   # -7t(2t+1) + 6z(15t^2+73t+73) + 24z^2(7t^2+29t+28) + 32z^3(t+2)(2t+3), t = z d/dz
    return (-7*th(2*th(y) + y) + 6*z*(15*th(th(y)) + 73*th(y) + 73*y)
            + 24*z**2*(7*th(th(y)) + 29*th(y) + 28*y) + 32*z**3*(th(2*th(y) + 3*y) + 2*(2*th(y) + 3*y)))

def M2(y):   # -14t(2t-1) + 3z(60t^2+232t+161) + 12z^2(28t^2+88t+61) + 64z^3(t+1)(2t+3)
    return (-14*th(2*th(y) - y) + 3*z*(60*th(th(y)) + 232*th(y) + 161*y)
            + 12*z**2*(28*th(th(y)) + 88*th(y) + 61*y) + 64*z**3*(th(2*th(y) + 3*y) + (2*th(y) + 3*y)))

check("M2 Y = 2 z^(1/2) L2(z^(-1/2) Y) for a generic function Y",
      sp.simplify(sp.expand(M2(f) - 2*sp.sqrt(z)*L2(f/sp.sqrt(z)))) == 0)

s = sp.symbols("s", positive=True)          # on I = (0, 1/8): 0 < s = sqrt(1-8z) < 1
zs = (1 - s**2)/8
r1sq, r2sq = (3 - s)/(1 + s), (3 + s)/(1 - s)
rmsq, rpsq = (1 - s)*(3 - s)/8, (1 + s)*(3 + s)/8   # rho_-^2, rho_+^2
check("rho_-^2 = z r1^2", sp.simplify(rmsq - zs*r1sq) == 0)
check("rho_+^2 = z r2^2", sp.simplify(rpsq - zs*r2sq) == 0)
check("rho_-^2 rho_+^2 = z(1+z)", sp.simplify(rmsq*rpsq - zs*(1 + zs)) == 0)
# K = (9+6s-s^2)/(4s^5) rho_-, H1 = (9+6s-s^2)/(2s^5) r1: K/H1 = rho_-/(2 r1), whose square is z/4 (both positive on I)
check("(K/H1)^2 = z/4", sp.simplify(rmsq/(4*r1sq) - zs/4) == 0)
# P = (9-6s-s^2)/(4s^5) rho_+, H2 = (s^2+6s-9)/(2s^5) r2: P/H2 = -(rho_+/r2)/2 < 0, with (rho_+/r2)^2 = z
check("P/H2 = -(1/2) rho_+/r2 (sign of the rational parts)",
      sp.simplify(((9 - 6*s - s**2)/(4*s**5))/((s**2 + 6*s - 9)/(2*s**5)) + sp.Rational(1, 2)) == 0)
check("(rho_+/r2)^2 = z", sp.simplify(rpsq/r2sq - zs) == 0)
# Wronskians: W(K,P) = -(z/4) W(H1,H2), with W(H1,H2) = (4z+7) r1 r2/(2z(1+z)s^7) and r1 r2 = rho_- rho_+/z,
# must equal -(4z+7)/(8 s^7 rho_- rho_+); after cancelling, this is (rho_- rho_+)^2 = z(1+z), checked above.
rr = sp.symbols("rr", positive=True)        # rr = rho_- rho_+
lhs = -(zs/4)*(4*zs + 7)*(rr/zs)/(2*zs*(1 + zs)*s**7)
rhs = -(4*zs + 7)/(8*s**7*rr)
check("W(K,P) = -(z/4) W(H1,H2) = -(4z+7)/(8 s^7 rho_- rho_+)", sp.simplify((lhs - rhs).subs(rr, sp.sqrt(zs*(1 + zs)))) == 0)
print("ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED")
