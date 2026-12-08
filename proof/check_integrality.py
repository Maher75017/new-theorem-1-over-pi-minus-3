# Exact checks for the note "Arithmetic of the convergents" (Maher EL HMISSI, 8 December 2026), note/integrality.tex.
# Pure Python, exact integers and fractions; no floating point, pi is never used.
from fractions import Fraction as Fr
from math import comb, factorial, lcm

a = lambda n: 7*n*n + 17*n + 7
b = lambda n: 2*n*n*(2*n - 1)**2
cat = lambda m: comb(2*m, m) // (m + 1)

# --- sequences from the recurrence: p_{-1}=1, p_0=7, q_{-1}=0, q_0=1 ---
NB = 3000
pp, p, qp, q = 1, 7, 0, 1
Pi, Q, pi_int = [Fr(7)], [Fr(1)], True
for n in range(1, NB + 1):
    pp, p = p, a(n)*p + b(n)*pp
    qp, q = q, a(n)*q + b(n)*qp
    c = Fr(4**n, factorial(2*n + 1))
    Pi.append(p*c); Q.append(q*c)
    pi_int &= (4**n * p) % factorial(2*n + 1) == 0
R = [3*x + y for x, y in zip(Pi, Q)]
print(f"Theorem 1, Pi_n integer for n <= {NB}:", pi_int)
print("Remark, Pi_n even for 1 <= n <=", NB, ":", all(int(x) % 2 == 0 for x in Pi[1:]))
d, ok2, sharp = 1, True, []
for n in range(NB + 1):
    d = lcm(d, 2*n + 1)
    ok2 &= (d*R[n]).denominator == 1
    if n <= 1500 and R[n].denominator == d:
        sharp.append(n)
print(f"Theorem 2, d_n R_n integer for n <= {NB}:", ok2)
print("Remark, denominator of R_n equals d_n (n <= 1500) only for n in", sharp)

# --- truncated power series (integer part to z^500) ---
N = 500
def mul(f, g):
    h = [0]*(N + 1)
    for i, fi in enumerate(f):
        if fi:
            for j in range(N + 1 - i):
                h[i + j] += fi*g[j]
    return h
def inv(f):
    g = [Fr(0)]*(N + 1); g[0] = Fr(1, f[0])
    for n in range(1, N + 1):
        g[n] = -sum(f[k]*g[n - k] for k in range(1, n + 1)) / f[0]
    return g
def series_in(y, coef):              # sum_k coef(k) y^k, y = O(z)
    out, pw = [Fr(0)]*(N + 1), [Fr(1)] + [Fr(0)]*N
    for k in range(N + 1):
        ck = coef(k)
        if ck:
            out = [o + ck*x for o, x in zip(out, pw)]
        pw = mul(pw, y)
    return out

s    = [1] + [-2*cat(n - 1)*2**n for n in range(1, N + 1)]        # sqrt(1-8z)
invs = [comb(2*n, n)*2**n for n in range(N + 1)]                  # 1/sqrt(1-8z)
v    = [0] + [cat(n - 1)*2**(n - 1) for n in range(1, N + 1)]     # (1-s)/4
assert mul(s, s) == [1, -8] + [0]*(N - 1)
assert mul(s, invs) == [1] + [0]*N
assert all(4*v[n] == (1 if n == 0 else 0) - s[n] for n in range(N + 1))
S5 = invs
for _ in range(4):
    S5 = mul(S5, invs)
u = mul(v, v); C = [0]*(N + 1)                                    # C = (1-4v^2)^(-1/2)
for k in range(N//2, -1, -1):
    C = mul(C, u); C[0] += comb(2*k, k)
r1 = mul([1] + [2*x for x in v[1:]], C)                           # (1+2v) C
check = mul(mul(r1, r1), [2] + s[1:])                             # r1^2 (1+s) = 3-s ?
print("r1^2 (1+s) == 3 - s:", check == [2] + [-x for x in s[1:]])
H1 = mul(mul([7, 4 + 3*s[1]] + [3*x for x in s[2:]], S5), r1)    # (4+4z+3s) s^-5 r1
print(f"Theorem 1 (series of integer factors == Pi_n, n <= {N}):", all(H1[n] == Pi[n] for n in range(N + 1)))

# Lagrange formula: Pi_n = [v^n] (7+6v-24v^2-16v^3)(1-4v)^-4 (1-4v^2)^-1/2 (1-2v)^-(n+1)
def lagrange(n):
    tot = 0
    for i, ci in enumerate((7, 6, -24, -16)):
        for j in range(n - i + 1):
            for k in range((n - i - j)//2 + 1):
                l = n - i - j - 2*k
                tot += ci * comb(j + 3, 3)*4**j * comb(2*k, k) * comb(n + l, n)*2**l
    return tot
print("Lagrange formula == Pi_n for n <= 200:", all(lagrange(n) == Pi[n] for n in range(201)))

# Theorem 2 identity (rational arithmetic, to z^160)
N = 160
s, v, S5, r1, H1 = s[:N + 1], v[:N + 1], S5[:N + 1], r1[:N + 1], H1[:N + 1]
# Theorem 2 identity:
# sum R_n z^n = 18/(1-8z)^2 + 4 H1 arctan(y1) + 2(8+8z-6s) s^-5 sum_k (-w)^k/(2k+1)
rho = [Fr(x, 2) for x in [0] + r1[1:]]                            # (r1-1)/2
print("(r1-1)/2 has integer coefficients:", all(x.denominator == 1 for x in rho))
y1 = mul(rho, inv([1] + rho[1:]))                                 # (r1-1)/(r1+1)
w = mul(v, inv([1] + [-x for x in v[1:]]))                        # v/(1-v) = (1-s)/(3+s)
atan_y1 = series_in(y1, lambda k: Fr((-1)**((k - 1)//2), k) if k % 2 else 0)
T = series_in(w, lambda k: Fr((-1)**k, 2*k + 1))
K2 = mul([2*(8 - 6*s[0]), 2*(8 - 6*s[1])] + [-12*x for x in s[2:]], S5)
A4 = mul([4*x for x in H1], atan_y1); B2 = mul(K2, T)
rhs = [18*(n + 1)*8**n + A4[n] + B2[n] for n in range(N + 1)]
print(f"Theorem 2 identity for sum R_n z^n, n <= {N}:", all(rhs[n] == R[n] for n in range(N + 1)))

# --- A-half (the shift of A suggested by H. Cohen): a(n) = 28n^2 + 96n + 69, b(n) = 32n^2(2n+1)^2 ---
# Claim: X_n = 4^n p_{n-1}/(2n)! is an integer (n >= 0, p_{-1} = 1), because its generating function
#   sum X_n z^n = (4 + 16z - 3 sigma) sigma^-5 sqrt(1 - T) sqrt(1 - T/2),  sigma = sqrt(1-32z), T = sum C_{n-1} 8^n z^n,
# is a product of power series with integer coefficients.
ah = lambda n: 28*n*n + 96*n + 69
bh = lambda n: 32*n*n*(2*n + 1)**2
NH = 1500
pp, p, qp, q = 1, 69, 0, 1
ph, qh = [1, 69], [0, 1]                      # index n holds p_{n-1}, q_{n-1}
for n in range(1, NH):
    pp, p = p, ah(n)*p + bh(n)*pp
    qp, q = q, ah(n)*q + bh(n)*qp
    ph.append(p); qh.append(q)
X = [Fr(4**n * ph[n], factorial(2*n)) for n in range(NH + 1)]
print(f"A-half: 4^n p_(n-1)/(2n)! integer for n <= {NH}:", all(x.denominator == 1 for x in X), [int(x) for x in X[:5]])
N = 300
def sqrt1m4(y):                               # sqrt(1-4y) = 1 - 2 sum C_{k-1} y^k for y = O(z) with integer coefficients
    out, pw = [1] + [0]*N, [1] + [0]*N
    for k in range(1, N + 1):
        pw = mul(pw, y)
        if not any(pw):
            break
        out = [o - 2*cat(k - 1)*x for o, x in zip(out, pw)]
    return out
T8 = [0] + [cat(n - 1)*8**n for n in range(1, N + 1)]
sig = [1] + [-2*x for x in T8[1:]]
inv_sig = [comb(2*n, n)*8**n for n in range(N + 1)]
assert mul(sig, sig) == [1, -32] + [0]*(N - 1) and mul(sig, inv_sig) == [1] + [0]*N
S5h = inv_sig
for _ in range(4):
    S5h = mul(S5h, inv_sig)
genh = mul(mul(mul([4 - 3*sig[0], 16 - 3*sig[1]] + [-3*x for x in sig[2:]], S5h),
               sqrt1m4([x // 4 for x in T8])), sqrt1m4([x // 8 for x in T8]))
print(f"A-half: product of four integer series == 4^n p_(n-1)/(2n)! up to z^{N}:", all(genh[n] == X[n] for n in range(N + 1)))
# Observation (not proved here): the companion numbers 4^n (5 p_{n-1} - q_{n-1})/(2n)!, whose ratio to X_n tends to
# 4 sqrt2 log(1+sqrt2), have denominators dividing lcm(1, 3, 5, ..., 2n+1).
Y = [Fr(4**n * (5*ph[n] - qh[n]), factorial(2*n)) for n in range(NH + 1)]
d, ok_obs = 1, True
for n in range(NH + 1):
    d = lcm(d, 2*n + 1)
    ok_obs &= (d * Y[n]).denominator == 1
print(f"A-half (observation): lcm(1,3,...,2n+1) * 4^n (5p_(n-1) - q_(n-1))/(2n)! integer for n <= {NH}:", ok_obs)
