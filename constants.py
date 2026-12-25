# Lam - C1 > 0 from the formula of Aistleitner-Technau-Zafeiropoulos (arXiv 2002.06602):
#   G(e) = K |e sqrt5 + 1| prod_t (1 - (2 e sqrt5 + 1)^2 / u(t)^2),
#   u(t) = 2 sqrt5 (t - ({t phi} - 1/2)/sqrt5),   C1 = G(0),
#   C1 = (1+phi) prod_t (1 - 1/u^2) / (1 - (1+2phi)^2/u^2)       (their Theorem 2; (1+2phi)^2 = 5)
# Every product converges absolutely, so the tail is bounded by sum_{t>T} 1/(2 sqrt5 t - 1)^2.
from mpmath import iv, mpf

iv.dps = 30
T = 200000
s5 = iv.sqrt(5)
phi = (s5 - 1) / 2
P1 = P5 = P9 = iv.mpf(1)
for t in range(1, T + 1):
    x = t * phi
    lo = int(mpf(x.a))
    assert lo == int(mpf(x.b))
    u = 2 * s5 * t - 2 * (x - lo - iv.mpf(1) / 2)
    w = 1 / (u * u)
    P1 *= 1 - w
    P5 *= 1 - 5 * w
    P9 *= 1 - 9 * w
# tail: for u >= 17, |log(1 - a w)| <= 1.04 a w for a <= 9; sum_{t>T} w <= 1/(2 sqrt5 (2 sqrt5 T - 1))
r = (1 / (2 * s5 * (2 * s5 * T - 1))).b


def tail(a):
    h = mpf(1.04) * a * mpf(r)
    return iv.exp(iv.mpf([-h, 0]))


P1 *= tail(1)
P5 *= tail(5)
P9 *= tail(9)
C1 = (1 + phi) * P1 / P5
G1 = 2 * C1 * P9 / P1
L = C1 * G1
Lam = 2 + 2 / C1**2 + 2 / L**2
print("C1", C1)
print("G1", G1)
print("L", L)
print("Lam", Lam)
print("Lam-C1", Lam - C1)
print("PASS" if (Lam - C1).a > 0 else "FAIL")
