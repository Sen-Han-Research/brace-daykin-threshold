from mpmath import mp, mpf, exp, findroot, pi
mp.dps = 30
q0 = mpf(float("0.0003")); C = mpf(5); n0 = mpf(float("0.1")); xT = mpf(float("3.6"))
c = (xT - q0) / 2
z = findroot(lambda x: exp(-c * (1 - x)) - x, mpf("0.25"))
om = 1 / (1 - q0) ** 2
print("cond (1): z*=z(%s)=%s ; (1/2-q0/xiT)(1-z*)=%s > omega z*=%s : %s ; xiT/q0=%s>=4" % (c, z, (mpf(1) / 2 - q0 / xT) * (1 - z), om * z, (mpf(1) / 2 - q0 / xT) * (1 - z) > om * z, xT / q0))
x = 2 * n0 / (1 - q0)
lhs = (1 - n0 / 2) * (C - 2 * n0 - pi ** 2 / 6); rhs = (exp(x) - 1) / x * (4 * n0 + pi ** 2 / 6) / (1 - q0)
print("cond (2): lhs=%s > rhs=%s : %s ; eta0<2" % (lhs, rhs, lhs > rhs))
print("C*128 =", C * 128, "; Delta-q0 =", mpf(1) / 128 - q0, "> 0")
