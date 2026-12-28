# Numerical constants used in the proofs of Theorem A and Theorem B.
# Exact rational checks where the statement is rational; mpmath (50 digits) otherwise.
from fractions import Fraction as Q
from mpmath import mp, mpf, exp, log, e
mp.dps=50
ok=True
def chk(name,cond):
    global ok
    print(("PASS  " if cond else "FAIL  ")+name); ok = ok and bool(cond)
psi=lambda th:(exp(th)-1-th)/th
print("--- common")
chk("e^2-1 <= 6.39", exp(2)-1<=mpf('6.39'))
chk("6.39 + 6.39*2.945 <= 25.3   (gain for D<=L)", mpf('6.39')*(1+mpf('2.945'))<=mpf('25.3'))
chk("2(1+e^{-3/4}) <= 2.945", 2*(1+exp(mpf(-3)/4))<=mpf('2.945'))
chk("(1-e^{-1/2})/(1/2) >= 0.78", (1-exp(mpf(-1)/2))*2>=mpf('0.78'))
chk("1-e^{-1/4} > 0.22", 1-exp(mpf(-1)/4)>mpf('0.22'))
chk("W<=70L: (e^4-1)/2*L+e^4 <= 54.2L at L=2 (and slope 26.8<54.2)", (exp(4)-1)/2*2+exp(4)<=mpf('54.2')*2 and (exp(4)-1)/2<mpf('54.2'))
chk("(e^{4/e}-1)/(4/e) <= 2.3  (so exp(2c e^{-c/2})-1 <= 4.6 c e^{-c/2})", (exp(4/e)-1)/(4/e)<=mpf('2.3'))
chk("3.4+ (4.6*8/e) L <= 15.3 L for L>=2", mpf('4.6')*2/e<=mpf('3.4') and mpf('3.4')+mpf('4.6')*8/e*2<=mpf('15.3')*2 and mpf('4.6')*8/e<mpf('15.3'))
print("--- Theorem A, branch r>=330/q  (lambda=rq>=330)")
chk("0.195*(330-3) > 25.3   (case D<=L)", mpf('0.195')*327>mpf('25.3'))
chk("0.22*(330-3-1/2) > 70   (case L<D<=D1)", mpf('0.22')*mpf('326.5')>70)
chk("kappa := exp(1.000001*e^{1/2-330})-1 < 0.001 and 6000*1.000001*e^{1/2-330} < 1e-100", exp(mpf('1.000001')*exp(mpf(1)/2-330))-1<mpf('0.001') and 6000*mpf('1.000001')*exp(mpf(1)/2-330)<mpf(10)**-100)
print("--- Theorem A, branch r>=106/q^2 (lambda>=106 L>=212)")
chk("(106L^2-1)*2/(3L) > 70L at L=2 and 212/3>70", (106*4-1)*mpf(2)/6>140 and mpf(212)/3>70)
chk("2*6000*e^{1/2-106L}*1.5L < 1 at L=2 (decreasing in L)", 2*6000*exp(mpf(1)/2-212)*3<1)
print("--- Theorem A, case D>D1=6000L, both branches (lambda>=212)")
lam=mpf(212)
chk("r*gamma <= lam*e^{1/2-lam} < 1e-89 at lam=212 (x e^{-x} decreasing for x>=1)", lam*exp(mpf(1)/2-lam)<mpf(10)**-89)
chk("(1+1e-6)*1e-89 <= ln(1+1e-6)", (1+mpf(10)**-6)*mpf(10)**-89<=log(1+mpf(10)**-6))
th=mpf('1.2')*(1+mpf(10)**-6)
chk("psi(1.2*(1+1e-6)) < 0.9335", psi(th)<mpf('0.9335'))
chk("1-e^{-3} > 0.9502", 1-exp(-3)>mpf('0.9502'))
chk("6000*(0.9502-0.9335) > 70 + 15   (N>6000L; loss coefficient<=1)", 6000*(mpf('0.9502')-mpf('0.9335'))>85)
print("--- Theorem B (r>=24, 1/2<=p<=2/3)")
chk("alpha_5(2/3) <= 3/4 :  2/3+(1/3)(3/4)^5 <= 3/4", Q(2,3)+Q(1,3)*Q(3,4)**5<=Q(3,4))
chk("(3/4)^10 <= 0.0564", Q(3,4)**10<=Q(564,10000))
g=Q(1,3)*Q(2,3)**23
chk("24*gamma_max <= 7.14e-4, gamma_max=(1/3)(2/3)^23", 24*g<=Q(714,10**6))
chk("(1+0.00072)*7.14e-4 <= ln(1.00072)", mpf('1.00072')*mpf('7.14e-4')<=log(mpf('1.00072')))
chk("r(2/3)^{r-1} decreasing for r>=3: (r+1)/r*(2/3)<1", Q(4,3)*Q(2,3)<1)
chk("exp(9000*1.00072*gamma_max) <= 4/3", exp(9000*mpf('1.00072')*mpf(g.numerator)/g.denominator)<=mpf(4)/3)
chk("psi(1.2*1.00072) < 0.9345", psi(mpf('1.2')*mpf('1.00072'))<mpf('0.9345'))
chk("9001*(1-0.0564-0.9345) > (23/3-0.21) + 24   (N>=9002 in case 2; loss coeff <=1)", 9001*(1-mpf('0.0564')-mpf('0.9345'))>mpf(23)/3-mpf('0.21')+24)
print("ALL PASS" if ok else "SOME FAILED")
