#!/usr/bin/env python3
"""Independent floating point checks. Only phase.py is an interval proof."""
from math import tan, sqrt, cos, sin, pi, atan, asin, log
from mpmath import mp

mp.dps = 55
mass = [mp.mpf(x) for x in ("210.99553", "221.01425", "223.019731")]
mu = mp.mpf("1822.888486209")
unit = mp.mpf("1.66053906660e-27")
bohr = mp.mpf("5.29177210903e-11")
hbar = mp.mpf("6.62607015e-34")/(2*mp.pi)
c6 = 5256
scale = 2*mp.pi/mp.gamma(mp.mpf(1)/4)**2
r, s = [mp.sqrt(m/mass[0]) for m in mass[1:]]


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def smooth(x):
    return mp.gamma(x+mp.mpf(5)/8)/mp.gamma(x+mp.mpf(3)/8)/x**mp.mpf('0.25')


def hard_phase(x):
    h = mp.arg(mp.hankel1(mp.mpf(1)/4, x))
    return h+2*mp.pi*mp.nint((x-3*mp.pi/8-h)/(2*mp.pi))


def smooth_length(m):
    # q=74.1662 is a phase in radians. A length in atomic units.
    q = mp.mpf("74.1662")*mp.sqrt(m/mass[0])
    return scale*(m*mu*c6)**mp.mpf("0.25")*smooth(q/mp.pi)*(1-mp.tan(q-mp.pi/8))


def examples():
    for m in mass:
        abar = scale*(mu*m*c6)**mp.mpf("0.25")
        v = 1000*hbar*mp.sqrt(4*mp.pi*abar*bohr*10**20)/(unit*m)
        q = mp.mpf("74.1662")*mp.sqrt(m/mass[0])
        x = mp.mpf("24.375")*mp.sqrt(m/mass[2])
        y = smooth(x)*(1-mp.tan(mp.pi*x-mp.pi/8))
        print("mass, abar/a0, nm, mm/s, affine normalized length, smooth zero example")
        print(*(mp.nstr(value,11) for value in (m, abar, abar*bohr*1e9, v, 1-mp.tan(q-mp.pi/8), y)))
    for m in mass[:2]:
        check(smooth_length(m) != 0, "regular point expected")
    check(abs(y)<mp.mpf("1e-48"), "third isotope zero")
    check(atan(.75)+atan(2.999)>1.8774+.014, "window too narrow")
    check(55*(r-1)>1.2906 and 80*(r-1)/(1-3/(32*55**2)) < 1.8774, "gap bound")
    z = mp.sqrt(mass[0]*mu*5167)/(2*25**2)
    d = z*(r-1)-mp.log(r)/2-mp.mpf(5)/16*(1-1/r)/z
    e = z*(r-1)-mp.mpf('1.72')*mp.log(r)
    check(d>mp.mpf(".825") and e>mp.mpf(".796"), "phase inequalities")
    print("Tail bounds (radians)", mp.nstr(d,14), mp.nstr(e,14))
    # Independently locate the two poles around the first hard-wall example.
    a = scale*(mass[0]*mu*c6)**mp.mpf(".25")
    t0 = mp.atan(1-400/a)+22*mp.pi
    w = mp.findroot(lambda x: hard_phase(x)-t0, 69)
    for k, lo, hi in [(22,"209.00080","209.00082"), (23,"228.54544","228.54546")]:
        pole = mass[0]*(mp.besseljzero(mp.mpf(1)/4,k)/w)**2
        check(mp.mpf(lo)<pole<mp.mpf(hi), "unexpected Bessel zero")
        print("Pole mass in u", mp.nstr(pole,14))


def analytic_checks():
    for x in map(mp.mpf, ("0.31","2.7","18.25","24.375","30")):
        val = mp.log(smooth(x))
        check(0<5/(512*x**2)-val<109/(65536*x**4), "gamma ratio error")
        integral = mp.quad(lambda u: mp.exp(-x*u)*(1-mp.sech(u/8)*mp.sech(u/4))/(4*u),[0,1,mp.inf])
        check(abs(integral-val)<1e-45, "gamma integral")
    for x in map(mp.mpf, ("50", "63","69.04513","72.1681155","75.2732227","109.0")):
        theta = hard_phase(x)
        check(abs(theta-(x-3*mp.pi/8-3/(32*x)+99/(2048*x**3)))<1/(5*x**5),"Bessel expansion")
        check(abs(mp.sqrt(2)*mp.besselj(-.25,x)/mp.besselj(.25,x)-(1-mp.tan(theta)))<1e-45, "phase ratio")
    x0 = 20*mp.pi
    w = mp.findroot(lambda x: hard_phase(x)+hard_phase(r*x)-hard_phase(x0)-hard_phase(r*x0)-2*mp.pi,66)
    print("Bessel threshold (rad)", mp.nstr((mp.pi-hard_phase(w)+hard_phase(x0))/2,28))
    g = lambda m: -smooth_length(m)/m
    def divided(x,y):
        return (g(x)-g(y))/(x-y) if x!=y else mp.diff(g,x)
    # This includes a change of branch.
    K = mp.matrix([[divided(x,y) for x in mass] for y in mass])
    check(min(mp.eigsy(K,eigvals_only=True))>0,"Gram positivity")
    print("Gram eigenvalues",*(mp.nstr(x,10) for x in mp.eigsy(K,eigvals_only=True)))


def probabilities():
    # Midpoint quadrature. No random sampling or fitting.
    steps = 120000
    for d in (0., .18, .34, pi/4, 1.11, pi/2):
        levels = (.2,1.0,2.0,3.8)
        counts=[0]*len(levels)
        for k in range(steps):
            t=pi*(k+.5)/steps
            prod = max(0,1+1/tan(t))*max(0,1+1/tan(t-d))
            for i,v in enumerate(levels):
                counts[i]+=int(prod>v*v)
        for v,c in zip(levels,counts):
            y=v*v
            base=atan(2/y)/pi
            extra=(atan(y/2)+asin((2-y)*cos(d)/sqrt(4+y*y))-d)/(2*pi) if d<pi/4 else 0
            check(abs(c/steps-base-extra)<4/steps,"probability formula")
    print("Product tail checks passed.")


if __name__=="__main__":
    examples()
    analytic_checks()
    probabilities()
