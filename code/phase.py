#!/usr/bin/env python3
"""Interval checks for isotope transfer in two one-channel models.

Run with Python 3.9 or later. No third-party packages are needed.
All decimal inputs are fixed model parameters. Bounds concern arithmetic
and the indicated intervals, not the adequacy of the interaction model.
The two input scattering intervals below are synthetic.

For the hard wall, theta(x) denotes the continuous argument of H^(1)_{1/4}(x).
The integral formula in the text gives A=1/theta'=E(1+T^2/(4x^2))^(-1/2)
for T gamma distributed with shape 1/2 and rate 1. Put t=x^(-2).
Taylor's alternating remainder on the positive axis gives
  1-c*t+d*t^2-e*t^3 <= A <= 1-c*t+d*t^2,
where c=3/32, d=315/2048 and e=51975/65536. For x>=50,
  |1/A - (1+c*t+(c*c-d)*t^2)| <= t^3.
The polynomial check below verifies the last bound. Integration from
infinity gives the phase bound used for every Bessel evaluation.
"""
from fractions import Fraction
from math import isqrt, factorial

SCALE = 10**27


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def updiv(n, d):
    return -((-n) // d)


class I:
    """Closed intervals with endpoints on a fixed grid. No binary floats."""
    __slots__ = ("l", "h")

    def __init__(self, lo, hi=None):
        a = Fraction(lo)
        b = a if hi is None else Fraction(hi)
        check(a <= b, "reversed endpoints")
        self.l = a.numerator * SCALE // a.denominator
        self.h = updiv(b.numerator * SCALE, b.denominator)

    @staticmethod
    def raw(l, h):
        check(l <= h, "empty intersection")
        v = I.__new__(I)
        v.l, v.h = l, h
        return v

    def __add__(self, other):
        b = as_i(other)
        return I.raw(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __neg__(self):
        return I.raw(-self.h, -self.l)

    def __sub__(self, other):
        return self + (-as_i(other))

    def __rsub__(self, other):
        return as_i(other) + (-self)

    def __mul__(self, other):
        b = as_i(other)
        p = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I.raw(min(p)//SCALE, updiv(max(p), SCALE))

    __rmul__ = __mul__

    def inv(self):
        check(self.l > 0 or self.h < 0, "division by interval containing zero")
        return I.raw(SCALE*SCALE//self.h, updiv(SCALE*SCALE, self.l))

    def __truediv__(self, other):
        return self*as_i(other).inv()

    def __rtruediv__(self, other):
        return as_i(other)*self.inv()

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "invalid power")
        out = I(1)
        for _ in range(n):
            out = out*self
        return out

    def sqrt(self):
        check(self.l >= 0, "negative square root")
        u = isqrt(self.h*SCALE)
        return I.raw(isqrt(self.l*SCALE), u + int(u*u != self.h*SCALE))

    def intersect(self, other):
        return I.raw(max(self.l, other.l), min(self.h, other.h))

    def fmt(self, places=10):
        unit = 10**places
        def display(z):
            return ("-" if z < 0 else "") + str(abs(z)//unit) + "." + str(abs(z)%unit).zfill(places)
        if not places:
            return "["+str(self.l//SCALE)+", "+str(updiv(self.h, SCALE))+"]"
        return "["+display(self.l*unit//SCALE)+", "+display(updiv(self.h*unit, SCALE))+"]"

    def within(self, lo, hi):
        b = I(lo, hi)
        check(b.l <= self.l and self.h <= b.h, self.fmt(14)+" outside "+b.fmt(14))
        return self


def as_i(x):
    return x if isinstance(x, I) else I(x)


def singleton(z):
    return I.raw(z, z)


def at_ends(func, x):
    # For increasing functions on the supplied interval.
    return I.raw(func(singleton(x.l)).l, func(singleton(x.h)).h)


def atan_series(x):
    # pi/4 = 4 atan(1/5) - atan(1/239), and range-reduced arguments.
    x.within("-0.21", "0.21")
    t, total = x, I(0)
    for k in range(24):
        total += t/(2*k+1)
        t = -t*x*x
    return total + I(-1, 1)*t/49


PI = 16*atan_series(I(1)/5) - 4*atan_series(I(1)/239)
PI.within("3.1415926535897932384626", "3.1415926535897932384627")


def atan(x):
    def reduced(z):
        for _ in range(3):
            z = z/(1+(1+z*z).sqrt())
        return 8*atan_series(z)
    return at_ends(reduced, x)


def tan(x):
    # The integer only chooses a period. Verify that no pole lies inside.
    n = ((x.l+x.h)+PI.l)//(2*PI.l)
    z = x-n*PI
    check(max(-z.l, z.h)*2 < PI.l, "pole in a tangent interval")
    def series(v):
        # Taylor polynomials through degrees 37 and 36.
        a, b = v, I(1)
        sn, cs = a, b
        for k in range(1, 19):
            a = -a*v*v/((2*k)*(2*k+1))
            b = -b*v*v/((2*k-1)*(2*k))
            sn, cs = sn+a, cs+b
        error = I(-1, 1)*I(2)**37/factorial(37)
        return (sn+error)/(cs+error)
    return at_ends(series, z)


def mean_factor():
    # 2*pi/Gamma(1/4)^2 = AGM(1,1/sqrt(2))/sqrt(pi).
    a, b = I(1), 1/I(2).sqrt()
    for _ in range(7):
        a, b = (a+b)/2, (a*b).sqrt()
    return I.raw(b.l, a.h)/PI.sqrt()


def check_remainder():
    # With P=1+ct+(c^2-d)t^2, (A*P-1)/t^3 lies in the interval below.
    t = I(0, "0.0004")
    c, d, e = I(3)/32, I(315)/2048, I(51975)/65536
    f = c*c-d
    residual = d*c-c*f + d*f*t - I(0, 1)*e*(1+c*t+f*t*t)
    lower = 1-c*t+d*t*t-e*t**3
    check(max(residual.h, -residual.l) < lower.l, "phase remainder")


check_remainder()


def theta(x):
    check(x.l >= 50*SCALE, "phase argument below 50")
    return x-3*PI/8-3/(32*x)+99/(2048*x**3)+I(-1, 1)/(5*x**5)


def theta_inv(y):
    # Theta is increasing. Treat the two endpoints separately to keep the
    # repeated inverse-power terms from inflating wide enclosures.
    return at_ends(inverse_inclusion, y)


def inverse_inclusion(y):
    # Monotonicity and a fixed-point inclusion, without floating-point roots.
    x = I(50, 110)
    check(theta(I(50)).h < y.l and y.h < theta(I(110)).l, "inverse outside bracket")
    for _ in range(6):
        x = x.intersect(y+3*PI/8+3/(32*x)-99/(2048*x**3)+I(-1, 1)/(5*x**5))
    return x


mass = [I(z) for z in ("210.99553", "221.01425", "223.019731")]
ratio = [(m/mass[0]).sqrt() for m in mass]
r, s = ratio[1:]
amu_me = I("1822.888486209")
hbar = I("6.62607015")/(2*PI)
# In the expression below hbar is in 10^-34 J s, mass in 10^-27 kg,
# and the Bohr radius in 10^-11 m. The number density is 10^20 m^-3.
factor = mean_factor()


def speed(a):
    check(a.l > 0, "no positive acoustic speed")
    return hbar/(mass[2]*I("1.66053906660"))*(4*PI*I("5.29177210903")*a*10).sqrt()


def abar(c6):
    return [factor*(m*amu_me*c6).sqrt().sqrt() for m in mass]


def outputs(x, b):
    return [length*(1-tan(theta(u*x))) for length, u in zip(b, ratio)]


def thresholds():
    print("Mass ratios r, s", r.fmt(12), s.fmt(12))
    print("Mean lengths at C6 = 5256 (Bohr radii)", *(b.fmt(8) for b in abar(5256)))
    print("Sound scale at a = mean length (mm/s)", speed(abar(5256)[2]).fmt(9))
    affine = PI*(r-1)/(2*(1+r))
    affine.within("0.01821658425", "0.01821658427")
    print("First affine threshold (rad)", affine.fmt(12))
    left = 20*PI
    zl, zh = I("65.936943927"), I("65.936943930")
    def equation(z):
        return theta(z)-theta(left)+theta(r*z)-theta(r*left)-2*PI
    check(equation(zl).h < 0 < equation(zh).l, "threshold root not bracketed")
    hard = (PI-theta(I.raw(zl.l, zh.h))+theta(left))/2
    hard.within("0.018215778", "0.018215781")
    print("First hard-wall threshold (rad)", hard.fmt(12))
    return hard


def examples():
    # The first pair intersects exactly at the affine threshold by construction.
    center = (23*PI+7*PI/8)/s
    q1, q2 = center-PI/(1+r), center+PI/(1+r)
    for label, x, y, phase in (
            ("Affine", q1, q2, lambda z: z-PI/8),
            ("Hard wall", I("72.1681155"), I("75.2732227"), theta)):
        half = [(phase(t*y)-phase(t*x)-PI)/2 for t in ratio]
        for e in half[:2]:
            e.within("-0.018217", "0.018217")
        values = [[1-tan(phase(t*z)) for t in ratio] for z in (x, y)]
        check(values[0][2].l > 0 > values[1][2].h, "expected opposite signs")
        for z, row in zip((x, y), values):
            print(label, z.fmt(8), "normalized", *(v.fmt(7) for v in row))
    # With the first length known exactly, two distinct branches remain.
    b = abar(5256)
    for k in (22, 24):
        x = theta_inv(atan(1-400/b[0])+k*PI)
        vals = outputs(x, b)
        check(vals[2].l > 0 if k == 22 else vals[2].h < 0, "single isotope ambiguity")
        print("a211 = 400, branch", k, x.fmt(7), "a221, a223", *(a.fmt(5) for a in vals[1:]))


def pole_comparison():
    # The inverse phase at consecutive half-integers is evaluated on one lift.
    m1, m2, m3 = mass
    b = abar(5256)
    x = theta_inv(atan(1-400/b[0])+22*PI)
    left, right = [m1*(theta_inv(k*PI/2)/x)**2 for k in (43, 45)]
    left.within("209.00080","209.00082")
    right.within("228.54544","228.54546")
    L, U = I("209.01"), I("228.54")
    g = [-a/m for a, m in zip(outputs(x, b), mass)]
    slope = (g[1]-g[0])/(m2-m1)
    actual = (g[2]-g[1])/(m3-m2)/slope
    low, high = (m1-L)/(m3-L), (U-m1)/(U-m3)
    low.within("0.1417", "0.1418")
    high.within("3.1781", "3.1782")
    actual.within("0.63425","0.63426")
    implied = -m3*(g[1]+(m3-m2)*slope*I.raw(low.l,high.h))
    implied.within("-166.7", "52.4")
    print("Pole masses (u)", left.fmt(8), right.fmt(8))
    print("Slope ratios: lower, actual, upper", *(a.fmt(6) for a in (low,actual,high)))
    print("Comparison enclosure for the third length in Bohr radii", implied.fmt(5))


def transfer(c6):
    b = abar(c6)
    data = [I(396, 404), I(61, 63)]
    angles = [atan(1-z/k) for z, k in zip(data, b)]
    full = I.raw((20*PI).l, (30*PI).h)
    # Check that all possible lifts are covered by 18,...,33.
    lifts = []
    for t, angle in zip(ratio, angles):
        observed = theta(t*full)-angle
        check((17*PI).h < observed.l and observed.h < (34*PI).l, "lift coverage")
        lifts.append({k: theta_inv(angle+k*PI)/t for k in range(18, 34)})
    pairs = {}
    for j, a in lifts[0].items():
        for k, b2 in lifts[1].items():
            l, h = max(a.l, b2.l, full.l), min(a.h, b2.h, full.h)
            if l <= h:
                pairs[j, k] = I.raw(l, h)
    check(set(pairs) == {(22, 22)}, "unexpected lifts")
    x = pairs[22, 22]
    x.within("69.04513", "69.05675")
    out = outputs(x, b)[2]
    out.within("15.65", "17.90")
    print("C6", c6.fmt(0), "unique lifts (22,22), outer x", x.fmt(8))
    # On the whole rectangle of (a211,C6) on lift 22, even before
    # imposing a221, the target length increases with a211. For fixed
    # a211 its derivative w.r.t. log(C6^(1/4)), divided by abar223, is
    # L3 - [1+(1-L3)^2] * h_s' * L1/[1+(1-L1)^2], where Li=ai/abari.
    # Convexity or the A-bounds give h_s' > 1 in the present interval.
    box = lifts[0][22]
    L1, L3 = data[0]/b[0], 1-tan(theta(s*box))
    check(I("3.89").h < L1.l and L1.h < I("4.01").l, "first normalized length")
    check(0 < L3.l and L3.h < I("0.18").l, "third normalized length")
    check((s*(1-3/(32*box**2))).l > SCALE, "h_s slope")
    check(L3.h < (L1/(1+(1-L1)**2)).l, "monotonicity in C6")
    # Also on the full rectangle, a221 never leaves its admissible
    # interval. Bound it on thin slices of C6 to avoid dependency loss.
    for i in range(32):
        sub = I.raw(c6.l+(c6.h-c6.l)*i//32, c6.l+(c6.h-c6.l)*(i+1)//32)
        bs = abar(sub)
        xs = theta_inv(atan(1-data[0]/bs[0])+22*PI)
        (bs[1]*(1-tan(theta(r*xs)))).within(61, 63)
    # The two corners are feasible, proving sharpness. Continuity gives
    # every intermediate target value as well.
    result = []
    for a1, c in ((396, singleton(c6.h)), (404, singleton(c6.l))):
        bc = abar(c)
        xc = theta_inv(atan(1-a1/bc[0])+22*PI)
        a2, a3 = outputs(xc, bc)[1:]
        a2.within(61, 63)
        if c.l == I(5345).l and a1 == 396:
            a2.within("61.508450", "61.508451")
        if c.l == I(5167).l and a1 == 404:
            a2.within("62.392436", "62.392437")
        vel = speed(a3)
        print("  a211", a1, "C6", c.fmt(0), "a221", a2.fmt(6),
              "a223", a3.fmt(6), "c (mm/s)", vel.fmt(8))
        result.append((a3, vel))
    return result


def defect_margin():
    """Sign certificate with an independent additive phase error per isotope."""
    b = abar(I(5167, 5345))
    data = [I(396, 404), I(61, 63)]
    full = I.raw((20*PI).l, (30*PI).h)
    delta = I("-0.03202295", "0.03202295")
    tubes = []
    for t, a, scale in zip(ratio, data, b):
        angles = atan(1-a/scale)+delta
        seen = theta(t*full)-angles
        check((17*PI).h < seen.l and seen.h < (34*PI).l, "defect lift coverage")
        tubes.append([theta_inv(angles+k*PI)/t for k in range(18, 34)])
    count = 0
    for a in tubes[0]:
        for d in tubes[1]:
            l, h = max(a.l, d.l, full.l), min(a.h, d.h, full.h)
            if l > h:
                continue
            count += 1
            psi = at_ends(theta, s*I.raw(l, h))+delta
            n = (psi.l+psi.h+PI.l)//(2*PI.l)
            angle = psi-n*PI
            check((-PI/2).h < angle.l and angle.h < (PI/4).l, "defect sign lost")
    check(count > 0, "empty data")
    # At a slightly larger tolerance, choose errors recovering exactly
    # a211=404 and a221=61. The third error makes a223 strictly negative.
    x = I("72.161682295")
    c = abar(5345)
    limit = I("0.03202296")
    for a, scale, t in zip((404, 61), c, ratio):
        eta = atan(1-a/scale)+23*PI-theta(t*x)
        check(max(-eta.l, eta.h) < limit.l, "witness phase error")
    psi = theta(s*x)+limit-23*PI
    check((PI/4).h < psi.l and psi.h < (PI/2).l, "negative witness")
    print("Independent phase errors: positive through 0.03202295 rad,"
          " negative possible at 0.03202296 rad.")


if __name__ == "__main__":
    threshold = thresholds()
    examples()
    pole_comparison()
    nominal = transfer(I(5256))
    nominal[0][0].within("16.04309", "16.04310")
    nominal[1][0].within("17.50767", "17.50769")
    corners = transfer(I(5167, 5345))
    corners[0][0].within("15.793927", "15.793928")
    corners[1][0].within("17.736562", "17.736563")
    corners[0][1].within("0.29183296", "0.29183297")
    corners[1][1].within("0.30926017", "0.30926018")
    defect_margin()
    print("All interval checks passed.")
