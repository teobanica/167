"""First-order cost of a relative perturbation at the zero for francium-223.

All computations use r0 as the unit of length. This is floating point
quadrature and optimization. No interval or nonlinear bounds are implied.
"""
from mpmath import mp
from sys import argv

mp.dps = 40
masses = [mp.mpf(m) for m in ("210.99553", "221.01425", "223.019731")]


def constants(m):
    # lambda = sqrt(m*C6/hbar**2)/r0**2 = 8 Phi/pi
    k = 195*mp.sqrt(m/masses[-1])
    q = k/8
    mean = 2*mp.pi*mp.sqrt(k)/mp.gamma(mp.mpf(1)/4)**2
    correction = mp.gamma(q+mp.mpf(5)/8)/mp.gamma(q+mp.mpf(3)/8)/q**mp.mpf('.25')
    a = mean*correction*(1-mp.tan(mp.pi*(q-mp.mpf(1)/8)))
    return k, mean, a


params = [constants(m) for m in masses]


def kernels(x):
    w = x**-10-x**-6
    row = [mp.sqrt(-w)/2]  # the fixed action can be rescaled
    for k, mean, a in params:
        z = k/(2*x**4)
        # Kummer's two series at z = 0, with unit slope at infinity.
        u = mp.exp(-z/2)*(x*mp.hyp1f1(.375-k/8, .75, z)
                            -a*mp.hyp1f1(.625-k/8, 1.25, z))
        row.append(k*k*w*u*u/mean)
    return mp.matrix(row)


def gram(lo, hi, panels):
    nodes, weights = mp.gauss_quadrature(12, 'legendre')
    h = (hi-lo)/(2*panels)
    g = mp.zeros(4)
    for i in range(panels):
        for t, w in zip(nodes, weights):
            y = kernels(lo+h*(2*i+1+t))
            g += h*w*(y*y.T)
    return g


def peak(c, lo, hi):
    def f(x):
        return abs(mp.fdot(c, kernels(x)))
    pts = [lo+(hi-lo)*i/800 for i in range(801)]
    idx = max(range(len(pts)), key=lambda i:f(pts[i]))
    a, b = pts[max(0, idx-1)], pts[min(idx+1, 800)]
    for _ in range(65):
        l, r = (2*a+b)/3, (a+2*b)/3
        if f(l) < f(r):
            a = l
        else:
            b = r
    return max(f(lo), f(hi), f((a+b)/2))


def uniform_cost(idx, lo, hi):
    """Check a numerical L1 minimizer by its stationarity conditions.

    The coefficients below specify candidate approximants f to K3 in the
    span of the fixed kernels. Integrate on intervals of constant sign of
    R=K3-f. The multipliers were found by solving the vanishing moments
    of sign(R) against the fixed kernels, starting near a least squares fit.
    Convexity makes stationarity sufficient. The checks are floating point.
    """
    if len(idx) == 2:
        coeff = ["-381.18118550474975"]
        expected = "0.0307040191218"
    else:
        coeff = ["-118.91560202820436", "-0.035214943705347022", "1.555040904140266"]
        expected = "0.120692432081"
    c = mp.matrix(4,1)
    for j,t in zip(idx[:-1],coeff):
        c[j] = -mp.mpf(t)
    c[3] = 1

    def residual(x):
        return mp.fdot(c,kernels(x))

    # Find the sign changes, with a second pass on an interlaced grid.
    grid = [lo+(hi-lo)*i/1600 for i in range(1601)]
    f = [residual(x) for x in grid]
    br = [(a,b) for a,b,y,z in zip(grid,grid[1:],f,f[1:]) if y*z<0]
    if len(br) != sum(y*z<0 for y,z in zip(f[::2],f[2::2])):
        raise ArithmeticError("Unresolved sign changes")
    roots = [mp.findroot(residual,(a,b)) for a,b in br]
    if not all(a<x<b for x,(a,b) in zip(roots,br)):
        raise ArithmeticError("Root outside bracket")
    edges = [lo]+roots+[hi]

    def integrate(order):
        nodes, weights = mp.gauss_quadrature(order,"legendre")
        mom = mp.matrix(4,1)
        dist = mp.mpf(0)
        for a,b in zip(edges,edges[1:]):
            center, radius = (a+b)/2, (b-a)/2
            sign = mp.sign(residual(center))
            for z,w in zip(nodes,weights):
                row = kernels(center+radius*z)
                value = mp.fdot(c,row)
                if sign*value <= 0:
                    raise ArithmeticError("Change of sign within a panel")
                mom += radius*w*sign*row
                dist += radius*w*abs(value)
        return mom,dist

    # One Newton correction using the Jacobian of the signed moments.
    # Moving a simple root z contributes -2 K_i(z) K_j(z)/|R'(z)|.
    initial,_ = integrate(18)
    fixed = idx[:-1]
    matrix = mp.zeros(len(fixed))
    for z in roots:
        col = kernels(z)
        v = mp.matrix([col[i] for i in fixed])
        matrix += 2*(v*v.T)/abs(mp.diff(residual,z))
    step = mp.lu_solve(matrix,mp.matrix([initial[i] for i in fixed]))
    for j,diff in zip(fixed,step):
        c[j] -= diff
    roots = [mp.findroot(residual,(a,b)) for a,b in br]
    if not all(a<x<b for x,(a,b) in zip(roots,br)):
        raise ArithmeticError("Refined root outside bracket")
    edges = [lo]+roots+[hi]

    mom1, d1 = integrate(18)
    mom, d = integrate(28)
    if mp.norm(mom-mom1)+abs(d-d1)>mp.mpf("1e-14"):
        raise ArithmeticError("Quadrature failed to converge")
    if max(abs(mom[i]) for i in idx[:-1])>mp.mpf("1e-14"):
        raise ArithmeticError("Stationarity check failed")
    if abs(d-mom[3])>mp.mpf("1e-9") or abs(1/d-mp.mpf(expected))>mp.mpf("1e-10"):
        raise ArithmeticError("Uniform sensitivity check failed")
    print("  L1 residual changes sign",len(roots),"times, largest constraint moment",
          mp.nstr(max(abs(mom[i]) for i in idx[:-1]),4))
    if len(idx)==4 and "--profiles" in argv:
        # The left-hand sign alternates at each root in this example.
        signs = [int(mp.sign(residual((a+b)/2))) for a,b in zip(edges,edges[1:])]
        if any(s==t for s,t in zip(signs,signs[1:])):
            raise ArithmeticError("Unexpected sign pattern")
        print("Initial sign",signs[0],"peak",mp.nstr(1/d,12))
        print("Switches", *(mp.nstr(x,11) for x in roots))
    return 1/d



def example(lo, hi):
    g = gram(lo, hi, 80)
    g2 = gram(lo, hi, 160)
    if mp.norm(g2-g)/mp.norm(g2) > mp.mpf('1e-14'):
        raise ArithmeticError("Increase the quadrature resolution")
    for idx in ([0,3], [0,1,2,3]):
        sub = mp.matrix([[g2[i,j] for j in idx] for i in idx])
        b = mp.zeros(len(idx), 1)
        b[len(idx)-1] = 1
        ans = mp.lu_solve(sub,b)
        c = mp.zeros(4,1)
        for i,v in zip(idx,ans):
            c[i] = v
        rms = mp.sqrt(mp.fdot(ans,b)/(hi-lo))
        peak_value = peak(c,lo,hi)
        expected = (("0.02238690357", "0.07266004740") if len(idx)==2
                    else ("0.10317333072", "0.29058985431"))
        if max(abs(x-mp.mpf(y)) for x,y in zip((rms,peak_value),expected)) > mp.mpf("1e-10"):
            raise ArithmeticError("Unexpected linearized cost")
        if len(idx)==4 and "--profiles" in argv:
            # Sample the smooth profile uniformly in 1/x^2.
            print("Columns: x, least RMS direction")
            for i in range(321):
                x = 1/mp.sqrt((1-mp.mpf(i)/320)/lo**2+(mp.mpf(i)/320)/hi**2)
                print(mp.nstr(x,11), mp.nstr(mp.fdot(c,kernels(x)),11))
        optimum = uniform_cost(idx,lo,hi)
        print("Fixed", "H" if len(idx)==2 else "H, a1, a2",
              " minimum RMS", mp.nstr(rms,12), " its peak", mp.nstr(peak_value,12),
              " minimum peak", mp.nstr(optimum,12))


if __name__=="__main__":
    print("Normalized scattering lengths", *(mp.nstr(a/b,10) for k,b,a in params))
    example(mp.mpf('1.2'), mp.mpf('3'))
