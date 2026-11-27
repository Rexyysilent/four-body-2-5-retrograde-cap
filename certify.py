"""Reproduce the four-body orbit certificate with Python 3 and python-flint 0.9.0.

Run: python certify.py
All inclusion and sign tests use Arb real balls. The console also reports
ball enclosures for the preconditioned residual and contraction factor.
Python assertions must be active. The input decimals specify exact real
numbers; Arb encloses them on conversion.

The six free coordinates are the x components, then the y velocities, of
(B-A, D-C, C-A). The remaining six coordinates vanish at t=0. F advances
by pi/3 and rotates back by pi/3. The six shooting conditions put the endpoint
in the fixed set of S, x-axis reflection combined with time reversal. Since
S F S = inverse(F), the exact shooting root is fixed by F^2. Its physical
orbit closes after three successive rotations by 2*pi/3. The center-of-mass
position and velocity are taken to be zero. Isometries extend all separation
bounds from the first arc to the full orbit.

On the 12-dimensional translation-reduced space the relative return F^2
is symplectic in the pulled-back Cartesian symplectic form. It preserves
energy and angular momentum. Their Hamiltonian vector fields commute, are
independent here, and are fixed by the derivative at the orbit. The span K
is isotropic. The induced action on the quotient by the symplectic orthogonal
of K is dual to the inverse action on K, hence also the identity. Removing
these two copies of the identity leaves the symplectic transverse return on
K-perp/K of dimension eight. At the root its one-third-period derivative is
S B^{-1} S B before transverse reduction, where B = DF. The quartic sign
checks show that the eight transverse multipliers are simple and lie on the
unit circle. Its third power, the full-period reduced derivative, has bounded
iterates. All stability claims concern planar perturbations.
"""
from flint import arb, arb_mat, arb_series, ctx

ctx.prec = 192
ORDER = 32
STEPS = 128
ctx.cap = ORDER + 3
A = arb
M = arb_mat
S = arb_series
MASS = list(map(A, ["1", "0.2", "1.3", "0.1"]))
ANGLE = A.pi() / 3
H = ANGLE / STEPS
TIME = A("0.5", "0.5") * H
ID = M([[int(i == j) for j in range(12)] for i in range(12)])
# q = (B-A, D-C, C-A). Reconstruct the four positions relative to A.
BODY = [(0, 0, 0), (1, 0, 0), (0, 0, 1), (0, 1, 1)]
PAIRS = []
for i in range(4):
    for j in range(i + 1, 4):
        d = [b-a for a, b in zip(BODY[i], BODY[j])]
        force = [A(0) for _ in MASS]
        force[i], force[j] = MASS[j], -MASS[i]
        weights = [force[1]-force[0], force[3]-force[2], force[2]-force[0]]
        PAIRS.append((d, weights))


def distances(q):
    for d, weights in PAIRS:
        x, y = [sum(d[i]*q[2*i+k] for i in range(3) if d[i]) for k in range(2)]
        yield x, y, d, weights


def field(q, series=False, hessian=False):
    zero = S([]) if series else A(0)
    acceleration = [zero]*6
    jac = [[zero]*6 for _ in range(6)] if hessian else None
    for x, y, d, weights in distances(q):
        inv = (x*x+y*y).rsqrt()
        cube = inv**3
        fx, fy = x*cube, y*cube
        if hessian:
            five = 3*cube*inv**2
            xx, xy, yy = cube-five*x*x, -five*x*y, cube-five*y*y
        for i, w in enumerate(weights):
            if w.is_zero():
                continue
            ii = 2*i
            acceleration[ii] += w*fx
            acceleration[ii+1] += w*fy
            if hessian:
                for j, k in enumerate(d):
                    if k:
                        jj, c = 2*j, k*w
                        jac[ii][jj] += c*xx
                        jac[ii][jj+1] += c*xy
                        jac[ii+1][jj] += c*xy
                        jac[ii+1][jj+1] += c*yy
    return acceleration, jac


def coefficients(q, v, order, variational):
    # Picard iteration in the time-series ring. Double integration gains two
    # exact coefficients per pass. The coefficients enclose all initial data.
    base = [S([x, u], prec=order+1) for x, u in zip(q, v)]
    series = base
    for degree in range(3, order+3, 2):
        precision = min(degree, order+1)
        short = [S(x.coeffs()[:precision-2], prec=precision-2) for x in series]
        acceleration, _ = field(short, series=True)
        series = [b + f.integral().integral() for b, f in zip(base, acceleration)]
    if not variational:
        return series, None
    _, jac = field(series, series=True, hessian=True)
    mats = [M([[p[k] for p in row] for row in jac]) for k in range(order-1)]
    # Q maps initial positions and velocities to positions. Q' maps them to velocities.
    qmat = [M(ID.tolist()[:6]), M(ID.tolist()[6:])]
    for k in range(order-1):
        total = mats[0]*qmat[k]
        for j in range(1, k+1):
            total += mats[j]*qmat[k-j]
        qmat.append(total / ((k+1)*(k+2)))
    return series, qmat


def tube(q, v, variational):
    # A first-exit argument: if |q''| < 128 throughout this box,
    # integrating twice keeps the solution inside for the entire step.
    broad = [a + TIME*b + A(0, 1)*64*H**2 for a, b in zip(q, v)]
    acc, jac = field(broad, hessian=variational)
    assert all(abs(x) < 128 for x in acc), "acceleration tube"
    speed = [u + TIME*f for u, f in zip(v, acc)]
    # The vector from the AB barycenter to the CD barycenter stays in the
    # right half-plane and turns strictly counterclockwise on this arc.
    def centers(z, axis):
        return (z[4+axis] + MASS[3]/(MASS[2]+MASS[3])*z[2+axis]
                - MASS[1]/(MASS[0]+MASS[1])*z[axis])
    x, y = centers(broad, 0), centers(broad, 1)
    assert x > 0 and x*centers(speed, 1)-y*centers(speed, 0) > 0, "outer winding"
    lower = min((x*x+y*y).sqrt().lower() for x, y, _, _ in distances(broad))
    assert lower > 0, "pair clearance"
    if not variational:
        return broad, speed, lower, None
    # In variables (dq,dv/8), Gronwall gives ||Phi(t)-I||inf <= exp(Lh)-1.
    bound = max(sum(abs(x).upper() for x in row).upper() for row in jac)
    lipschitz = max(A(8), (bound/8).upper())
    error = A(0, ((H*lipschitz).exp()-1).upper())
    scale = [1]*6+[8]*6
    phi_box = M([[ID[i,j]+error*scale[i]/scale[j] for j in range(12)] for i in range(12)])
    return broad, speed, lower, phi_box


def horner(coeffs):
    val = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        val = c + H*val
    return val


def integrate(u, variational=True, steps=None):
    q, v = [], []
    for i in range(3):
        q.extend([u[i], A(0)])
        v.extend([A(0), u[3+i]])
    phi = ID
    clearance = A(100)
    inner_angles = [A(0), A(0)]
    for step in range(STEPS if steps is None else steps):
        broad, speed, lower, phi_box = tube(q, v, variational)
        for binary in range(2):
            x, y = broad[2*binary:2*binary+2]
            vx, vy = speed[2*binary:2*binary+2]
            inner_angles[binary] += H*(x*vy-y*vx)/(x*x+y*y)
        clearance = min(clearance, lower)
        main, slopes = coefficients(q, v, ORDER, variational)
        wide, tails = coefficients(broad, speed, ORDER+1, variational)
        k = ORDER+1
        q = [horner([s[j] for j in range(ORDER+1)]+[r[k]]) for s,r in zip(main,wide)]
        v = [horner([j*s[j] for j in range(1, ORDER+1)]+[k*r[k]]) for s,r in zip(main,wide)]
        if variational:
            # At the intermediate Taylor-remainder time the tangent matrix
            # starts from Phi(t), enclosed by phi_box, instead of the identity.
            remainder = tails[k]*phi_box
            pos = horner(slopes+[remainder])
            vel = horner([j*slopes[j] for j in range(1,k)]+[k*remainder])
            phi = M(pos.tolist()+vel.tolist())*phi
    if steps is None:
        # Rotation and reversed reflection repeat each signed angle increment.
        # For the exact closed collisionless orbit each winding is an integer.
        for angle, winding in zip(inner_angles, [-2, -5]):
            assert abs(angle/ANGLE-winding) < A("0.75"), "binary winding isolation"
    return M([[x] for x in q+v]), phi, clearance


def rotation():
    c, s = ANGLE.cos(), ANGLE.sin()
    rot = M(12,12)
    for i in range(0,12,2):
        rot[i,i], rot[i,i+1], rot[i+1,i], rot[i+1,i+1] = c,s,-s,c
    return rot


FREE = [0,2,4,7,9,11]
END = [1,3,5,6,8,10]


def shooting(u, variational):
    y, phi, clearance = integrate(u, variational)
    rot = rotation()
    y = rot*y
    f = M([[y[i,0]] for i in END])
    b = rot*phi
    jac = M([[b[i,j] for j in FREE] for i in END])
    return f, jac, b, clearance


CENTER = [
    "0.60716834681926852050810283661258578308",
    "0.38163133475876106285480503692748020938",
    "1.4626597705354800190934163744437742977",
    "-1.5385609948502416776515018931743888753",
    "-1.9251349391853619048532718643703623899",
    "1.2777011329465017335896025016230125388",
]
RADIUS = A("1e-24")


def stability(b):
    reflection = M([[(-1 if i in END else 1)*ID[i,j] for j in range(12)] for i in range(12)])
    a = reflection*b.inv()*reflection*b
    power = a
    trace = []
    for k in range(1, 5):
        trace.append(power.trace()-4)
        if k < 4:
            power = power*a
    # s = lambda + 1/lambda. Remove the four symmetry multipliers at +1.
    p1 = trace[0]
    p2 = trace[1]+8
    p3 = trace[2]+3*p1
    p4 = trace[3]+4*p2-8
    sums = [p1,p2,p3,p4]
    coeff = [A(1)]
    for k in range(1, 5):
        coeff.append(-sum(coeff[k-j]*sums[j-1] for j in range(1,k+1))/k)
    def polynomial(s):
        value = coeff[0]
        for c in coeff[1:]:
            value = value*s+c
        return value
    intervals = [
        ("-1.26697","-1.26694"), ("-1.15832","-1.15829"),
        ("-0.91622","-0.91619"), ("1.97862","1.97865"),
    ]
    full_period_indices = []
    for left,right in intervals:
        lo,hi = map(A, (left,right))
        assert polynomial(lo)*polynomial(hi) < 0, "stability-index isolation"
        root = lo.union(hi)
        full_index = root**3 - 3*root
        assert full_index > -2 and full_index < 2, "full-period ellipticity"
        assert all(not other.overlaps(full_index) for other in full_period_indices), "full-period separation"
        full_period_indices.append(full_index)
        print("One-third index strictly inside", left, right, "| full-period index", full_index)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable inclusion checks.")
    u = list(map(A, CENTER))
    box = [x+A(0,RADIUS) for x in u]
    # The physical velocities cannot be a single angular rate times Jq.
    assert not (box[3]*box[1]-box[4]*box[0]).contains(0), "independence of time and rotation"
    f, _, _, _ = shooting(u, False)
    _, jac, b, clearance = shooting(box, True)
    inverse = jac.mid().inv()
    defect = M([[int(i==j) for j in range(6)] for i in range(6)]) - inverse*jac
    contraction = max(sum(abs(defect[i,j]).upper() for j in range(6)).upper() for i in range(6))
    residual = max(abs(x).upper() for x in (inverse*f).entries())
    assert contraction < 1 and residual+contraction*RADIUS < RADIUS, "fixed-point inclusion"
    print("Preconditioned residual <=", residual)
    print("Contraction norm <=", contraction)
    print("Certified shooting box radius", RADIUS)
    assert clearance > A("0.3589")
    print("Every pair stays farther apart than 0.3589.")
    print("The binary centers turn through pi/3 per reflected arc; the labelled period is primitive.")
    stability(b)
    print("PASS: existence, collision clearance, and reduced planar linear stability.")

