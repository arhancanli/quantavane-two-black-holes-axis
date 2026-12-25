# The change of b along the axis, and the factor 1.088. Floating point; no proof depends on this program.
#
# Part 1. Schwarzschild-de Sitter space with Lambda = 3 and mass M, f = 1 - 2M/r - r^2. Light rays run from the point r = x of the
#   axis (north of the black hole) to the circle with the polar angle e on the cosmological horizon. With the affine parameter s in
#   [0,C]:  r'' = L^2/r^3 - 3ML^2/r^4,  angle' = L/r^2,  beta = N(V rho)/V,  b = mean of beta. The derivative of b with respect to
#   the length along the axis (differences of rays to the same circle) is compared with
#        int theta' beta (beta - b)  +  (1/2) int (rho theta/rho') beta'^2 ,     theta = w/rho',  w'' = -(rho''/rho) w,
#   Proposition 9 of the paper. Negative M occurs only as a test of the formula. Controls: three wrong formulas.
# Part 2. The same integrals for small M at a fixed point x: they are of second order in M.
# Part 3. Unit 12 pi/Lambda for areas. The largest X = a + b + c + sqrt(c(a+b)) if c > 1/3 (one horizon larger than 4 pi/Lambda)
#   under the inequalities that are known: the one for pairs, Theorem 1, a + b < c and (T7) of the area paper. Controls: without the
#   last one, and without the last two, the value is larger.
import sys
import numpy as np
from scipy.integrate import solve_ivp

bad = 0
def say(ok, text):
    global bad
    if not ok: bad += 1
    print(('ok      ' if ok else 'FAILED  ') + text, flush=True)

# ---------------------------------------------------------------- light rays
def horizons(M):
    r = np.sort([z.real for z in np.roots([1., 0., -1., 2*M]) if abs(z.imag) < 1e-9]); return (r[1] if M > 0 else 0.), r[-1]

def trace(M, x, psi, rc, dense=False, tol=1e-11):
    f = 1 - 2*M/x - x*x; L = x*np.sin(psi)/np.sqrt(f)
    def rhs(s, y):
        r, rp, ph, _ = y; F = 1 - 2*M/r - r*r; Fp = 2*M/r**2 - 2*r
        return [rp, L*L/r**3 - 3*M*L*L/r**4, L/r**2, -L*(Fp/2 + F/r)*np.sin(ph) + rp*np.cos(ph)]
    def out(s, y): return y[0] - rc
    out.terminal = True; out.direction = 1
    so = solve_ivp(rhs, [0, 40], [x, np.cos(psi), 0., 0.], method='DOP853', events=out, rtol=tol, atol=tol/10, dense_output=dense)
    if len(so.t_events[0]) == 0: return None
    y = so.y_events[0][0]; C = so.t_events[0][0]
    return y[2], C, y[3]/C, L, so                                        # angle at the horizon, C, b, L, solution

def ray_to(M, x, e, rc, guess=None):
    if guess is None:                                                    # coarse search for the first ray that reaches the angle e
        old = None
        for p in np.linspace(.02, 2.9, 25):
            t = trace(M, x, p, rc, tol=1e-6)
            if t is None: return None
            if t[0] >= e: break
            old = p
        else: return None
        guess = p if old is None else (old + p)/2
    p0, p1 = guess - 1e-3, guess + 1e-3
    e0, e1 = trace(M, x, p0, rc), trace(M, x, p1, rc)
    for _ in range(30):
        if e0 is None or e1 is None: return None
        if abs(e1[0] - e) < 1e-12 or p1 == p0: break
        p2 = p1 - (e1[0] - e)*(p1 - p0)/(e1[0] - e0[0]); p0, e0 = p1, e1; p1 = p2; e1 = trace(M, x, p1, rc)
    return p1 if e1 is not None and abs(e1[0] - e) < 1e-10 else None

def integrals(M, x, e, rc, psi):
    ph, C, b, L, so = trace(M, x, psi, rc, dense=True)
    s = np.linspace(0, C, 2001); r, rp, ang, _ = so.sol(s)
    mu = lambda q: 3*M*L*L/so.sol(q)[0]**5                               # rho'' = -mu rho, w'' = mu w
    back = solve_ivp(lambda t, y: [-y[1], -mu(C - t)*y[0]], [0, C], [0., -1.], method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
    w, wp = back.sol(C - s); norm = np.sin(psi)/w[0]; w = w*norm; wp = wp*norm
    F, Fp = 1 - 2*M/r - r*r, 2*M/r**2 - 2*r
    rho = r*np.sin(ang); rhop = rp*np.sin(ang) + L*np.cos(ang)/r
    beta = -L*(Fp/2 + F/r)*np.sin(ang) + rp*np.cos(ang)                  # Fp/2 + F/r = 1/r - M/r^2 - 2r
    betap = ((L/r**2 - 2*M*L/r**3 + 2*L)*rp*np.sin(ang) - (1/r - M/r**2 - 2*r)*np.cos(ang)*L*L/r**2
             + (L*L/r**3 - 3*M*L*L/r**4)*np.cos(ang) - rp*np.sin(ang)*L/r**2)
    th = w/rhop; thp = wp/rhop + mu(s)*rho*w/rhop**2
    S = lambda q: (s[1]/3)*(q[0] + q[-1] + 4*q[1:-1:2].sum() + 2*q[2:-1:2].sum())/C
    return b, S(thp*beta*beta), b*S(thp*beta), S(.5*rho*th/rhop*betap**2), rhop.min()

print('Part 1: the change of b along the axis', flush=True)
worst, wrong, rows, signs = 0., [0., 0., 0.], 0, [0, 0]
for M in (0., .02, .08, .15, -.05):
    rh, rc = horizons(M)
    for part in (.35, .7):
        x = rh + part*(rc - rh); V = np.sqrt(1 - 2*M/x - x*x)
        for e in (.4, 1.2, 2.):
            psi = ray_to(M, x, e, rc)
            if psi is None: continue
            h, vals = 2e-3, []
            for k in (-2, -1, 1, 2):
                p = ray_to(M, x + k*h, e, rc, psi)
                vals.append(None if p is None else trace(M, x + k*h, p, rc)[2])
            if None in vals: continue
            b, q1, q2, q3, low = integrals(M, x, e, rc, psi)
            if low <= 0: continue                                        # the formula assumes rho' > 0 along the ray
            num = V*(vals[0] - 8*vals[1] + 8*vals[2] - vals[3])/(12*h); good = q1 - q2 + q3
            rows += 1; worst = max(worst, abs(num - good))
            for i, z in enumerate((q1 - q2 - q3, q1 + q3, q1 - q2 + 2*q3)): wrong[i] = max(wrong[i], abs(num - z))
            if M > 0: signs[int(num < 0)] += 1
            print('        M=%5.2f x=%.3f e=%.1f  b=%8.5f  difference=%10.7f  formula=%10.7f' % (M, x, e, b, num, good), flush=True)
say(rows >= 20, 'number of rays compared: %d' % rows)
say(worst < 1e-6, 'largest error of the formula: %.1e' % worst)
for z, t in zip(wrong, ('sign of the second integral changed', 'beta^2 in the place of beta (beta - b)', 'second integral without the factor 1/2')):
    say(z > 1e-2, 'control, must differ: %s: %.3f' % (t, z))
print('        for M > 0: b increases to the north in %d cases, decreases in %d' % tuple(signs), flush=True)

print('Part 2: small masses, fixed point x = 0.5', flush=True)
for e in (.7, 1.6):
    v = []
    for M in (.008, .004, .002):
        rc = horizons(M)[1]; psi = ray_to(M, .5, e, rc); b, q1, q2, q3, low = integrals(M, .5, e, rc, psi); v.append(q1 - q2 + q3)
    r1, r2 = v[0]/v[1], v[1]/v[2]
    say(abs(r2 - 4) < .15 and abs(r2 - 4) < abs(r1 - 4), 'e=%.1f: change / M^2 = %.5f, quotients for M and M/2: %.3f, %.3f (second order: 4)' % (e, v[2]/.002**2, r1, r2))

print('Part 3: one horizon larger than 4 pi/Lambda', flush=True)
phi = lambda a: np.where(a < .5, (1 - a - np.sqrt(np.maximum(a*(2 - 3*a), 0)))/2, 0.)
p = lambda a: (2 - a - np.sqrt(np.maximum(a*(4 - 3*a), 0)))/2
def T7(q2):
    P = (1 + 2*q2)**1.5; q3 = q2**1.5; return (P + 5 - 6*q3)/(3*(P + 1 - 2*q3))
X = lambda S, c: S + c + np.sqrt(S*c)
def largest_sum(c):
    # largest a + b, a >= b > 0, with c <= phi(a) + phi(b), c <= p(a): b <= phi(c - phi(a)) if c > phi(a); phi and p are their own inverses
    a = np.linspace(1e-6, 1, 801)*p(c); gap = c - phi(a)
    return (a + np.minimum(a, np.where(gap > 0, phi(np.maximum(gap, 0)), a))).max()
def maximum(size, t7):
    lo, hi, best = 1/3 + 1e-9, 1 - 1e-6, (0, 0, 0)
    for _ in range(4):
        cs = np.linspace(lo, hi, 201)
        for c in cs:
            S = np.linspace(1e-6, 1, 2001)*(min(largest_sum(c), c) if size else largest_sum(c))
            if t7: S = S[c <= T7(S/c)]
            if len(S) and X(S[-1], c) > best[0]: best = (X(S[-1], c), c, S[-1])     # X increases with S
        d = 3*(cs[1] - cs[0]); lo, hi = max(1/3 + 1e-9, best[1] - d), min(1 - 1e-6, best[1] + d)
    return best
m1, m2, m3 = maximum(True, True), maximum(True, False), maximum(False, False)
say(1.087 < m1[0] < 1.088, 'largest X = %.4f at c = %.4f, a + b = %.4f' % m1)
c = m1[1]; a = p(c); b = phi(c - phi(a))
say(abs(a + b - m1[2]) < 1e-3 and abs(c - T7((a + b)/c)) < 1e-3, 'there c = p(a), c = phi(a) + phi(b) and (T7) is an equality: a = %.4f, b = %.4f' % (a, b))
say(m2[0] > m1[0] + .004, 'control, must be larger: without (T7) %.4f at c = %.4f' % m2[:2])
say(1.1026 < m3[0] < 1.1028, 'control, must be the number of Corollary 3: also without a + b < c %.4f at c = %.4f' % m3[:2])
rng = np.random.default_rng(5); a, b, c = rng.uniform(0, .5, 200000), rng.uniform(0, .5, 200000), rng.uniform(1/3, 1, 200000)
ok = (c <= phi(a) + phi(b)) & (c <= p(a)) & (c <= p(b)) & (a + b < c); ok[ok] = c[ok] <= T7((a[ok] + b[ok])/c[ok])
top = X(a[ok] + b[ok], c[ok]).max()
say(ok.sum() > 1000 and top <= m1[0] + 1e-4, 'random areas that satisfy everything: %d, largest X = %.4f' % (ok.sum(), top))
print('RESULT ' + ('ALL CHECKS PASSED' if bad == 0 else '%d CHECKS DID NOT PASS' % bad), flush=True)
sys.exit(bad > 0)
