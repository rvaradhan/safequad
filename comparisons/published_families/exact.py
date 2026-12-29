import csv, random
from mpmath import mp, mpf, cos, sin, exp, atan, pi, besselj, gamma, sqrt, quad, log, inf, linspace
mp.dps = 40
def g1(fam, a, u):
    if fam == 'product': return a*(atan(a*(1-u)) + atan(a*u))
    if fam == 'gaussian': return sqrt(pi)/(2*a)*(mp.erf(a*(1-u)) + mp.erf(a*u))
    if fam == 'c0': return (2 - exp(-a*u) - exp(-a*(1-u)))/a
    if fam == 'discontinuous': return (exp(a*u) - 1)/a
def exact(r):
    fam = r['family']
    if r['set'] == 'genz':
        a = [mpf(r['a1'])] + ([mpf(r['a2'])] if r['dim'] == '2' else [])
        u = [mpf(r['u1'])] + ([mpf(r['u2'])] if r['dim'] == '2' else [])
        if fam == 'oscillatory':
            v = cos(2*pi*u[0] + sum(a)/2)
            for x in a: v *= 2*sin(x/2)/x
            return v
        if fam == 'corner':
            if len(a) == 1: return 1/(1 + a[0])
            return (1 - 1/(1+a[0]) - 1/(1+a[1]) + 1/(1+a[0]+a[1]))/(2*a[0]*a[1])
        v = mpf(1)
        for x, y in zip(a, u): v *= g1(fam, x, y)
        return v
    t = mpf(r['alpha']); two = mpf(2); four = mpf(4)
    return {'f1': lambda: 1/(t+1)**2,
            'f2': lambda: atan((4-pi)*four**(t-1)) + atan(pi*four**(t-1)),
            'f3': lambda: pi*besselj(0, two**t),
            'f7': lambda: ((two/3)**(t+1) + (mpf(1)/3)**(t+1))/(t+1),
            'f8': lambda: ((1-pi/4)**(t+1) + (pi/4)**(t+1))/(t+1),
            'f9': lambda: pi/sqrt((1+two**(-t))**2 - 1),
            'f10': lambda: two**(t-2)*gamma(t/2)**2/gamma(t),
            'f11': lambda: gamma(t),
            'f12': lambda: (20*sin(two**t) - two**t*cos(two**t) + two**t*exp(-20))/(400 + four**t),
            'f13': lambda: pi*cos(two**(t-1))*besselj(0, two**(t-1)),
            'f15': lambda: two**(3*t+1),
            'f16': lambda: mpf(10)**(-t)*(1-t)*pi/sin(pi*t)}[fam]()
def numeric(r):
    """independent check by numerical integration (one-dimensional factors for Genz)"""
    fam = r['family']
    if r['set'] == 'genz':
        a1, u1 = mpf(r['a1']), mpf(r['u1'])
        def one(a, u):
            if fam == 'product': f = lambda x: 1/(a**-2 + (x-u)**2)
            elif fam == 'gaussian': f = lambda x: exp(-a*a*(x-u)**2)
            elif fam == 'c0': f = lambda x: exp(-a*abs(x-u))
            elif fam == 'discontinuous': return quad(lambda x: exp(a*x), linspace(0, u, 60))
            pts = sorted({mpf(0), u, mpf(1)} | {u + s*k/a for s in (-1, 1) for k in (1, 3, 8, 20, 60, 200) if 0 < u + s*k/a < 1})
            return quad(f, pts)
        if fam == 'oscillatory':
            if r['dim'] == '1': return quad(lambda x: cos(2*pi*u1 + a1*x), linspace(0, 1, 120))
            a2 = mpf(r['a2'])
            inner = lambda x: (sin(2*pi*u1 + a1*x + a2) - sin(2*pi*u1 + a1*x))/a2
            return quad(inner, linspace(0, 1, 120))
        if fam == 'corner':
            pts = [0, mpf('0.001'), mpf('0.01'), mpf('0.1'), 1]
            if r['dim'] == '1': return quad(lambda x: (1+a1*x)**-2, pts)
            a2 = mpf(r['a2'])
            return quad(lambda x: ((1+a1*x)**-2 - (1+a1*x+a2)**-2)/(2*a2), pts)
        v = one(a1, u1)
        return v if r['dim'] == '1' else v*one(mpf(r['a2']), mpf(r['u2']))
    t = mpf(r['alpha']); w = mpf(2)**t
    if fam == 'f1': return quad(lambda s: s*exp(-(t+1)*s), [0, 1, 5, 20, 100, inf])
    if fam == 'f2':
        c = pi/4; e = mpf(4)**-t
        return sum(quad(lambda s: 1/mp.cosh(s), [0, mp.asinh(L/e)/2, mp.asinh(L/e)]) for L in (c, 1-c))
    if fam == 'f3': return quad(lambda x: cos(w*sin(x)), linspace(0, pi, 300))
    if fam in ('f7', 'f8'):
        c = mpf(1)/3 if fam == 'f7' else pi/4
        return sum(quad(lambda s: exp(-(t+1)*s), [0, 5, 20, 100, 400])*L**(t+1) for L in (c, 1-c))
    if fam == 'f9': return quad(lambda s: 1/(1 - cos(s) + 1/w), [0] + [k/sqrt(w) for k in (1, 4, 16, 64) if k/sqrt(w) < 3] + [pi])
    if fam == 'f10': return quad(lambda s: exp(-t*s)/sqrt(1 - exp(-2*s)), [0, mpf('0.01'), 1, 5, 20, 100, 1000])
    if fam == 'f11': return quad(lambda s: exp(-exp(s) + t*s), [-1000, -100, -20, -5, 0, 2, 5])
    if fam == 'f12': return quad(lambda x: exp(20*(x-1))*sin(w*x), linspace(0, 1, 300))
    if fam == 'f13': return quad(lambda s: 2*cos(w*sin(s)**2), linspace(0, pi/2, 300))
    if fam == 'f15': return quad(lambda x: x*x*exp(-x/w), [0, w, 5*w, 20*w, 60*w, 150*w])
    if fam == 'f16': return quad(lambda s: exp(t*s)/(1+10*exp(s))**2, [-1000, -100, -20, -5, 0, 5, 20, 100, 1000])
rows = list(csv.DictReader(open('problems.csv')))
with open('exact.csv', 'w') as h:
    h.write('id,exact\n')
    for r in rows: h.write('%s,%s\n' % (r['id'], mp.nstr(exact(r), 20)))
random.seed(1); groups = {}
for r in rows: groups.setdefault((r['dim'], r['family']), []).append(r)
mp.dps = 30; worst = 0; n = 0
for key in groups:
    for r in random.sample(groups[key], 3):
        e = exact(r); d = abs(numeric(r)/e - 1); n += 1; worst = max(worst, d)
        if d > mpf('1e-14'): print('CHECK', key, r['alpha'], r['a1'], r['a2'], mp.nstr(e, 15), mp.nstr(d, 3))
print(n, 'exact values checked by numerical integration; largest relative difference', mp.nstr(worst, 3))
