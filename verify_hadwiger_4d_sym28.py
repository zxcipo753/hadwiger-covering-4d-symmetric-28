"""Exact arithmetic for the four-dimensional illumination note. Python 3.8+."""
from itertools import combinations, product
from math import isqrt
from fractions import Fraction as F


C = 100000
CUT = 93000
KAPPA = 99900
PAD = 668
QVALUES = (4610, 4650, 4690, 4730, 4770, 4810, 4850, 4895, 4935,
           4975, 5020, 5060, 5105, 5145, 5190, 5230, 5275, 5320,
           5365, 5405, 5450, 5495, 5540, 5585, 5630, 5680, 5725,
           5770, 5820, 5865, 5910, 5960, 6005)
MULT = ((30, 0), (31, 10), (32, 20), (34, 40), (37, 65), (40, 90),
        (42, 115), (45, 140), (48, 160), (51, 180), (55, 200), (57, 215), (58, 225), (59, 240))


def ceilroot(n):
    if n < 0:
        raise RuntimeError("negative squared length")
    return 1 + isqrt(n - 1) if n else 0


def t15sign(x, b):
    # T5, then T3, then the polynomial of cos(15 degrees).
    u = 16*x**5 - 20*x**3*b**2 + 5*x*b**4
    y = 4*u**3 - 3*u*b**10
    return (4*y*y - 2*b**30)**2 - 3*b**60


def trig():
    b = 10**60
    l, u = 999*b//1000, b
    if not (t15sign(l, b) < 0 < t15sign(u, b)):
        raise RuntimeError("cosine bracket")
    while u-l > 1:
        v = (u+l)//2
        if t15sign(v, b) < 0:
            l = v
        else:
            u = v
    lo, hi = [b, l], [b, u]
    for j in range(2, 91):
        if lo[-1] <= 0:
            raise RuntimeError("premature nonpositive cosine")
        a = (2*l*lo[-1])//b - hi[-2]
        z = (2*u*hi[-1]+b-1)//b - lo[-2]
        lo.append(a)
        hi.append(z)
    if not lo[90] <= 0 <= hi[90]:
        raise RuntimeError("right angle interval")
    lo[90] = hi[90] = 0
    return tuple((max(0, a*C//b), min(C, (z*C+b-1)//b))
                 for a, z in zip(lo, hi))


def validate_trig(bounds, enclosing):
    if len(bounds) != 91:
        raise RuntimeError("missing angle")
    if bounds[0] != (C, C):
        raise RuntimeError("incorrect pole")
    if bounds[-1] != (0, 0):
        raise RuntimeError("incorrect equator")
    for (a, b), (l, u) in zip(bounds, enclosing):
        if a > l:
            raise RuntimeError("unsafe cosine minorant")
        if b < u:
            raise RuntimeError("unsafe cosine majorant")
        if b-a > 2:
            raise RuntimeError("cosine precision loss")


def row(i):
    p = 4600-20*i if i < 27 else (4030+42*(i-27) if i < 32 else 4235-6*(i-32))
    if i == 33:
        return (33000, 34000, 42360, 60160)
    return (1000*i, 1000*(i+1), p*10, (QVALUES[i] if i < 33 else 6010)*10)


def partition(rows):
    if rows[0][0] != 0:
        raise RuntimeError("orthogonal pair missing")
    if 3*rows[-1][1] < 2*C:
        raise RuntimeError("pair endpoint missing")
    if any(a[1] != b[0] for a, b in zip(rows, rows[1:])):
        raise RuntimeError("pair interval gap")
    for l, u, p, q in rows:
        if not 0 <= l < u < C:
            raise RuntimeError("pair interval order")
        if not 0 < p < C:
            raise RuntimeError("invalid first tilt")
        if not 0 < q < C:
            raise RuntimeError("invalid second tilt")


def sector(starts):
    if not starts or starts[0] != 0:
        raise RuntimeError("central angle absent")
    if starts[-1] != 29:
        raise RuntimeError("sector bisector absent")
    if any(b != a+1 for a, b in zip(starts, starts[1:])):
        raise RuntimeError("sector interval gap")


def make_cell(r, j, cosines):
    l, u, p, q = r
    w = C**3//(3*(C*C-l*l))
    g, h = isqrt(KAPPA**2*(C+l)//(2*C)), isqrt(KAPPA**2*(C-u)//(2*C))
    a = isqrt(C*C-p*p)*cosines[30-j][0]//C
    b = isqrt(C*C-q*q)*cosines[j+1][0]//C
    m = 4*C-2*w+PAD
    v = (m-C)*C+w*(C+u)
    z = (m-C)*C+w*(C-l)
    return (p, q, a, b, g, h, m, v, z)


def valid_cell(r, j, cs, cell):
    l, u, p, q = r
    x, y, a, b, g, h, m, v, z = cell
    if (x, y) != (p, q):
        raise RuntimeError("tilt mismatch")
    if a <= 0 or C*C*a*a > (C*C-p*p)*cs[30-j][0]**2:
        raise RuntimeError("first ring overestimate")
    if b <= 0 or C*C*b*b > (C*C-q*q)*cs[j+1][0]**2:
        raise RuntimeError("second ring overestimate")
    if g <= 0 or 2*C*g*g > KAPPA**2*(C+l):
        raise RuntimeError("sum bisector overestimate")
    if h <= 0 or 2*C*h*h > KAPPA**2*(C-u):
        raise RuntimeError("difference bisector overestimate")
    if m <= C or m > 4*C or m % 2:
        raise RuntimeError("invalid residual mass")
    w = (4*C+PAD-m)//2
    if m*KAPPA**2 < (4*C-2*w)*C*C:
        raise RuntimeError("insufficient quadratic padding")
    if 3*w*(C*C-l*l) > C**3:
        raise RuntimeError("unavailable contact weight")
    if v < (m-C)*C+w*(C+u):
        raise RuntimeError("first residual underestimated")
    if z < (m-C)*C+w*(C-l):
        raise RuntimeError("second residual underestimated")
    if max(v, z) >= m*C:
        raise RuntimeError("residual matrix outside range")
    if v*C <= m*p*p or z*C <= m*q*q:
        raise RuntimeError("scalar envelope curvature")


def matrices(cell, axes=(True, True)):
    p, q, a, b, g, h, m, v, z = cell
    lines = [(p, 0, a), (0, q, b)]
    if axes[0]:
        lines.append((C, 0, 0))
    if axes[1]:
        lines.append((0, C, 0))
    forms = []
    for x, y, t in lines:
        forms.append((x*x-C*C+g*g, y*y-C*C+h*h, t*t-C*C, x*y+g*h, x*t, y*t))
        forms.append((m*x*x-v*C, m*y*y-z*C, m*t*t-(m-C)*C*C, m*x*y, m*x*t, m*y*t))
    return lines, forms


def sym(x, y):
    a, b, c = x
    i, j, k = y
    return (a*i, b*j, c*k, a*j+b*i, a*k+c*i, b*k+c*j)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def split(t):
    a, b, c = t
    x, y, z = add(a, b), add(b, c), add(a, c)
    return ((add(a, a), x, z), (x, add(b, b), y), (z, y, add(c, c)), (x, y, z))


def triangle(cell, stats, axes=(True, True), depth=17):
    lines, forms = matrices(cell, axes)
    if not axes[0]:
        raise RuntimeError("missing first axis")
    if not axes[1]:
        raise RuntimeError("missing second axis")

    def visit(t, level, candidates):
        stats[0] += 1
        stats[3] = max(level, stats[3])
        if all(max(x*i+y*j+z*k for x, y, z in lines) <= CUT*k for i, j, k in t):
            stats[1] += 1
            return
        a, b, c = t
        pairs = (sym(a, a), sym(a, b), sym(a, c), sym(b, b), sym(b, c), sym(c, c))
        keep = []
        for form in candidates:
            i, j, k, p, q, r = form
            vals = [i*x+j*y+k*z+p*u+q*v+r*w for x, y, z, u, v, w in pairs]
            if min(vals) > 0:
                stats[2] += 1
                return
            if max(vals) > 0:
                keep.append(form)
        if level >= depth:
            raise RuntimeError("insufficient simplex depth")
        if not keep:
            raise RuntimeError("uncovered simplex")
        for child in split(t):
            visit(child, level+1, keep)

    visit(((1, 0, 0), (0, 1, 0), (0, 0, 1)), 0, forms)


def endpoint(cell, t):
    p, q, a, b, g, h, m, v, z = cell
    if t < max(a, b):
        raise RuntimeError("support below a ring lower bound")
    x, y = ((t-a)*C+p-1)//p, ((t-b)*C+q-1)//q
    value = (m-C)*C**3+v*x*x+z*y*y-m*C*t*t
    root = ceilroot(x*x+y*y+C*C-t*t)
    return value, ceilroot(x*x+y*y), (C*root+KAPPA-1)//KAPPA


def envelope(cell, j, stats, cut=CUT):
    first = max(cell[2:4])
    if cut != CUT:
        raise RuntimeError("inconsistent scalar cutoff")
    if first >= cut:
        raise RuntimeError("scalar domain not ordered")
    if endpoint(cell, cut)[0] >= 0:
        raise RuntimeError("failed convex cutoff")
    if endpoint(cell, first)[0] < 0:
        stats[4] += 1
        return []
    lo, hi = first, cut
    while lo+1 < hi:
        t = (lo+hi)//2
        if endpoint(cell, t)[0] < 0:
            hi = t
        else:
            lo = t
    if endpoint(cell, hi)[0] >= 0:
        raise RuntimeError("uncertified upper support")
    stats[5] += 1
    ans = []
    while first < hi:
        end = min(hi, first+500)
        _, d, f = endpoint(cell, end)
        ans.append((j+1, d, max(f, endpoint(cell, first)[2])))
        first = end
    stats[6] += len(ans)
    return ans


def all_cells(cs):
    rows = [row(i) for i in range(67)]
    partition(rows)
    sector(range(30))
    stats = [0]*7
    boxes = []
    for r in rows:
        for j in range(30):
            cell = make_cell(r, j, cs)
            valid_cell(r, j, cs, cell)
            triangle(cell, stats)
            boxes.extend(envelope(cell, j, stats))
    return tuple(stats), sorted(set(boxes))


def safe(cs, boxes, r, a):
    h = ceilroot(C*C-r*r)
    return all(r*cs[t+a][0] > C*f+h*d for t, d, f in boxes)


def thresholds(cs, boxes):
    ans = [0]
    for a in range(1, 61):
        lo, hi = 0, C+1
        while lo+1 < hi:
            mid = (lo+hi)//2
            if safe(cs, boxes, mid, a):
                hi = mid
            else:
                lo = mid
        ans.append(hi)
    return ans


def validate_thresholds(cs, boxes, rs):
    if not boxes:
        raise RuntimeError("empty tail certificate")
    if max(x[0] for x in boxes) > 30:
        raise RuntimeError("tail angle beyond chart")
    if len(rs) != 61 or rs[0] != 0:
        raise RuntimeError("incomplete radius partition")
    if any(x > y for x, y in zip(rs, rs[1:])):
        raise RuntimeError("decreasing radius partition")
    for a, r in enumerate(rs[1:], 1):
        if r < 1 or r > C+1:
            raise RuntimeError("impossible radius threshold")
        if r <= C and not safe(cs, boxes, r, a):
            raise RuntimeError("unsafe exclusion arc")
        if safe(cs, boxes, r-1, a):
            raise RuntimeError("nonminimal grid threshold")
    if 49*rs[30]**2 > 30*C*C:
        raise RuntimeError("insufficient initial component")


def separation(h, a):
    if not 30 <= h < 60:
        raise RuntimeError("invalid component half length")
    if not 0 <= a <= h:
        raise RuntimeError("arc longer than component")
    if a == 0:
        return 90
    if a+h <= 60:
        return 120-h-a
    return h+1-a


def multiplier(h):
    return max(n for j, n in MULT if j <= h)


def mass_bound(cs, boxes, rs, h, a, n, angle):
    if n < 0:
        raise RuntimeError("negative averaging multiplier")
    if angle < separation(h, a):
        raise RuntimeError("unjustified angular restriction")
    if rs[a] > C:
        raise RuntimeError("infeasible radius class")
    r = min(C, rs[a+1])
    u = ceilroot(C*C-rs[a]*rs[a])
    z = max(min(C*f, r*cs[max(0, 90-angle-t)][1]+u*d) for t, d, f in boxes)
    top = 49*(100*r*r*C*C+n*z*z)
    bottom = 15*(200+n)*C**4
    if top >= bottom:
        raise RuntimeError("non-strict second moment bound")
    return F(top, bottom)


def moment_checks(cs, boxes, rs):
    records = []
    for h in range(30, 60):
        for a in range(h+1):
            if rs[a] <= C:
                ratio = mass_bound(cs, boxes, rs, h, a, multiplier(h), separation(h, a))
                records.append((ratio, h, a))
    return len(records), max(records)


def poly_edge_check(cell, counts):
    # Independent check at support one. The coordinates below have a common
    # positive denominator. Each slice is a box varying affinely with z.
    p, q, a, b, g, h, m, v, w = cell
    cap = F(C, CUT)
    cuts = sorted({F(0), cap, min(cap, F(C-p, a)), min(cap, F(C-q, b))})
    layers = []
    for height in cuts:
        i, j = height.numerator, height.denominator
        den = p*q*j
        z = p*q*i
        x = min(den, q*(C*j-a*i))
        y = min(den, p*(C*j-b*i))
        if min(x, y) <= 0:
            raise RuntimeError("empty box in independent check")
        layers.append([(s*x, t*y, z, den) for s, t in product((0, 1), repeat=2)])

    def flags(pt):
        x, y, z, d = pt
        r = x*x+y*y+z*z-d*d
        one = (g*x+h*y)**2 > C*C*r
        retained = (4*C+PAD-m)//2
        l = (C+upper)*x*x+(C-lower)*y*y
        two = C*C*(x*x+y*y+z*z)-retained*l > C*m*r
        return int(one)+2*int(two)

    # Reconstruct the relaxation coefficients from the two stored residuals.
    weight = (4*C+PAD-m)//2
    upper = (v-(m-C)*C)//weight-C
    lower = C-(w-(m-C)*C)//weight
    if not (0 <= lower < upper < C):
        raise RuntimeError("residual reconstruction failed")

    def edge(x, y, u, z, depth):
        if not u or not z:
            raise RuntimeError("independent endpoint failure")
        counts[2] = max(counts[2], depth)
        if u & z:
            counts[1] += 1
            return
        if depth >= 24:
            raise RuntimeError("independent edge depth")
        mid = tuple((a+b)//2 for a, b in zip(x, y))
        f = flags(mid)
        edge(x, mid, u, f, depth+1)
        edge(mid, y, f, z, depth+1)

    for low, high in zip(layers, layers[1:]):
        for i, j in ((0, 1), (0, 2), (1, 3), (2, 3)):
            for layer in (low, high):
                x, y = layer[i], layer[j]
                counts[0] += 1
                edge(tuple(t << 24 for t in x), tuple(t << 24 for t in y),
                     flags(x), flags(y), 0)
        for x, y in zip(low, high):
            counts[0] += 1
            edge(tuple((t*y[3]) << 24 for t in x), tuple((t*x[3]) << 24 for t in y),
                 flags(x), flags(y), 0)


def edge_replay(cs):
    counts = [0, 0, 0]
    for i in range(67):
        for j in range(30):
            poly_edge_check(make_cell(row(i), j, cs), counts)
    return tuple(counts)


# Finite tests for the other constructions and the obstructions.
def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


def neg(x):
    return tuple(-i for i in x)


def unit(i, dim=4):
    return tuple(int(j == i) for j in range(dim))


SIGNS = tuple(product((-1, 1), repeat=4))
AXES = tuple(tuple(s*x for x in unit(i)) for i in range(4) for s in (-1, 1))
ROOTS = tuple(x for x in product((-1, 0, 1), repeat=4) if dot(x, x) == 2)
TRIPLES = tuple(x for x in product((-1, 0, 1), repeat=4) if dot(x, x) == 3)
HALF = tuple(s for s in SIGNS if s[0]*s[1]*s[2]*s[3] == 1)
NSTARS = tuple(tuple(s*(3 if j == i else (1 if j > i else -1)) for j in range(4))
               for s in (-1, 1) for i in range(4))


def cube_sandwich(code):
    for a, b, c in code:
        if a*a+3*b*b != c*c:
            raise RuntimeError("parity line norm")
    counts = []
    best = F(0)
    for (a, b, c), (d, e, f) in (code, code[::-1]):
        lines = ((a*f, b*f, b*f, b*f), (-d*c, e*c, e*c, e*c),
                 (d*c, e*c, e*c, -e*c))
        cuts = [(1, 0, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1)]
        cuts.extend(tuple(u-v for u, v in zip(x, y)) for x, y in combinations(lines, 2))
        points = set()
        for side in (0, 1):
            rows = cuts+[(1, -1, 0, 0)]
            for normals in combinations(rows, 3):
                mat = list(normals)+[unit(side)]
                den = det(mat)
                if not den:
                    continue
                y = tuple(F((-1)**(j+3)*det([q[:j]+q[j+1:] for q in normals]), den)
                          for j in range(4))
                if all(dot(r, y) >= 0 for r in cuts[:4]) and max(y) == 1:
                    points.add(y)
        for y in points:
            h = F(max(dot(x, y) for x in lines), c*f)
            best = max(best, dot(y, y)-h*h)
        counts.append(len(points))
    if best >= 1:
        raise RuntimeError("lost strict cube residual")
    return tuple(counts), best


PARITY = ((59, 40, 91), (13, 20, 37))


def chamber(lower):
    rows = [(1, 0, 0, 0, 1), (-1, 0, 0, 0, 0), (0, 1, 0, 0, 1),
            (0, -1, 1, 0, 0), (0, 0, -1, 1, 0), (0, 0, 0, -1, 0),
            (1, 1, 1, 1, 2)]
    side = (12, 0, -4, -4, 3)
    return rows+[side if lower else neg(side)]


def vertices(rows):
    ans = set()
    for eq in combinations(rows, 4):
        denom = det([r[:4] for r in eq])
        if denom:
            x = tuple(F(det([r[:i]+(r[4],)+r[i+1:4] for r in eq]), denom)
                      for i in range(4))
            if all(dot(r[:4], x) <= r[4] for r in rows):
                ans.add(x)
    return sorted(ans)


def cell_norm(x):
    return max(max(map(abs, x)), F(sum(map(abs, x)), 2))


def chamber_check(lower, d, bound, target):
    pts = vertices(chamber(lower))
    if len(pts) != target:
        raise RuntimeError("cell vertex count")
    tight = 0
    for x in pts:
        best = min(cell_norm(tuple(v-F(k*i, 12) for v, i in zip(x, d))) for k in range(13))
        if lower and best > bound:
            raise RuntimeError("horizontal cell penetration")
        if not lower and best > bound:
            raise RuntimeError("tilted cell penetration")
        tight += int(best == bound)
    return tight


def illuminates(x, d, normals, support):
    return all(dot(n, d) > 0 for n in normals if dot(n, x) == support)


def test_poly(pts, ds, normals, rhs, bound, kind):
    loads = [sum(illuminates(x, d, normals, rhs) for x in pts) for d in ds]
    if max(loads) > bound:
        raise RuntimeError("direction capacity")
    if not all(any(illuminates(x, d, normals, rhs) for d in ds) for x in pts):
        if kind == 0:
            raise RuntimeError("uncovered cube vertex")
        if kind == 1:
            raise RuntimeError("uncovered axial vertex")
        raise RuntimeError("uncovered root vertex")
    return sum(loads)


def root_tests():
    normals = SIGNS+tuple(tuple(2*i for i in a) for a in AXES)
    cube = test_poly(SIGNS, SIGNS, AXES, 1, 1, 0)
    cross = test_poly(AXES, AXES, SIGNS, 1, 1, 1)
    star = test_poly(ROOTS, NSTARS, normals, 2, 3, 2)
    if any(illuminates(x, d, normals, 2) for x in ROOTS for d in AXES+SIGNS):
        raise RuntimeError("weak root signs accepted")
    return cube, cross, star


def rational_octagon(vectors):
    if len(vectors) != 8:
        raise RuntimeError("octagon cardinality")
    if any(dot(v, v) != 29**2 for v in vectors):
        raise RuntimeError("octagon norm")
    if any(vectors[i+4] != neg(vectors[i]) for i in range(4)):
        raise RuntimeError("octagon antipodes")
    pairs = list(zip(vectors, vectors[1:]+vectors[:1]))
    if any(det([v, w]) <= 0 for v, w in pairs):
        raise RuntimeError("octagon orientation")
    if min(dot(v, w) for v, w in pairs) != 20*29:
        raise RuntimeError("octagon largest gap")


OCT = ((29, 0), (20, 21), (0, 29), (-21, 20), (-29, 0), (-20, -21),
       (0, -29), (21, -20))


def class_checks():
    rational_octagon(OCT)
    # Signed tail and tilted vectors, with the first coordinate distinguished.
    tall = tuple((2*s[0],)+s[1:] for s in HALF)
    flat = tuple((0,)+s for s in product((-1, 1), repeat=3))
    if len(set(tall+flat)) != 16:
        raise RuntimeError("cell code size")
    for s in SIGNS:
        for i in range(1, 4):
            if not any(all(d[j]*s[j] > 0 for j in range(4) if j != i) for d in tall):
                raise RuntimeError("tilted sign completion")
    lower = chamber_check(True, (0, 1, 1, 1), F(3, 4), 11)
    upper = chamber_check(False, (2, 1, 1, -1), F(3, 4), 10)
    # Verify the stated dual witnesses by linear inequalities n.d = 0.
    for d in tall+flat:
        x = (1, 1, 0, 0)
        normals = SIGNS+tuple(tuple(2*i for i in a) for a in AXES)
        # n ranges over convex combinations of two doubled polar vertices.
        if not dual_witness(x, d, normals, F(3, 2)):
            raise RuntimeError("cell equality example")
    for d in AXES+HALF:
        if not dual_witness((2, 2, 1, -1), d, SIGNS, 4):
            raise RuntimeError("octahedral equality example")
    return lower, upper


def dual_witness(x, d, normals, value):
    for a in normals:
        i = dot(a, d)
        if i == 0 and dot(a, x) >= value:
            return True
        if i > 0:
            for b in normals:
                j = dot(b, d)
                if j < 0 and i*dot(b, x)-j*dot(a, x) >= (i-j)*value:
                    return True
    return False


def frame_checks():
    total = 0
    for x in TRIPLES:
        if x < neg(x):
            continue
        for group in combinations(AXES+(x, neg(x)), 4):
            if abs(det(group)) > 1:
                raise RuntimeError("cross determinant excess")
            total += 1
    demands = AXES+TRIPLES
    count = 0
    # One common linear separator of the two outward ray sets, using
    # signed coordinate forms of dual infinity norm at most one.
    for x, y in combinations(demands, 2):
        if not any(dot(n, x) >= 1 and dot(n, y) <= -1
                   for n in AXES+ROOTS+TRIPLES+SIGNS):
            raise RuntimeError("no separating signed row")
        count += 1
    return total, count


def graph_tests():
    edges = list(combinations(range(3), 2))
    census = []
    for mask in range(8):
        chosen = [e for k, e in enumerate(edges) if mask & (1 << k)]
        stable = [x for x in product((0, 1), repeat=3)
                  if all(x[i]*x[j] == 0 for i, j in chosen)]
        m = len(chosen)
        if len(stable) != (8, 6, 5, 4)[m]:
            raise RuntimeError("stable set census")
        # In the two intermediate cases check the centered bases of the
        # segment product and the bipyramid, respectively.
        if m == 1:
            i, j = chosen[0]
            k = 3-i-j
            if {(x[i], x[j], 2*x[k]-1) for x in stable} != {
                    (a, b, t) for a, b in ((0, 0), (1, 0), (0, 1)) for t in (-1, 1)}:
                raise RuntimeError("single edge prism")
        if m == 2:
            i = next(j for j in range(3) if all(j in e for e in chosen))
            if {tuple(2*x[k]-1 for k in range(3) if k != i) for x in stable if not x[i]} != set(
                    product((-1, 1), repeat=2)):
                raise RuntimeError("path square base")
        census.append(2*len(stable))
    return tuple(census)


def lift_test(ws):
    private = []
    ok = 0
    for x in SIGNS:
        if len(set(x)) == 1:
            continue
        choices = []
        for i, w in enumerate(ws):
            lo = max(-t for s, t in zip(x, w) if s < 0)
            hi = min(-t for s, t in zip(x, w) if s > 0)
            if lo < hi:
                choices.append((i, lo, hi))
        if not choices:
            raise RuntimeError("unlit projected corner")
        ok += 1
        if len(choices) == 1 and choices[0][0] == 0:
            private.append(choices[0][1:])
    if sorted(private) != [(-3, -1), (-1, 1), (1, 3)]:
        raise RuntimeError("lost private slope intervals")
    return ok


BASE = ((3, 1, -1, -3), (1, -1, -1, 1), (-1, 3, -3, 1), (0, 1, -1, 0))
LIFTS = BASE+tuple(map(neg, BASE))


def replace(seq, i, item):
    return seq[:i]+(item,)+seq[i+1:]


def uniform_step(rows, cs, radius, step, dilation):
    if any(not 40000 <= p <= 46000 for l, u, p, q in rows):
        raise RuntimeError("outside step first tilt range")
    if any(not 46000 <= q <= 60160 for l, u, p, q in rows):
        raise RuntimeError("outside step second tilt range")
    for p, j, b in ((46000, 30, 76), (60160, 30, 69),
                    (46000, 15, 85), (60160, 15, 77)):
        if (C*C-p*p)*cs[j][0]**2*100**2 < b*b*C**4:
            raise RuntimeError("step support coefficients")
    if radius != F(KAPPA, C) or radius != F(999, 1000):
        raise RuntimeError("unverified uniform radius")
    limit = F(51, 20)
    for z in (F(18, 25), F(1)):
        for a, b in ((40, 85), (46, 77)):
            if 1+z*z+F(100-b*z, a)**2 > limit:
                raise RuntimeError("middle ordinate bound")
    if 2+F(18, 25)**2 > limit or F(24, 40)**2+F(31, 46)**2+F(100, 77)**2 > limit:
        raise RuntimeError("outer ordinate bound")
    if not 0 < dilation < 1:
        raise RuntimeError("improper homothety")
    if step <= 0 or (limit-1)*step*step >= dilation*dilation:
        raise RuntimeError("excessive common step")
    if 2*(1-dilation) > step*(1-radius):
        raise RuntimeError("unsupported shrinking margin")


def phase_test(signs, mass, length, code):
    # For the eight sign lines only products of signs and squared
    # coordinate lengths enter the tensor, so all tests are rational.
    if len(signs) != 8 or len(set(signs)) != 8 or any(s[0] != 1 for s in signs):
        raise RuntimeError("incomplete tail decomposition")
    if any(sum(s[i]*s[j] for s in signs) for i, j in combinations(range(4), 2)):
        raise RuntimeError("uncancelled contact covariance")
    if 10*mass != 4 or mass*F(8, 9) < F(1, 3):
        raise RuntimeError("phase weights")
    a = (7, 11, 15, 15)
    b = (2, 1, 0, 0)
    if sum(a) != 48 or any(mass*(F(2*x, 3)+F(y, 6)) != 1 for x, y in zip(b, a)):
        raise RuntimeError("phase identity")
    if length**2*F(15, 48) > 1:
        raise RuntimeError("phase spike outside slabs")
    p, q = (F(t, C) for t in code[2:])
    if length**2*min(q*q, (1+3*p*p)*F(1, 4)) <= 1:
        raise RuntimeError("phase miss not strict")
    if length**2*p*p >= 1:
        raise RuntimeError("phase repair did not enter")


def deletion_test(code):
    if any(3*b <= C or 2*b*b >= C*C or 9*b >= 7*C for b in code[2:]):
        raise RuntimeError("deletion criterion")


PHASE_SIGNS = tuple(s for s in SIGNS if s[0] == 1)


def mutations(cs, boxes, radii):
    seen = set()

    def reject(label, test, *args):
        if label in seen:
            raise RuntimeError("duplicate control")
        try:
            test(*args)
        except RuntimeError as error:
            if type(error) is not RuntimeError or error.args != (label,):
                raise RuntimeError("misdiagnosed mutation") from error
            seen.add(label)
            return
        raise RuntimeError("mutation not detected: "+label)

    reject("negative squared length", ceilroot, -1)
    reject("missing angle", validate_trig, cs[:-1], cs)
    reject("incorrect pole", validate_trig, replace(cs, 0, (C-1, C)), cs)
    reject("incorrect equator", validate_trig, replace(cs, 90, (0, 1)), cs)
    reject("unsafe cosine minorant", validate_trig, replace(cs, 30, (86603, 86603)), cs)
    reject("unsafe cosine majorant", validate_trig, replace(cs, 30, (86602, 86602)), cs)
    reject("cosine precision loss", validate_trig, replace(cs, 45, (70700, 70711)), cs)
    rows = tuple(row(i) for i in range(67))
    r = rows[0]
    reject("orthogonal pair missing", partition, rows[1:])
    reject("pair endpoint missing", partition, rows[:-1])
    reject("pair interval gap", partition, rows[:10]+rows[11:])
    reject("pair interval order", partition, ((0, 0, 1, 1),)+rows)
    reject("invalid first tilt", partition, (replace(r, 2, C),)+rows[1:])
    reject("invalid second tilt", partition, (replace(r, 3, 0),)+rows[1:])
    reject("central angle absent", sector, range(1, 30))
    reject("sector bisector absent", sector, range(29))
    reject("sector interval gap", sector, (0, 1, 3, 29))
    t = make_cell(r, 0, cs)
    for slot, value, label in (
            (0, t[0]+1, "tilt mismatch"),
            (2, t[2]+5, "first ring overestimate"),
            (3, t[3]+5, "second ring overestimate"),
            (4, t[4]+1, "sum bisector overestimate"),
            (5, t[5]+1, "difference bisector overestimate"),
            (6, C, "invalid residual mass"),
            (6, t[6]-2, "unavailable contact weight"),
            (7, t[7]-1, "first residual underestimated"),
            (8, t[8]-1, "second residual underestimated"),
            (8, t[6]*C, "residual matrix outside range")):
        reject(label, valid_cell, r, 0, cs, replace(t, slot, value))
    steep = (0, 1000, 95000, 95000)
    reject("scalar envelope curvature", valid_cell, steep, 0, cs, make_cell(steep, 0, cs))
    reject("missing first axis", triangle, t, [0]*7, (False, True))
    reject("missing second axis", triangle, t, [0]*7, (True, False))
    reject("insufficient simplex depth", triangle, t, [0]*7, (True, True), 0)
    reject("support below a ring lower bound", endpoint, t, max(t[2:4])-1)
    reject("inconsistent scalar cutoff", envelope, t, 0, [0]*7, CUT-1)
    shallow = make_cell((0, 1000, 20000, 20000), 3, cs)
    deep = make_cell((0, 1000, 90000, 90000), 3, cs)
    reject("scalar domain not ordered", envelope, shallow, 3, [0]*7)
    reject("failed convex cutoff", envelope, deep, 3, [0]*7)
    reject("empty box in independent check", poly_edge_check, shallow, [0]*3)
    reject("independent endpoint failure", poly_edge_check, deep, [0]*3)
    reject("residual reconstruction failed", poly_edge_check, replace(t, 7, t[8]), [0]*3)
    rs = tuple(radii)
    reject("empty tail certificate", validate_thresholds, cs, (), rs)
    reject("tail angle beyond chart", validate_thresholds, cs, [(31, 0, 0)], rs)
    reject("incomplete radius partition", validate_thresholds, cs, boxes, rs[:-1])
    reject("decreasing radius partition", validate_thresholds, cs, boxes, replace(rs, 3, 50))
    reject("impossible radius threshold", validate_thresholds, cs, boxes, replace(rs, 1, 0))
    reject("unsafe exclusion arc", validate_thresholds, cs, boxes, replace(rs, 1, rs[1]-1))
    reject("nonminimal grid threshold", validate_thresholds, cs, boxes, replace(rs, 1, rs[1]+1))
    reject("invalid component half length", separation, 29, 10)
    reject("arc longer than component", separation, 35, 36)
    reject("negative averaging multiplier", mass_bound, cs, boxes, rs, 35, 0, -1, 90)
    reject("unjustified angular restriction", mass_bound, cs, boxes, rs, 40, 20, 90, 59)
    reject("infeasible radius class", mass_bound, cs, boxes, rs, 50, 49, 180, 3)
    reject("non-strict second moment bound", mass_bound, cs, boxes, rs, 59, 48, 0, 12)
    reject("octagon cardinality", rational_octagon, OCT[1:])
    reject("octagon norm", rational_octagon, replace(OCT, 1, (20, 20)))
    reject("octagon antipodes", rational_octagon, replace(OCT, 1, (21, 20)))
    reject("octagon orientation", rational_octagon, OCT[::-1])
    reject("octagon largest gap", rational_octagon,
           replace(replace(OCT, 2, (-20, 21)), 6, (20, -21)))
    reject("cell vertex count", chamber_check, True, (0, 1, 1, 1), F(3, 4), 10)
    reject("horizontal cell penetration", chamber_check, True, (0, 1, 1, 1), F(7, 10), 11)
    reject("tilted cell penetration", chamber_check, False, (1, 1, 1, -1), F(3, 4), 10)
    normals = SIGNS+tuple(tuple(2*i for i in x) for x in AXES)
    reject("direction capacity", test_poly, ROOTS, NSTARS, normals, 2, 2, 2)
    reject("uncovered cube vertex", test_poly, SIGNS, SIGNS[1:], AXES, 1, 1, 0)
    reject("uncovered axial vertex", test_poly, AXES, AXES[:-1], SIGNS, 1, 1, 1)
    reject("uncovered root vertex", test_poly, ROOTS, NSTARS[:-1], normals, 2, 3, 2)
    reject("unlit projected corner", lift_test, LIFTS[1:])
    reject("lost private slope intervals", lift_test, LIFTS+(BASE[0],))
    k, a, b = F(999, 1000), F(4, 5), F(2499, 2500)
    reject("outside step first tilt range", uniform_step, (replace(r, 2, 39000),), cs, k, a, b)
    reject("outside step second tilt range", uniform_step, (replace(r, 3, 61000),), cs, k, a, b)
    reject("step support coefficients", uniform_step, rows, replace(cs, 15, (95000, C)), k, a, b)
    reject("unverified uniform radius", uniform_step, rows, cs, F(99, 100), a, b)
    reject("improper homothety", uniform_step, rows, cs, k, a, 1)
    reject("excessive common step", uniform_step, rows, cs, k, F(81, 100), b)
    reject("unsupported shrinking margin", uniform_step, rows, cs, k, a, F(999, 1000))
    pm, pl = F(2, 5), F(17, 10)
    reject("incomplete tail decomposition", phase_test, PHASE_SIGNS[:-1], pm, pl, row(33))
    reject("phase weights", phase_test, PHASE_SIGNS, F(1, 3), pl, row(33))
    reject("phase spike outside slabs", phase_test, PHASE_SIGNS, pm, F(9, 5), row(33))
    reject("phase miss not strict", phase_test, PHASE_SIGNS, pm, F(3, 2), row(33))
    reject("phase repair did not enter", phase_test, PHASE_SIGNS, pm, pl, replace(row(33), 2, 80000))
    reject("deletion criterion", deletion_test, replace(row(0), 3, 72000))
    reject("parity line norm", cube_sandwich, ((58, 40, 91), PARITY[1]))
    reject("lost strict cube residual", cube_sandwich, ((1, 1, 2), (1, 1, 2)))
    return len(seen)


def check():
    cs = trig()
    validate_trig(cs, cs)
    totals, boxes = all_cells(cs)
    if totals != (91778, 1618, 67718, 15, 1731, 279, 1156):
        raise RuntimeError("simplex census")
    if (len(boxes), max(t for t, d, f in boxes), max(d for t, d, f in boxes),
            max(f for t, d, f in boxes)) != (1156, 8, 16569, 60333):
        raise RuntimeError("tail census")
    if edge_replay(cs) != (72360, 83602, 13):
        raise RuntimeError("edge census")
    rs = thresholds(cs, boxes)
    validate_thresholds(cs, boxes, rs)
    if (rs[30], rs[48], rs[49]) != (77554, 99969, 100001):
        raise RuntimeError("arc census")
    if moment_checks(cs, boxes, rs) != (1299, (F(159913803, 160000000), 30, 30)):
        raise RuntimeError("moment census")
    if root_tests() != (16, 8, 24) or class_checks() != (1, 3):
        raise RuntimeError("polytope census")
    if frame_checks() != (3360, 780):
        raise RuntimeError("determinant and separator census")
    if graph_tests() != (16, 12, 12, 10, 12, 10, 10, 8) or lift_test(LIFTS) != 14:
        raise RuntimeError("graph and lift census")
    uniform_step(tuple(row(i) for i in range(67)), cs, F(999, 1000), F(4, 5), F(2499, 2500))
    phase_test(PHASE_SIGNS, F(2, 5), F(17, 10), row(33))
    deletion_test(row(0))
    if cube_sandwich(PARITY) != ((19, 13), F(30726, 34225)):
        raise RuntimeError("cube sandwich census")
    if mutations(cs, boxes, rs) != 79:
        raise RuntimeError("negative control census")


if __name__ == "__main__":
    check()
    print("PASS")
