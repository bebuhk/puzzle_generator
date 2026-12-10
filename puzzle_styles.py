#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "scipy",
#     "shapely>=2.0",
#     "pillow",
#     "pillow-heif",
# ]
# ///
"""
Artsy laser-cut jigsaw generator - styles A/B/C/D and mixes of them.

  A  flow       : grid bent by smooth waves  (also works as a modifier on B/C/D)
  B  organic    : irregular relaxed cells, slightly S-curved edges
  C  honeycomb  : hexagon lattice
  D  ripples    : concentric rings around a focal point

Examples
  uv run puzzle_styles.py --style A
  uv run puzzle_styles.py --style C+D --layout radial          # honeycomb centre, rings outside
  uv run puzzle_styles.py --style A+B+C --layout horizontal    # organic -> honeycomb, all flowing
  uv run puzzle_styles.py --style B+D --layout blobs --seed 7
  uv run puzzle_styles.py --style D --image valley.jpg --gamma 1.3 --preview

How it works: every style is a set of seed points; each piece is the region closest to its seed
(Voronoi cell). Mixing = taking seeds from different styles in different zones of the board and
relaxing the seams. A ("flow") is a smooth warp applied to all cut lines, so A+X = style X, flowing.
Then each edge gets a tab, placed only where it keeps a safe distance from every other cut.

Run with uv (installs everything automatically):  uv run puzzle_styles.py --style A
"""
import argparse
import datetime
import math
import os
import shlex
import random
import numpy as np
from scipy.spatial import Voronoi, cKDTree
from shapely.geometry import LineString, Polygon, MultiPolygon
from shapely.ops import unary_union, polygonize
import shapely

# ------------------------------------------------------------------ defaults (all mm)
DEF = dict(
    width=490.0, height=360.0, pieces=300, seed=1,
    style="A", layout="radial",
    flow=15.0,         # A: warp amplitude (mm). 0 = off
    wobble=None,       # S-curve on straight edges (mm); default: 2.5 for organic zones, 0.8 otherwise
    min_neck=4.5,      # thinnest allowed tab neck (mm) - 5 mm MDF: >=4.5 recommended
    max_tab=26.0,      # largest tab "span" (mm); neck ~ 0.22 x span
    gap=3.0,           # minimum material between a tab and any other cut (mm)
    min_area=0.4,      # cells smaller than this fraction of the average are merged away
    center=(0.45, 0.5),  # focal point for rings / radial layouts (fraction of width, height)
    margin=5.0,
    stroke=0.01,       # hairline (mm)
    # picture
    dpi=254.0,         # engraving resolution (254 dpi = 10 dots/mm); set the same line interval in the laser software
    gamma=1.0, contrast=1.0, brightness=0.0, levels=(0, 255), curve="", blur=0.0, sharpen=0.0,
    max_dark=1.0,      # darkest tone after all corrections (1 = black, 0.4 = at most 40 % dark)
    dither="none",     # none -> keep grey (laser driver dithers it, or greyscale/3D power mode); floyd/threshold -> 1-bit dots
)
COL_CUT = "#ff0000"        # pure RGB red = cut
TILINGS = {"A": "grid", "B": "organic", "C": "honeycomb", "D": "rings"}


# ------------------------------------------------------------------ seed generators
def seeds_grid(W, H, n, **_):
    cols = max(2, round(math.sqrt(n * W / H)))
    rows = max(2, round(n / cols))
    xs = (np.arange(cols) + 0.5) * W / cols
    ys = (np.arange(rows) + 0.5) * H / rows
    X, Y = np.meshgrid(xs, ys)
    return np.column_stack([X.ravel(), Y.ravel()])


def seeds_hex(W, H, n, rng, **_):
    d = math.sqrt(2 * W * H / (math.sqrt(3) * n))      # triangular lattice spacing
    dy = d * math.sqrt(3) / 2
    off = rng.uniform(0, d)
    pts = []
    for j in range(-1, int(H / dy) + 2):
        for i in range(-1, int(W / d) + 2):
            pts.append((i * d + (j % 2) * d / 2 + off, j * dy + dy / 2))
    return np.array(pts)


def seeds_rings(W, H, n, rng, center, **_):
    """Centre disc + rings. Spokes of neighbouring rings are staggered as far apart as possible,
    so ring boundaries stay long enough for tabs."""
    s = math.sqrt(W * H / n)
    sr = s / math.sqrt(1.15)            # radial thickness; pieces ~1.15x wider than tall
    cx, cy = center
    rmax = math.hypot(max(cx, W - cx), max(cy, H - cy)) + s
    rc = 0.75 * s                       # centre piece radius
    bnd = [rc]                          # boundary radius between ring k and k+1 is bnd[k]
    pts, ring = [(cx, cy)], [0]
    prev = None                         # spoke angles of the previous ring
    k = 1
    while bnd[-1] < rmax:
        r_in = bnd[-1]
        r_mid = r_in + sr / 2
        m = max(5, round(2 * math.pi * r_mid / (1.15 * sr)))
        step = 2 * math.pi / m
        best, best_off = -1, 0.0
        for off in np.linspace(0, step, 48, endpoint=False):
            if prev is None:
                best_off = rng.uniform(0, step); break
            sp = off + step * (np.arange(m) + 0.5)
            dd = np.abs((sp[:, None] - prev[None, :] + math.pi) % (2 * math.pi) - math.pi)
            mn = dd.min() * r_in
            if mn > best:
                best, best_off = mn, off
        for i in range(m):
            a = best_off + step * i
            pts.append((cx + r_mid * math.cos(a), cy + r_mid * math.sin(a)))
            ring.append(k)
        prev = best_off + step * (np.arange(m) + 0.5)
        bnd.append(r_in + sr)
        k += 1
    return np.array(pts), np.array(ring), bnd


def seeds_organic(W, H, n, rng, **_):
    return np.column_stack([[rng.uniform(0, W) for _ in range(n)], [rng.uniform(0, H) for _ in range(n)]])


GEN = {"grid": seeds_grid, "honeycomb": seeds_hex, "rings": seeds_rings, "organic": seeds_organic}


# ------------------------------------------------------------------ voronoi helpers (frame-clipped by mirroring)
def mirrored_voronoi(P, W, H):
    M = [P, np.column_stack([-P[:, 0], P[:, 1]]), np.column_stack([2 * W - P[:, 0], P[:, 1]]),
         np.column_stack([P[:, 0], -P[:, 1]]), np.column_stack([P[:, 0], 2 * H - P[:, 1]])]
    return Voronoi(np.vstack(M))


def cells(P, W, H):
    vor = mirrored_voronoi(P, W, H)
    out = []
    for i in range(len(P)):
        reg = vor.regions[vor.point_region[i]]
        poly = Polygon(vor.vertices[reg]) if reg and -1 not in reg else Polygon()
        out.append(poly)
    return vor, out


def lloyd(P, free, W, H, iters):
    for _ in range(iters):
        _, cs = cells(P, W, H)
        for i in np.where(free)[0]:
            if not cs[i].is_empty:
                P[i] = cs[i].centroid.coords[0]
    return P


# ------------------------------------------------------------------ smooth noise fields
class Field:
    """Sum of a few random plane waves -> smooth scalar field, ~[-1, 1]."""

    def __init__(self, rng, wl=(160, 320), k=5):
        self.w = []
        for _ in range(k):
            a = rng.uniform(0, 2 * math.pi)
            lam = rng.uniform(*wl)
            self.w.append((math.cos(a) * 2 * math.pi / lam, math.sin(a) * 2 * math.pi / lam, rng.uniform(0, 2 * math.pi)))

    def __call__(self, x, y):
        return sum(np.sin(kx * x + ky * y + ph) for kx, ky, ph in self.w) / math.sqrt(len(self.w) / 2) / 1.4


def smoothstep(v):
    v = np.clip(v, 0, 1)
    return v * v * (3 - 2 * v)


# ------------------------------------------------------------------ tabs
T_TAB, NECK, JIT = 0.11, 1.55, 0.03


def cubic(p0, p1, p2, p3, n=14):
    s = np.linspace(0, 1, n)[:, None]
    return (1 - s) ** 3 * p0 + 3 * (1 - s) ** 2 * s * p1 + 3 * (1 - s) * s ** 2 * p2 + s ** 3 * p3


def tab_shape(rng, size, jit=JIT):
    """Tab in local coords: l along edge in [0, size], w across (positive side)."""
    u = (lambda: rng.uniform(-jit, jit)) if jit else (lambda: 0.0)
    b, c, d = u(), u(), u()
    t = T_TAB
    P = lambda l, w: np.array([l * size, w * size])
    cp = [P(0, 0), P(.2, u()), P(.5 + b + d, -t + c), P(.5 - NECK * t + b, t + c),
          P(.5 - 2 * t + b - d, 3 * t + c), P(.5 + 2 * t + b - d, 3 * t + c), P(.5 + NECK * t + b, t + c),
          P(.5 + b + d, -t + c), P(.8, u()), P(1, 0)]
    seg = [cubic(*cp[3 * k:3 * k + 4]) for k in range(3)]
    return np.vstack([seg[0], seg[1][1:], seg[2][1:]])


def neck_of(shape):
    n = len(shape)
    return LineString(shape[n // 7: n * 3 // 7]).distance(LineString(shape[n * 4 // 7: n * 6 // 7]))


NECK_RATIO = neck_of(tab_shape(random.Random(0), 1.0, jit=0))   # neck / span (~0.22)


def resample(pl, step=0.75):
    ls = LineString(pl)
    n = max(2, int(math.ceil(ls.length / step)))
    return np.array([ls.interpolate(i / n, normalized=True).coords[0] for i in range(n + 1)])


def place_on_curve(curve, shape, side):
    """Map local tab (l, w) onto polyline 'curve' (centred). Returns new polyline and tab-only part."""
    seg = np.linalg.norm(np.diff(curve, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    L = s[-1]
    size = shape[-1, 0]
    l0 = (L - size) / 2
    loc = shape.copy()
    if L < size:   # edge shorter than the tab span: squeeze only the lead-ins, keep neck + head
        lead = max((L - 0.6 * size) / 2, 0.05 * size)
        x = loc[:, 0]
        loc[:, 0] = np.where(x < 0.2 * size, x / (0.2 * size) * lead,
                    np.where(x > 0.8 * size, L - (size - x) / (0.2 * size) * lead,
                             lead + (x - 0.2 * size)))
        loc[:, 0] *= L / loc[-1, 0]
        l0 = lead - 0.2 * size
    else:
        loc[:, 0] += l0
    loc = loc[(loc[:, 0] > 0.3) & (loc[:, 0] < L - 0.3)]

    def frame(sv):
        x, y = np.interp(sv, s, curve[:, 0]), np.interp(sv, s, curve[:, 1])
        a, b = max(sv - 0.6, 0), min(sv + 0.6, L)
        tx = np.interp(b, s, curve[:, 0]) - np.interp(a, s, curve[:, 0])
        ty = np.interp(b, s, curve[:, 1]) - np.interp(a, s, curve[:, 1])
        nn = math.hypot(tx, ty) or 1.0
        return np.array([x, y]), np.array([-ty / nn, tx / nn])

    mid = []
    for l, w in loc:
        p, nrm = frame(l)
        mid.append(p + side * w * nrm)
    mid = np.array(mid)
    lo, hi = loc[0, 0], loc[-1, 0]
    new = np.vstack([curve[s < lo], mid, curve[s > hi]])
    new[0], new[-1] = curve[0], curve[-1]
    core = mid[(loc[:, 0] > l0 + 0.2 * size) & (loc[:, 0] < l0 + 0.8 * size) & (np.abs(loc[:, 1]) > 0.06 * size)]  # raised part
    return new, core


# ------------------------------------------------------------------ main builder
def build(o):
    W, H = o["width"], o["height"]
    rng = random.Random(o["seed"])
    np.random.seed(o["seed"])
    parts = [p.strip().upper() for p in o["style"].split("+") if p.strip()]
    if not parts or any(p not in TILINGS for p in parts):
        raise SystemExit("--style must be A, B, C, D or a combination like B+C or A+C+D")
    flow = o["flow"] if "A" in parts else 0.0
    tilings = [TILINGS[p] for p in parts if p != "A"] or ["grid"]
    center = (o["center"][0] * W, o["center"][1] * H)
    n = o["pieces"]

    # --- zones
    k = len(tilings)
    zf = Field(rng, wl=(140, 260))
    def zone(x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        lay = o["layout"]
        if k == 1:
            return np.zeros(np.shape(x), int)
        wob = 0.06 * zf(x, y)
        if lay == "radial":
            rmax = math.hypot(max(center[0], W - center[0]), max(center[1], H - center[1]))
            v = np.hypot(x - center[0], y - center[1]) / rmax * 1.25
        elif lay == "horizontal":
            v = x / W
        elif lay == "vertical":
            v = y / H
        elif lay == "diagonal":
            v = (x / W + y / H) / 2
        elif lay == "blobs":
            v = (Field(random.Random(o["seed"] + 99), wl=(180, 300))(x, y) + 1) / 2
        else:
            raise SystemExit("--layout must be radial, horizontal, vertical, diagonal or blobs")
        return np.clip(np.floor((v + wob) * k), 0, k - 1).astype(int)

    # --- seeds per zone
    P, Z, free, R = [], [], [], []
    ring_s = None
    for zi, tname in enumerate(tilings):
        S = GEN[tname](W, H, n, rng=rng, center=center)
        if tname == "rings":
            S, rk, ring_s = S
        else:
            rk = -np.ones(len(S), int)
        m = (S[:, 0] > 0.5) & (S[:, 0] < W - 0.5) & (S[:, 1] > 0.5) & (S[:, 1] < H - 0.5)
        S, rk = S[m], rk[m]
        m = zone(S[:, 0], S[:, 1]) == zi
        S, rk = S[m], rk[m]
        P.append(S); Z += [zi] * len(S); free += [tname == "organic"] * len(S); R += list(rk)
    P = np.vstack(P).astype(float); Z = np.array(Z); free = np.array(free); R = np.array(R)
    # relax seams: seeds whose neighbourhood touches another zone may move
    if k > 1:
        s0 = math.sqrt(W * H / n)
        ang = np.linspace(0, 2 * np.pi, 8, endpoint=False)
        for i, (x, y) in enumerate(P):
            zz = zone(x + 1.3 * s0 * np.cos(ang), y + 1.3 * s0 * np.sin(ang))
            if np.any(zz != Z[i]):
                free[i] = True
        # drop seeds that crowd each other across the seam
        tree = cKDTree(P)
        drop = set()
        for i, j in sorted(tree.query_pairs(0.55 * s0)):
            if Z[i] != Z[j] and i not in drop and j not in drop:
                drop.add(j if free[j] else i)
        keep = np.array([i not in drop for i in range(len(P))])
        P, Z, free, R = P[keep], Z[keep], free[keep], R[keep]
    P = lloyd(P, free, W, H, iters=8 if free.any() else 0)
    R[free] = -1                                       # relaxed seeds are no longer on a ring

    # --- merge away tiny border cells
    for _ in range(6):
        _, cs = cells(P, W, H)
        areas = np.array([c.area for c in cs])
        small = areas < o["min_area"] * W * H / len(P)
        if not small.any():
            break
        P, Z, free, R = P[~small], Z[~small], free[~small], R[~small]

    # --- graph of shared edges
    P = P + np.random.uniform(-0.01, 0.01, P.shape)    # break lattice degeneracies
    vor, cs = cells(P, W, H)
    V = vor.vertices.copy()
    nreal = len(P)
    # rings: put vertices between ring k and k+1 exactly on the circle of radius (k+0.5)*s
    on_circle = {}
    if ring_s is not None:
        vseeds = {}
        for i in range(len(vor.points)):
            for v in vor.regions[vor.point_region[i]]:
                if v >= 0:
                    vseeds.setdefault(v, []).append(i)
        for v, ss in vseeds.items():
            if any(i >= nreal for i in ss):
                continue
            rr = sorted(set(R[ss]))
            if len(rr) == 2 and rr[0] >= 0 and rr[1] == rr[0] + 1:
                rb = ring_s[rr[0]]
                d = V[v] - np.array(center)
                q = np.array(center) + rb * d / (np.linalg.norm(d) or 1)
                if 1.0 < q[0] < W - 1.0 and 1.0 < q[1] < H - 1.0:
                    V[v] = q
                    on_circle[v] = rb
    for col, lim in ((0, W), (1, H)):                   # snap near-frame vertices onto the frame
        V[np.abs(V[:, col]) < 0.3, col] = 0.0
        V[np.abs(V[:, col] - lim) < 0.3, col] = lim
    tree = cKDTree(V)
    parent = list(range(len(V)))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for a, b in tree.query_pairs(0.3):
        parent[find(a)] = find(b)
    for v, rb in list(on_circle.items()):      # representatives inherit the circle snap
        rep = find(v)
        V[rep] = V[v]
        on_circle[rep] = rb
    edges = []   # (seed_i, seed_j, v_a, v_b)
    for (i, j), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if i >= nreal or j >= nreal or -1 in rv:
            continue
        a, b = find(rv[0]), find(rv[1])
        if a == b:
            continue
        edges.append((i, j, a, b))

    # --- edge shaping: wobble + flow warp (vertices shared -> consistent)
    warp_fx = Field(rng, wl=(200, 340))
    warp_fy = Field(rng, wl=(200, 340))
    band = max(25.0, 3.0 * flow)        # warp fades out towards the frame without folding
    def warp(p):
        if flow <= 0:
            return p
        x, y = p[:, 0], p[:, 1]
        tx = smoothstep(np.minimum(x, W - x) / band)
        ty = smoothstep(np.minimum(y, H - y) / band)
        return np.column_stack([x + flow * tx * np.tanh(warp_fx(x, y)), y + flow * ty * np.tanh(warp_fy(x, y))])

    curves = []
    for i, j, a, b in edges:
        p0, p1 = V[a], V[b]
        L = np.linalg.norm(p1 - p0)
        base = resample(np.array([p0, p1]))
        is_arc = (R[i] >= 0 and R[j] >= 0 and R[i] != R[j] and a in on_circle and b in on_circle
                  and on_circle[a] == on_circle[b])
        if is_arc:   # ring boundary: follow the circle
            rb = on_circle[a]
            c0 = np.array(center)
            t0 = math.atan2(*(p0 - c0)[::-1]); t1 = math.atan2(*(p1 - c0)[::-1])
            dt = (t1 - t0 + math.pi) % (2 * math.pi) - math.pi
            m_ = max(3, int(abs(dt) * rb / 0.75))
            ts = t0 + dt * np.linspace(0, 1, m_ + 1)
            base = np.column_stack([c0[0] + rb * np.cos(ts), c0[1] + rb * np.sin(ts)])
        base[0], base[-1] = p0, p1
        wob = o["wobble"]
        if wob is None:
            wob = 2.5 if (free[i] and free[j]) else 0.8
        if wob > 0 and L > 4 and not is_arc:
            sgn = rng.choice([-1, 1]) * rng.uniform(0.5, 1.0)
            amp = sgn * min(wob, 0.12 * L)
            sv = np.linspace(0, 1, len(base))
            d = (p1 - p0) / L
            nrm = np.array([-d[1], d[0]])
            base = base + (amp * np.sin(2 * np.pi * sv))[:, None] * nrm
        c = resample(warp(base), 0.5)
        c[0], c[-1] = warp(p0[None, :])[0], warp(p1[None, :])[0]   # exact shared corners
        curves.append(c)

    # --- tabs, longest edges first, with clearance against everything already there
    frame_lines = [np.array([[0, 0], [W, 0]]), np.array([[W, 0], [W, H]]),
                   np.array([[W, H], [0, H]]), np.array([[0, H], [0, 0]])]
    geoms = [LineString(c) for c in curves] + [LineString(f) for f in frame_lines]
    bounds = np.array([g.bounds for g in geoms])
    size_min = o["min_neck"] / NECK_RATIO
    tabbed = [False] * len(curves)
    cores = {}
    necks = []

    def touches_inside(a, b):
        """True if a meets b anywhere except at a's own end points (shared corners are fine)."""
        x = a.intersection(b)
        if x.is_empty:
            return False
        ends = [np.array(a.coords[0]), np.array(a.coords[-1])]
        for p in getattr(x, "geoms", [x]):
            if p.geom_type != "Point":
                return True
            if min(np.linalg.norm(np.array(p.coords[0]) - q) for q in ends) > 1e-6:
                return True
        return False

    def try_tab(e, gap, lenfac):
        L = geoms[e].length
        if L < lenfac * size_min:
            return False
        size = max(size_min, min(o["max_tab"], 0.95 * L))
        sizes = [size] + [s for s in (0.9 * size, 0.8 * size, size_min) if size_min <= s < size]
        sides = [1, -1] if rng.random() < 0.5 else [-1, 1]
        for sz in sizes:
            shape = tab_shape(rng, sz)
            if neck_of(shape) < o["min_neck"]:
                shape = tab_shape(rng, sz, jit=0)
            for side in sides:
                new, core = place_on_curve(curves[e], shape, side)
                ng = LineString(new)
                if len(core) < 2 or not ng.is_simple:
                    continue
                cg = LineString(core)
                bx0, by0, bx1, by1 = cg.bounds
                near = np.where((bounds[:, 0] < bx1 + gap) & (bounds[:, 2] > bx0 - gap) &
                                (bounds[:, 1] < by1 + gap) & (bounds[:, 3] > by0 - gap))[0]
                near = near[near != e]
                if len(near) and min(cg.distance(geoms[m]) for m in near) < gap:
                    continue
                fx0, fy0, fx1, fy1 = ng.bounds
                near2 = np.where((bounds[:, 0] <= fx1) & (bounds[:, 2] >= fx0) &
                                 (bounds[:, 1] <= fy1) & (bounds[:, 3] >= fy0))[0]
                if any(touches_inside(ng, geoms[m]) for m in near2 if m != e):
                    continue
                curves[e] = new
                geoms[e] = ng
                bounds[e] = ng.bounds
                tabbed[e] = True
                cores[e] = cg
                necks.append(neck_of(shape))
                return True
        return False

    base_curves = [c.copy() for c in curves]
    for e in sorted(range(len(curves)), key=lambda e: -geoms[e].length):
        try_tab(e, o["gap"], 0.72)

    def frame_ring():
        return LineString([(0, 0), (W, 0), (W, H), (0, H), (0, 0)])

    def untab(e):
        """Remove the tab of edge e; also remove tabs that relied on e's tab being there."""
        todo = [e]
        while todo:
            k = todo.pop()
            if not tabbed[k]:
                continue
            curves[k] = base_curves[k].copy()
            geoms[k] = LineString(curves[k]); bounds[k] = geoms[k].bounds; tabbed[k] = False
            cores.pop(k, None)
            blocked.add(k)
            for f, cf in list(cores.items()):
                if cf.distance(geoms[k]) < 0.85 * o["gap"] or touches_inside(geoms[f], geoms[k]):
                    todo.append(f)

    def cleanup():
        for _ in range(4):
            pcs = list(polygonize(unary_union([LineString(c) for c in curves] + [frame_ring()])))
            spots = []
            for p in pcs:
                er = p.buffer(-rad)
                if isinstance(er, MultiPolygon):
                    spots.append(min(er.geoms, key=lambda g: g.area).centroid)
            if not spots:
                break
            for sp in spots:
                cand = [e for e in range(len(curves)) if tabbed[e]]
                e = min(cand, key=lambda k: geoms[k].distance(sp))
                untab(e); blocked.add(e)

    def second_pass():
        for _ in range(2):
            cnt = np.zeros(len(P), int)
            for (i, j, _, _), t in zip(edges, tabbed):
                if t:
                    cnt[i] += 1; cnt[j] += 1
            weak = set(np.where(cnt < 2)[0])
            if not weak:
                break
            for e, (i, j, _, _) in enumerate(edges):
                if not tabbed[e] and e not in blocked and (i in weak or j in weak):
                    try_tab(e, 0.85 * o["gap"], 0.6)


    rad = 0.45 * o["gap"]
    blocked = set()
    cleanup()
    second_pass()       # pieces with < 2 tabs get another chance with slightly relaxed spacing
    cleanup()

    # pieces that still have no tab at all are merged with a neighbour (their longest shared edge is removed)
    cnt = np.zeros(len(P), int)
    for (i, j, _, _), t in zip(edges, tabbed):
        if t:
            cnt[i] += 1; cnt[j] += 1
    removed = set()
    for sd in np.where(cnt == 0)[0]:
        own = [e for e, (i, j, _, _) in enumerate(edges) if sd in (i, j) and e not in removed]
        if own:
            removed.add(max(own, key=lambda e: geoms[e].length))
    group = list(range(len(P)))
    def gfind(a):
        while group[a] != a:
            a = group[a]
        return a
    for e in removed:
        i, j = edges[e][0], edges[e][1]
        group[gfind(i)] = gfind(j)
    group = [gfind(i) for i in range(len(P))]
    keep = [e for e in range(len(curves)) if e not in removed]
    curves = [curves[e] for e in keep]; edges = [edges[e] for e in keep]; tabbed = [tabbed[e] for e in keep]

    return dict(P=P, W=W, H=H, curves=curves, edges=edges, tabbed=tabbed, necks=necks,
                nseeds=len(P) - len(removed), group=group, parts=parts, tilings=tilings, flow=flow)


# ------------------------------------------------------------------ checks
def check(r, o):
    W, H = r["W"], r["H"]
    lines = [LineString(c) for c in r["curves"]] + [LineString([(0, 0), (W, 0), (W, H), (0, H), (0, 0)])]
    noded = unary_union(lines)
    pieces = list(polygonize(noded))
    areas = np.array([p.area for p in pieces])
    g = r["group"]
    tabs = {k: 0 for k in set(g)}
    for (i, j, _, _), t in zip(r["edges"], r["tabbed"]):
        if t and g[i] != g[j]:
            tabs[g[i]] += 1; tabs[g[j]] += 1
    tabs_per = np.array(list(tabs.values()))
    rad = 0.45 * min(o["min_neck"], o["gap"])
    thin = sum(isinstance(p.buffer(-rad), MultiPolygon) for p in pieces)
    # crossing cuts would create extra pieces / mismatching count
    return dict(
        pieces=len(pieces), expected=r["nseeds"], invalid=sum(not p.is_valid for p in pieces),
        area_err=abs(areas.sum() - W * H),
        min_area=areas.min(), mean_area=areas.mean(), max_area=areas.max(),
        min_neck=min(r["necks"]) if r["necks"] else float("nan"),
        loose=int((tabs_per == 0).sum()), one_tab=int((tabs_per == 1).sum()),
        tabs=int(sum(r["tabbed"])), edges=len(r["edges"]), thin=thin,
    )


# ------------------------------------------------------------------ picture
def parse_curve(txt):
    """'0:0,0.5:0.4,1:1' -> sorted (x, y) pairs (input tone -> output tone, 0 = black, 1 = white)."""
    pts = sorted(tuple(float(v) for v in p.split(":")) for p in txt.split(","))
    return [p[0] for p in pts], [p[1] for p in pts]


def open_image(path):
    """Open any photo, including iPhone .heic files, upright (EXIF rotation applied)."""
    from PIL import Image, ImageOps
    try:
        import pillow_heif
        pillow_heif.register_heif_opener()
    except ImportError:
        pass
    return ImageOps.exif_transpose(Image.open(path))


def prepare_image(path, W, H, o):
    """Crop to the puzzle aspect (too tall: cut from the top, too wide: cut from the right),
    apply the tone correction and dither to pure black/white. Returns a 1-bit PIL image."""
    from PIL import Image, ImageOps, ImageFilter
    im = open_image(path).convert("L")
    w, h = im.size
    target = W / H
    if w / h > target:                       # too wide -> cut from the right
        im = im.crop((0, 0, round(h * target), h))
    elif w / h < target:                     # too tall -> cut from the top
        im = im.crop((0, h - round(w / target), w, h))
    px_mm = o["dpi"] / 25.4
    im = im.resize((round(W * px_mm), round(H * px_mm)), Image.LANCZOS)
    if o["blur"] > 0:                        # gaussian smoothing (reduces noisy dot patterns)
        im = im.filter(ImageFilter.GaussianBlur(o["blur"] * px_mm))
    if o["sharpen"] > 0:
        im = im.filter(ImageFilter.UnsharpMask(radius=2, percent=int(100 * o["sharpen"]), threshold=2))
    return tone_and_dither(im, o)


def tone_and_dither(im, o):
    """Tone-correct a greyscale PIL image and dither it (or keep grey with dither=none)."""
    from PIL import Image
    # tone correction: levels -> gamma -> brightness/contrast -> custom curve
    lo, hi = o["levels"]
    x = np.arange(256) / 255.0
    y = np.clip((x * 255 - lo) / max(hi - lo, 1), 0, 1)
    y = y ** o["gamma"]
    y = np.clip((y - 0.5) * o["contrast"] + 0.5 + o["brightness"], 0, 1)
    if o["curve"]:
        cx, cy = parse_curve(o["curve"])
        y = np.interp(y, cx, cy)
    y = 1 - (1 - y) * o["max_dark"]          # cap the darkness: black -> max_dark
    im = im.point([int(round(v * 255)) for v in y])
    if o["dither"] == "none":
        return im
    if o["dither"] == "threshold":
        return im.point(lambda v: 255 if v >= 128 else 0).convert("1", dither=Image.Dither.NONE)
    return im.convert("1", dither=Image.Dither.FLOYDSTEINBERG)


# ------------------------------------------------------------------ svg
def write_svg(r, o, fname, bw=None):
    import base64, io
    W, H, m, sw = r["W"], r["H"], o["margin"], o["stroke"]
    TW, TH = W + 2 * m, r.get("img_h", H) + 2 * m
    ink = 'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" inkscape:groupmode="layer"'
    s = ['<?xml version="1.0" encoding="UTF-8"?>',
         f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
         f'width="{TW}mm" height="{TH}mm" viewBox="0 0 {TW} {TH}">',
         f'<!-- style {"+".join(r["parts"])} ({", ".join(r["tilings"])}{", flow" if r["flow"] else ""}), '
         f'layout {o["layout"]}, seed {o["seed"]}, {r["nseeds"]} pieces, {W}x{H} mm -->',
         '<!-- ORDER: 1) engrave the black/white picture  2) cut red puzzle lines  3) cut red frame LAST -->',
         f'<g id="ENGRAVE_image" inkscape:label="ENGRAVE image (black/white)" {ink}>']
    if bw is not None:
        buf = io.BytesIO()
        bw.save(buf, format="PNG", optimize=True)
        data = base64.b64encode(buf.getvalue()).decode()
        IH = r.get("img_h", H)
        pix = 'style="image-rendering:pixelated" ' if bw.mode == "1" else ""   # crisp dots, smooth grey
        s.append(f'  <image x="{m}" y="{m}" width="{W}" height="{IH}" preserveAspectRatio="none" '
                 f'{pix}xlink:href="data:image/png;base64,{data}"/>')
    else:
        s.append(f'  <!-- no picture: run with --image photo.jpg, or place one at x={m} y={m} size {W}x{H} mm -->')
    s.append('</g>')
    s.append(f'<g id="CUT_puzzle" inkscape:label="CUT puzzle lines (red hairline)" {ink} fill="none" '
             f'stroke="{COL_CUT}" stroke-width="{sw}">')
    for c in r["curves"]:
        s.append('  <path d="M ' + " L ".join(f"{x + m:.3f} {y + m:.3f}" for x, y in c) + '"/>')
    s.append('</g>')
    if r.get("frame", True):
        s += [f'<g id="CUT_frame" inkscape:label="CUT outer frame (red hairline, cut last)" {ink} fill="none" '
              f'stroke="{COL_CUT}" stroke-width="{sw}">',
              f'  <rect x="{m}" y="{m}" width="{W}" height="{H}"/>', '</g>']
    s.append('</svg>')
    open(fname, "w").write("\n".join(s))


def write_preview(r, o, bw, fname, scale=4.0):
    """Quick PNG: picture + red cut lines (scale = pixels per mm)."""
    from PIL import Image, ImageDraw
    W, H, m = r["W"], r["H"], o["margin"]
    IH = r.get("img_h", H)
    img = Image.new("RGB", (round((W + 2 * m) * scale), round((IH + 2 * m) * scale)), "white")
    if bw is not None:
        img.paste(bw.convert("L").resize((round(W * scale), round(IH * scale))).convert("RGB"),
                  (round(m * scale), round(m * scale)))
    d = ImageDraw.Draw(img)
    for c in r["curves"]:
        d.line([((x + m) * scale, (y + m) * scale) for x, y in c], fill=(255, 0, 0), width=2)
    if r.get("frame", True):
        d.rectangle([m * scale, m * scale, (W + m) * scale, (H + m) * scale], outline=(255, 0, 0), width=2)
    img.save(fname)


def cut_test_window(r, o, bw, win, at, ramp):
    """Keep only the pieces lying completely inside a win[0] x win[1] mm window centred at `at`
    (fractions of the board). Returns (r2, bw2) for write_svg: closed outlines of those pieces,
    picture cropped to them, optionally a grey ramp (0..100 % in 10 steps) engraved below."""
    from shapely.geometry import box
    from shapely.ops import linemerge
    from PIL import Image
    W, H = r["W"], r["H"]
    ww, wh = min(win[0], W), min(win[1], H) - (12 if ramp else 0)
    cx = min(max(at[0] * W, ww / 2), W - ww / 2)
    cy = min(max(at[1] * H, wh / 2), H - wh / 2)
    window = box(cx - ww / 2, cy - wh / 2, cx + ww / 2, cy + wh / 2).buffer(0.01)
    lines = [LineString(c) for c in r["curves"]] + [LineString([(0, 0), (W, 0), (W, H), (0, H), (0, 0)])]
    sel = [p for p in polygonize(unary_union(lines)) if p.within(window)]
    if not sel:
        raise SystemExit(f"no complete piece fits into {win[0]}x{win[1]} mm - make --test-window bigger")
    x0, y0, x1, y1 = unary_union(sel).bounds
    edges = linemerge(unary_union([p.exterior for p in sel]))
    edges = list(edges.geoms) if hasattr(edges, "geoms") else [edges]
    r2 = dict(r, W=x1 - x0, H=y1 - y0, frame=False, npieces=len(sel), offset=(x0, y0),
              curves=[[(x - x0, y - y0) for x, y in e.coords] for e in edges])
    px = o["dpi"] / 25.4
    bw2 = None
    if bw is not None:
        bw2 = bw.crop((round(x0 * px), round(y0 * px), round(x1 * px), round(y1 * px)))
    if ramp:                                  # 10 patches 10..100 % dark, through the same tone curve
        rh = 12.0
        pw = round(r2["W"] * px); ph = round(rh * px); gap = round(1.0 * px)
        g = Image.new("L", (pw, ph), 255)
        n = 10
        step = pw / n
        for k in range(n):
            g.paste(round(255 * (1 - (k + 1) / n)),
                    (round(k * step) + gap // 2, gap, round((k + 1) * step) - gap // 2, ph - gap))
        g = tone_and_dither(g, o)
        top = bw2 if bw2 is not None else Image.new(g.mode, (pw, round(r2["H"] * px)), 255)
        full = Image.new(g.mode, (pw, top.size[1] + ph), 255)
        full.paste(top.convert(g.mode), (0, 0))
        full.paste(g, (0, top.size[1]))
        bw2 = full
        r2["img_h"] = r2["H"] + rh
    return r2, bw2


HERE = os.path.dirname(os.path.abspath(__file__))


def _rel(path):
    """Path relative to the script folder if it lies inside it, else absolute."""
    p = os.path.abspath(path)
    return os.path.relpath(p, HERE) if os.path.commonpath([p, HERE]) == HERE else p


def write_reproduce(a, out):
    """Write <out>_reproduce.sh: the exact command (every option spelled out, so later changes to the
    defaults don't matter) that regenerates this SVG (and preview) at the same path."""
    args = ["--style", a.style, "--layout", a.layout, "--pieces", a.pieces, "--seed", a.seed,
            "--width", a.width, "--height", a.height, "--flow", a.flow]
    if a.wobble is not None:
        args += ["--wobble", a.wobble]
    args += ["--min-neck", a.min_neck, "--center", *a.center]
    if a.image:
        args += ["--image", _rel(a.image)]
    args += ["--orientation", a.orientation, "--dpi", a.dpi, "--gamma", a.gamma, "--contrast", a.contrast,
             "--brightness", a.brightness, "--levels", *a.levels]
    if a.curve:
        args += ["--curve", a.curve]
    args += ["--max-dark", a.max_dark, "--blur", a.blur, "--sharpen", a.sharpen, "--dither", a.dither]
    if a.test_window:
        args += ["--test-window", *a.test_window, "--test-at", *a.test_at]
    if a.ramp:
        args += ["--ramp"]
    if a.preview:
        args += ["--preview"]
    args += ["--out", _rel(out)]
    cmd = " ".join(shlex.quote(str(x)) for x in ["uv", "run", "puzzle_styles.py", *args])
    to_root = os.path.relpath(HERE, os.path.dirname(os.path.abspath(out)))
    fname = out.rsplit(".", 1)[0] + "_reproduce.sh"
    with open(fname, "w") as f:
        f.write("#!/usr/bin/env bash\n"
                f"# Regenerates {os.path.basename(out)}{' (+ preview)' if a.preview else ''}"
                f" - created {datetime.datetime.now().isoformat(timespec='seconds')}\n"
                "set -euo pipefail\n"
                f'cd "$(dirname "$0")/{to_root}"\n'
                f"{cmd}\n")
    os.chmod(fname, 0o755)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--style", default=DEF["style"], help="A, B, C, D or combos like B+C, A+C+D")
    ap.add_argument("--layout", default=DEF["layout"], help="how mixed styles share the board: radial|horizontal|vertical|diagonal|blobs")
    ap.add_argument("--pieces", type=int, default=DEF["pieces"])
    ap.add_argument("--seed", type=int, default=DEF["seed"], help="random seed: change for a new variant")
    ap.add_argument("--width", type=float, default=DEF["width"])
    ap.add_argument("--height", type=float, default=DEF["height"])
    ap.add_argument("--flow", type=float, default=DEF["flow"], help="flow amplitude in mm when A is in the style")
    ap.add_argument("--wobble", type=float, default=DEF["wobble"], help="S-curve on edges in mm (default auto)")
    ap.add_argument("--min-neck", type=float, default=DEF["min_neck"])
    ap.add_argument("--center", type=float, nargs=2, default=DEF["center"], help="focal point as fractions, e.g. 0.3 0.6")
    ap.add_argument("--out", default=None, help="output file name; a bare name goes into puzzles_generated/YYYY-MM-DD/")
    g = ap.add_argument_group("picture")
    g.add_argument("--image", default=None, help="photo to engrave (jpg/png/...)")
    g.add_argument("--orientation", default="auto", choices=["auto", "landscape", "portrait"],
                   help="auto: portrait photos get a portrait puzzle (360 x 490)")
    g.add_argument("--dpi", type=float, default=DEF["dpi"], help="engraving resolution")
    g.add_argument("--gamma", type=float, default=DEF["gamma"], help=">1 lighter mid-tones, <1 darker")
    g.add_argument("--contrast", type=float, default=DEF["contrast"])
    g.add_argument("--brightness", type=float, default=DEF["brightness"], help="-1..1, added after gamma")
    g.add_argument("--levels", type=int, nargs=2, default=DEF["levels"], help="black and white point, e.g. 20 235")
    g.add_argument("--curve", default=DEF["curve"], help='custom tone curve "in:out,...", e.g. "0:0,0.5:0.6,1:1"')
    g.add_argument("--blur", type=float, default=DEF["blur"], help="gaussian blur radius in mm before dithering")
    g.add_argument("--sharpen", type=float, default=DEF["sharpen"], help="unsharp mask strength, e.g. 0.8")
    g.add_argument("--max-dark", type=float, default=DEF["max_dark"],
                   help="darkest tone after all corrections, 0..1 (e.g. 0.4: black becomes 40%% grey / fewer dots)")
    g.add_argument("--dither", default=DEF["dither"], choices=["floyd", "threshold", "none"],
                   help="none (default) = keep grey tones: the laser driver dithers them, or engraves with power per grey "
                        "value in greyscale/3D mode. floyd/threshold = convert to black/white dots here")
    g.add_argument("--preview", action="store_true", help="also write a PNG preview")
    t = ap.add_argument_group("test piece")
    t.add_argument("--test-window", type=float, nargs=2, default=None, metavar=("W", "H"),
                   help="only output the pieces lying completely inside a W x H mm window (size of your test wood)")
    t.add_argument("--test-at", type=float, nargs=2, default=None, metavar=("FX", "FY"),
                   help="window centre as fractions of the board (default: --center)")
    t.add_argument("--ramp", action="store_true",
                   help="with --test-window: engrave a 10-step grey ramp (10..100%% dark) below the pieces")
    a = ap.parse_args()
    o = dict(DEF)
    o.update(style=a.style, layout=a.layout, pieces=a.pieces, seed=a.seed, width=a.width, height=a.height,
             flow=a.flow, wobble=a.wobble, min_neck=a.min_neck, center=tuple(a.center),
             dpi=a.dpi, gamma=a.gamma, contrast=a.contrast, brightness=a.brightness, levels=tuple(a.levels),
             curve=a.curve, blur=a.blur, sharpen=a.sharpen, dither=a.dither, max_dark=a.max_dark)
    if a.test_at is None:
        a.test_at = list(a.center)
    if a.ramp and not a.test_window:
        ap.error("--ramp needs --test-window")
    long_, short_ = max(o["width"], o["height"]), min(o["width"], o["height"])
    orient = a.orientation
    if orient == "auto" and a.image:
        iw, ih = open_image(a.image).size
        orient = "portrait" if ih > iw else "landscape"
    if orient == "portrait":
        o["width"], o["height"] = short_, long_
    elif orient == "landscape":
        o["width"], o["height"] = long_, short_
    r = build(o)
    c = check(r, o)
    out = a.out or f"puzzle_{'+'.join(r['parts'])}_{o['layout'] if len(r['tilings']) > 1 else 'single'}_seed{o['seed']}.svg"
    if a.test_window and not a.out:
        out = out[:-4] + f"_test{a.test_window[0]:g}x{a.test_window[1]:g}.svg"
    if not os.path.dirname(out):
        out = os.path.join(HERE, "puzzles_generated", datetime.date.today().isoformat(), out)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    bw = prepare_image(a.image, r["W"], r["H"], o) if a.image else None
    rw, bww = (cut_test_window(r, o, bw, a.test_window, a.test_at, a.ramp) if a.test_window else (r, bw))
    write_svg(rw, o, out, bww)
    if a.preview:
        write_preview(rw, o, bww, out.rsplit(".", 1)[0] + "_preview.png")
    write_reproduce(a, out)
    ok = c["pieces"] == c["expected"] and c["invalid"] == 0 and c["area_err"] < 1
    if a.test_window:
        print(f"TEST: {rw['npieces']} whole pieces, cut area {rw['W']:.0f}x{rw.get('img_h', rw['H']):.0f} mm"
              f"{' (incl. 12 mm grey ramp, 10..100% left->right)' if a.ramp else ''}")
        print(f"  test area top-left = ({rw['offset'][0]:.2f}, {rw['offset'][1]:.2f}) mm on the full board's picture "
              f"-> to align the full {r['W']:.0f}x{r['H']:.0f} mm photo, place it at "
              f"x={o['margin'] - rw['offset'][0]:.2f} y={o['margin'] - rw['offset'][1]:.2f} mm in this file")
    if bw is not None:
        print(f"picture: {bw.size[0]}x{bw.size[1]} dots, black {100 - np.asarray(bw).mean() / (255 if bw.mode == 'L' else 1) * 100:.0f}% "
              f"({r['W']:.0f}x{r['H']:.0f} mm @ {o['dpi']:.0f} dpi)")
    print(f"{out}\n  pieces {c['pieces']} (cells {c['expected']})  geometry {'OK' if ok else 'PROBLEM'}\n"
          f"  piece area min/mean/max {c['min_area']:.0f}/{c['mean_area']:.0f}/{c['max_area']:.0f} mm2\n"
          f"  tabs on {c['tabs']}/{c['edges']} edges, thinnest neck {c['min_neck']:.2f} mm\n"
          f"  pieces with no tab: {c['loose']}, with only one tab: {c['one_tab']}, pieces with a spot thinner than "
          f"{0.9*min(o['min_neck'], o['gap']):.1f} mm: {c['thin']}")


if __name__ == "__main__":
    main()
