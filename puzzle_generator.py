#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "shapely>=2.0",
#     "rectpack",
# ]
# ///
"""
Laser-cut jigsaw puzzle + matching finger-joint box (5 mm MDF).

Writes two SVG files (units: mm):
  puzzle_300_490x360mm.svg  - 20 x 15 = 300 pieces, 490 x 360 mm
  puzzle_box_5mm.svg        - finger-joint box + plug lid, all parts on one 490 x 360 sheet

Edit the PARAMETERS block and re-run:  uv run puzzle_generator.py
"""
import math
import random
from shapely.geometry import box as rect, Polygon, MultiPolygon
from shapely.ops import unary_union
import rectpack

# ---------------------------------------------------------------- PARAMETERS
# Puzzle
PUZZLE_W, PUZZLE_H = 490.0, 360.0   # mm
COLS, ROWS = 20, 15                 # 300 pieces
TAB_SIZE = 0.11                     # tab size relative to piece edge (0.10 = classic)
NECK = 1.4                          # neck width factor (1.0 = classic); wider neck = sturdier in MDF
JITTER = 0.03                       # randomness of tab shape/position
SEED = 42                           # change for a different cut pattern
MARGIN = 5.0                        # empty border around the drawing (mm)

# Box (all dims in mm)
T = 5.0            # material thickness - MEASURE YOUR SHEET (MDF often 4.8-5.2)
KERF = 0.15        # laser kerf; outlines are offset by KERF/2 so joints stay snug
INNER_L, INNER_W, INNER_H = 210.0, 150.0, 80.0   # inside of the box (2.5 L, ~2.9x the solid puzzle volume)
LID_OVERHANG = 3.0      # lid plate sticks out this much on every side (grip edge)
LID_RADIUS = 4.0        # rounded lid corners
PLUG_CLEARANCE = 0.5    # gap per side between locating frame and box inner wall
PLUG_WIDTH = 10.0       # width of the 4 locating strips glued under the lid
FINGER = 14.0                                     # target finger width
SHEET_W, SHEET_H = 490.0, 360.0                   # sheet the box parts are nested on
PART_GAP = 4.0

STROKE = 0.1       # hairline (most laser software treats <=0.1 mm as vector cut)
CUT_INNER = "#ff0000"   # layer 1: inner puzzle cuts / box parts
CUT_OUTER = "#0000ff"   # layer 2: outer puzzle frame - cut this LAST
GUIDE = "#00c000"       # layer 3: guide only, set to "no output"/hidden


# ---------------------------------------------------------------- PUZZLE
class EdgeGen:
    """Classic bezier jigsaw edge (after Draradech's jigsaw generator)."""

    def __init__(self, rng, t, j):
        self.r, self.t, self.j = rng, t, j

    def u(self):
        return self.r.uniform(-self.j, self.j)

    def first(self):
        self.e = self.u()
        self.flip = self.r.random() < 0.5
        self.next()

    def next(self):
        old = self.flip
        self.flip = self.r.random() < 0.5
        self.a = -self.e if self.flip == old else self.e
        self.b, self.c, self.d, self.e = self.u(), self.u(), self.u(), self.u()

    def segment(self, l0, w0, sl, sw):
        """Control points for one piece edge; l along the line, w across."""
        t, a, b, c, d, e = self.t, self.a, self.b, self.c, self.d, self.e
        s = -1.0 if self.flip else 1.0
        L = lambda v: l0 + sl * v
        W = lambda v: w0 + sw * v * s
        return [
            (L(0.0), W(0.0)),
            (L(0.2), W(a)), (L(0.5 + b + d), W(-t + c)), (L(0.5 - NECK * t + b), W(t + c)),
            (L(0.5 - 2 * t + b - d), W(3 * t + c)), (L(0.5 + 2 * t + b - d), W(3 * t + c)), (L(0.5 + NECK * t + b), W(t + c)),
            (L(0.5 + b + d), W(-t + c)), (L(0.8), W(e)), (L(1.0), W(0.0)),
        ]


def bezier_pts(p0, p1, p2, p3, n=24):
    out = []
    for i in range(n + 1):
        s = i / n
        m = 1 - s
        out.append((m**3 * p0[0] + 3 * m * m * s * p1[0] + 3 * m * s * s * p2[0] + s**3 * p3[0],
                    m**3 * p0[1] + 3 * m * m * s * p1[1] + 3 * m * s * s * p2[1] + s**3 * p3[1]))
    return out


def seg_polyline(cp):
    pts = []
    for k in range(3):
        b = bezier_pts(*cp[3 * k:3 * k + 4])
        pts.extend(b if not pts else b[1:])
    return pts


def build_puzzle():
    rng = random.Random(SEED)
    g = EdgeGen(rng, TAB_SIZE, JITTER)
    pw, ph = PUZZLE_W / COLS, PUZZLE_H / ROWS
    ox = oy = MARGIN
    paths, segs = [], {}   # segs[(kind,i,j)] = polyline in absolute coords

    # horizontal inner lines
    for yi in range(1, ROWS):
        g.first()
        d = []
        for xi in range(COLS):
            cp = g.segment(ox + xi * pw, oy + yi * ph, pw, ph)
            if xi == 0:
                d.append("M %.3f %.3f" % cp[0])
            for k in range(3):
                d.append("C " + " ".join("%.3f %.3f" % p for p in cp[3 * k + 1:3 * k + 4]))
            segs[("h", xi, yi)] = seg_polyline(cp)
            g.next()
        paths.append(" ".join(d))

    # vertical inner lines (l runs along y, w along x -> swap coordinates)
    for xi in range(1, COLS):
        g.first()
        d = []
        for yi in range(ROWS):
            cp = [(w, l) for (l, w) in g.segment(oy + yi * ph, ox + xi * pw, ph, pw)]
            if yi == 0:
                d.append("M %.3f %.3f" % cp[0])
            for k in range(3):
                d.append("C " + " ".join("%.3f %.3f" % p for p in cp[3 * k + 1:3 * k + 4]))
            segs[("v", xi, yi)] = seg_polyline(cp)
            g.next()
        paths.append(" ".join(d))
    return paths, segs, pw, ph


def piece_polygons(segs, pw, ph):
    ox = oy = MARGIN
    polys = []
    for yi in range(ROWS):
        for xi in range(COLS):
            x0, y0, x1, y1 = ox + xi * pw, oy + yi * ph, ox + (xi + 1) * pw, oy + (yi + 1) * ph
            top = segs[("h", xi, yi)] if yi > 0 else [(x0, y0), (x1, y0)]
            right = segs[("v", xi + 1, yi)] if xi < COLS - 1 else [(x1, y0), (x1, y1)]
            bot = segs[("h", xi, yi + 1)][::-1] if yi < ROWS - 1 else [(x1, y1), (x0, y1)]
            left = segs[("v", xi, yi)][::-1] if xi > 0 else [(x0, y1), (x0, y0)]
            ring = top + right[1:] + bot[1:] + left[1:]
            polys.append(Polygon(ring))
    return polys


def check_puzzle(polys, segs):
    """Validity, total area, thinnest tab neck, thinnest material between two sockets."""
    from shapely.geometry import LineString
    bad = sum(not p.is_valid for p in polys)
    area_err = abs(sum(p.area for p in polys) - PUZZLE_W * PUZZLE_H)
    necks = [LineString(pl[10:30]).distance(LineString(pl[43:63])) for pl in segs.values()]
    body = []
    for yi in range(ROWS):
        for xi in range(COLS):
            e = [LineString(segs[k][8:-8]) for k in
                 [("h", xi, yi), ("h", xi, yi + 1), ("v", xi, yi), ("v", xi + 1, yi)] if k in segs]
            body += [e[i].distance(e[j]) for i in range(len(e)) for j in range(i + 1, len(e))]
    return bad, area_err, min(necks), min(body)


def write_puzzle_svg(paths, fname):
    W, H = PUZZLE_W + 2 * MARGIN, PUZZLE_H + 2 * MARGIN
    s = [f'<?xml version="1.0" encoding="UTF-8"?>',
         f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
         f'width="{W}mm" height="{H}mm" viewBox="0 0 {W} {H}">',
         f'<!-- Jigsaw {COLS}x{ROWS}={COLS*ROWS} pieces, {PUZZLE_W}x{PUZZLE_H} mm, '
         f'piece ~{PUZZLE_W/COLS:.1f}x{PUZZLE_H/ROWS:.1f} mm. Seed {SEED}. -->',
         '<!-- ORDER: 1) engrave image  2) red inner cuts  3) blue outer frame LAST -->',
         f'<g id="ENGRAVE_image" inkscape:label="ENGRAVE image" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" inkscape:groupmode="layer">',
         f'  <!-- Put your picture here: x="{MARGIN}" y="{MARGIN}" width="{PUZZLE_W}" height="{PUZZLE_H}" (mm). -->',
         f'  <!-- Example: <image x="{MARGIN}" y="{MARGIN}" width="{PUZZLE_W}" height="{PUZZLE_H}" preserveAspectRatio="xMidYMid slice" xlink:href="my_photo.png"/> -->',
         '</g>',
         f'<g id="GUIDE_image_area" inkscape:label="GUIDE (do not cut)" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" inkscape:groupmode="layer">',
         f'  <rect x="{MARGIN}" y="{MARGIN}" width="{PUZZLE_W}" height="{PUZZLE_H}" fill="none" stroke="{GUIDE}" stroke-width="{STROKE}" stroke-dasharray="2 2"/>',
         '</g>',
         f'<g id="CUT_inner" inkscape:label="CUT inner (red)" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" inkscape:groupmode="layer" fill="none" stroke="{CUT_INNER}" stroke-width="{STROKE}">']
    s += [f'  <path d="{d}"/>' for d in paths]
    s += ['</g>',
          f'<g id="CUT_outer" inkscape:label="CUT outer frame (blue, last)" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" inkscape:groupmode="layer" fill="none" stroke="{CUT_OUTER}" stroke-width="{STROKE}">',
          f'  <rect x="{MARGIN}" y="{MARGIN}" width="{PUZZLE_W}" height="{PUZZLE_H}"/>',
          '</g>', '</svg>']
    open(fname, "w").write("\n".join(s))


# ---------------------------------------------------------------- BOX
def split(length, target):
    n = max(3, round(length / target))
    if n % 2 == 0:
        n += 1
    w = length / n
    return [(i * w, (i + 1) * w) for i in range(n)]


def tray_parts(L, W, H, name):
    """Open finger-jointed tray, outer dims L x W x H. Returns {name: shapely polygon}.
    Front/back walls (L x H) own the 3-way corner cubes and the end fingers."""
    t = T
    # Ownership along joint strips (coordinates in the strip's own axis, absolute)
    v_segs = split(H - t, FINGER)                  # vertical edges, z in [t, H]
    v_segs = [(a + t, b + t) for a, b in v_segs]
    bx_segs = [(a + t, b + t) for a, b in split(L - 2 * t, FINGER)]  # bottom-front/back, x in [t, L-t]
    by_segs = [(a + t, b + t) for a, b in split(W - 2 * t, FINGER)]  # bottom-left/right, y in [t, W-t]
    # even index -> wall (front/back for v, wall for bottom strips); odd -> other panel
    def owned(segs, parity):
        return [s for i, s in enumerate(segs) if i % 2 == parity]

    parts = {}
    # Front/back wall in (x, z); y-thickness. Owns corner cubes, even v segs, even bx segs.
    fw = rect(0, 0, L, H)
    cut = []
    for a, b in owned(v_segs, 1):          # side walls own odd vertical segments
        cut += [rect(0, a, t, b), rect(L - t, a, L, b)]
    for a, b in owned(bx_segs, 1):         # bottom owns odd bottom segments
        cut.append(rect(a, 0, b, t))
    parts[f"{name} front"] = fw.difference(unary_union(cut))
    parts[f"{name} back"] = parts[f"{name} front"]

    # Side wall in (y, z). Loses corner cubes, even v segs; owns even by segs.
    sw = rect(0, 0, W, H)
    cut = [rect(0, 0, t, t), rect(W - t, 0, W, t)]
    for a, b in owned(v_segs, 0):
        cut += [rect(0, a, t, b), rect(W - t, a, W, b)]
    for a, b in owned(by_segs, 1):
        cut.append(rect(a, 0, b, t))
    parts[f"{name} left"] = sw.difference(unary_union(cut))
    parts[f"{name} right"] = parts[f"{name} left"]

    # Bottom in (x, y). Loses corner squares, even bx segs, even by segs.
    bt = rect(0, 0, L, W)
    cut = [rect(0, 0, t, t), rect(L - t, 0, L, t), rect(0, W - t, t, W), rect(L - t, W - t, L, W)]
    for a, b in owned(bx_segs, 0):
        cut += [rect(a, 0, b, t), rect(a, W - t, b, W)]
    for a, b in owned(by_segs, 0):
        cut += [rect(0, a, t, b), rect(L - t, a, L, b)]
    parts[f"{name} {'bottom' if name == 'box' else 'top'}"] = bt.difference(unary_union(cut))
    return parts


def check_tray(parts, L, W, H):
    """Rebuild 3D occupancy on a 0.5 mm grid: every point of the shell must belong to exactly one part."""
    import numpy as np
    import shapely
    t, r = T, 0.5
    keys = list(parts)
    front, side, bottom = parts[keys[0]], parts[keys[2]], parts[keys[4]]
    x = np.arange(r / 2, L, r); y = np.arange(r / 2, W, r); z = np.arange(r / 2, H, r)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    shell = (X < t) | (X > L - t) | (Y < t) | (Y > W - t) | (Z < t)
    X, Y, Z = X[shell], Y[shell], Z[shell]
    c = np.zeros(X.shape, int)
    m = (Y < t) | (Y > W - t); c[m] += shapely.contains_xy(front, X[m], Z[m])
    m = (X < t) | (X > L - t); c[m] += shapely.contains_xy(side, Y[m], Z[m])
    m = Z < t;                 c[m] += shapely.contains_xy(bottom, X[m], Y[m])
    return int((c != 1).sum())


def poly_to_path(p):
    d = []
    for ring in [p.exterior] + list(p.interiors):
        c = list(ring.coords)
        d.append("M " + " L ".join("%.3f %.3f" % q for q in c[:-1]) + " Z")
    return " ".join(d)


def build_box(fname):
    L, W, H = INNER_L + 2 * T, INNER_W + 2 * T, INNER_H + T
    box = tray_parts(L, W, H, "box")
    errs = check_tray(box, L, W, H)
    items = list(box.items())
    # lid: plate with overhang + 4 strips forming a locating frame that drops into the opening
    LL, LW = L + 2 * LID_OVERHANG, W + 2 * LID_OVERHANG
    plate = rect(LID_RADIUS, LID_RADIUS, LL - LID_RADIUS, LW - LID_RADIUS).buffer(LID_RADIUS, quad_segs=12)
    items.append(("lid plate", plate))
    FL, FW = INNER_L - 2 * PLUG_CLEARANCE, INNER_W - 2 * PLUG_CLEARANCE
    items += [("lid frame long", rect(0, 0, FL, PLUG_WIDTH))] * 2
    items += [("lid frame short", rect(0, 0, FW - 2 * PLUG_WIDTH, PLUG_WIDTH))] * 2
    # kerf compensation (outward offset by half the kerf)
    items = [(k, p.buffer(KERF / 2, join_style="mitre", mitre_limit=5)) for k, p in items]

    scale = 100
    placed = None
    import itertools
    algs = (rectpack.MaxRectsBl, rectpack.MaxRectsBssf, rectpack.MaxRectsBaf, rectpack.SkylineBl, rectpack.SkylineMwf)
    sorts = (rectpack.SORT_AREA, rectpack.SORT_LSIDE, rectpack.SORT_SSIDE, rectpack.SORT_PERI, rectpack.SORT_DIFF, rectpack.SORT_RATIO)
    for alg, srt in itertools.product(algs, sorts):
        packer = rectpack.newPacker(rotation=True, pack_algo=alg, sort_algo=srt)
        for i, (k, p) in enumerate(items):
            x0, y0, x1, y1 = p.bounds
            packer.add_rect(int((x1 - x0 + PART_GAP) * scale) + 1, int((y1 - y0 + PART_GAP) * scale) + 1, rid=i)
        packer.add_bin(int((SHEET_W - 2 * MARGIN + PART_GAP) * scale), int((SHEET_H - 2 * MARGIN + PART_GAP) * scale))
        packer.pack()
        if len(packer.rect_list()) == len(items):
            placed = packer.rect_list()
            break
    if placed is None:
        raise SystemExit(f"Box parts do not fit on {SHEET_W}x{SHEET_H} sheet")
    from shapely import affinity
    out = []
    for b, x, y, w, h, rid in placed:
        k, p = items[rid]
        x0, y0, x1, y1 = p.bounds
        rotated = abs(w / scale - (x1 - x0 + PART_GAP)) > 0.05
        q = affinity.translate(p, -x0, -y0)
        if rotated:
            q = affinity.rotate(q, 90, origin=(0, 0))
            qx0, qy0, _, _ = q.bounds
            q = affinity.translate(q, -qx0, -qy0)
        q = affinity.translate(q, MARGIN + x / scale, MARGIN + y / scale)
        out.append((k, q))

    s = ['<?xml version="1.0" encoding="UTF-8"?>',
         f'<svg xmlns="http://www.w3.org/2000/svg" width="{SHEET_W}mm" height="{SHEET_H}mm" viewBox="0 0 {SHEET_W} {SHEET_H}">',
         f'<!-- Puzzle box for {T} mm material, kerf compensation {KERF} mm. Inside {INNER_L}x{INNER_W}x{INNER_H} mm, '
         f'outside {L:.1f}x{W:.1f}x{H:.1f} mm. Lid plate {LL:.1f}x{LW:.1f} mm + locating frame. -->',
         f'<g id="CUT_parts" fill="none" stroke="{CUT_INNER}" stroke-width="{STROKE}">']
    for n, (k, q) in enumerate(out):
        s.append(f'  <path id="p{n}_{k.replace(" ", "_")}" d="{poly_to_path(q)}"><title>{k}</title></path>')
    s += ['</g>', '</svg>']
    open(fname, "w").write("\n".join(s))
    return errs, (L, W, H), (LL, LW)


if __name__ == "__main__":
    paths, segs, pw, ph = build_puzzle()
    polys = piece_polygons(segs, pw, ph)
    bad, area_err, neck, body = check_puzzle(polys, segs)
    print(f"pieces: {len(polys)}  invalid: {bad}  area error: {area_err:.3f} mm2  "
          f"thinnest neck: {neck:.2f} mm  thinnest wall between sockets: {body:.2f} mm")
    write_puzzle_svg(paths, "puzzle_300_490x360mm.svg")
    errs, bo, lo = build_box("puzzle_box_5mm.svg")
    vol = INNER_L * INNER_W * INNER_H / 1e6
    print(f"box outer {bo}, lid plate {lo}, inner volume {vol:.2f} L vs pieces {PUZZLE_W*PUZZLE_H*T/1e6:.2f} L solid")
    print(f"3D joint check voxel errors (must be 0): {errs}")
