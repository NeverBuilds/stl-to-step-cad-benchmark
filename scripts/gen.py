"""CAD ground-truth benchmark: generate parametric parts with known answers.

    python gen.py <out_dir> [--per 30] [--seed 1] [--only family,...]

Every part is built in OCCT (pythonocc-free: OCP bindings), so the true B-rep is known exactly. Writes per part:
    <out>/<id>/truth.step   the CAD model (the answer)
    <out>/<id>/part.stl     binary STL, as a CAD program exports it (chord 0.1 mm, angle 20 deg)
    <out>/<id>/meta.json    family, parameters, truth face census, volume, area, size, triangle count
A third of the parts are rotated by a random rotation (real exports are not always axis aligned).
The same seed always gives the same parts. Features that OCCT cannot build for a random parameter set
(a fillet that does not fit) are dropped and recorded, never faked.
"""
import argparse, json, math, os, random, sys, traceback

from OCP.gp import gp_Pnt, gp_Dir, gp_Vec, gp_Ax1, gp_Ax2, gp_Trsf, gp_Pnt2d
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeSphere, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol)
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse, BRepAlgoAPI_Cut, BRepAlgoAPI_Common
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet, BRepFilletAPI_MakeChamfer
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakePolygon, BRepBuilderAPI_Transform)
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.GeomAbs import (GeomAbs_Line, GeomAbs_Circle, GeomAbs_Plane, GeomAbs_Cylinder, GeomAbs_Cone,
                         GeomAbs_Sphere, GeomAbs_Torus)
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
from OCP.Interface import Interface_Static
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.StlAPI import StlAPI_Writer
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.GeomAPI import GeomAPI_PointsToBSpline
from OCP.collections import Array1_gp_Pnt as TColgp_Array1OfPnt
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain

CHORD_MM = 0.1               # STL export chord (a common CAD export setting)
ANGLE_RAD = math.radians(20)  # STL export angular deflection
Z = gp_Dir(0, 0, 1); X = gp_Dir(1, 0, 0); Y = gp_Dir(0, 1, 0)
TYPE_NAME = {GeomAbs_Plane: "plane", GeomAbs_Cylinder: "cylinder", GeomAbs_Cone: "cone",
             GeomAbs_Sphere: "sphere", GeomAbs_Torus: "torus"}


# ---------------------------------------------------------------- primitives
def box(x0, y0, z0, dx, dy, dz):
    return BRepPrimAPI_MakeBox(gp_Pnt(x0, y0, z0), dx, dy, dz).Shape()

def cyl(x, y, z, r, h, d=Z):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, z), d), r, h).Shape()

def cone(x, y, z, r1, r2, h, d=Z):
    return BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(x, y, z), d), r1, r2, h).Shape()

def fuse(a, b):
    op = BRepAlgoAPI_Fuse(a, b); op.Build()
    return unify(op.Shape())

def cut(a, b):
    op = BRepAlgoAPI_Cut(a, b); op.Build()
    return unify(op.Shape())

def common(a, b):
    op = BRepAlgoAPI_Common(a, b); op.Build()
    return unify(op.Shape())

def unify(s):
    u = ShapeUpgrade_UnifySameDomain(s, True, True, True); u.Build()
    return u.Shape()

def valid(s):
    return BRepCheck_Analyzer(s).IsValid()

def bbox(s):
    b = Bnd_Box(); BRepBndLib.Add_s(s, b); lo, hi = b.CornerMin(), b.CornerMax()
    return lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()

def edges(s):
    ex = TopExp_Explorer(s, TopAbs_EDGE); seen = []; out = []
    while ex.More():
        e = TopoDS.Edge(ex.Current())
        if not any(e.IsSame(o) for o in seen):
            seen.append(e); out.append(e)
        ex.Next()
    return out

def edge_info(e):
    c = BRepAdaptor_Curve(e)
    a, b = c.FirstParameter(), c.LastParameter()
    p0, p1, pm = c.Value(a), c.Value(b), c.Value(0.5 * (a + b))
    return c.GetType(), p0, p1, pm, c

def try_fillet(s, sel, r, log, name):
    """Fillet the edges chosen by sel(edge) with radius r; on failure keep the shape and log it."""
    if r <= 0: return s
    es = [e for e in edges(s) if sel(e)]
    if not es: return s
    try:
        mk = BRepFilletAPI_MakeFillet(s)
        for e in es: mk.Add(r, e)
        mk.Build()
        if mk.IsDone():
            t = unify(mk.Shape())
            if valid(t):
                log.append(f"{name} r={r:.3g} edges={len(es)}"); return t
    except Exception:
        pass
    log.append(f"{name} r={r:.3g} FAILED (dropped)")
    return s

def try_chamfer(s, sel, d, log, name):
    if d <= 0: return s
    es = [e for e in edges(s) if sel(e)]
    if not es: return s
    try:
        mk = BRepFilletAPI_MakeChamfer(s)
        for e in es: mk.Add(d, e)
        mk.Build()
        if mk.IsDone():
            t = unify(mk.Shape())
            if valid(t):
                log.append(f"{name} d={d:.3g} edges={len(es)}"); return t
    except Exception:
        pass
    log.append(f"{name} d={d:.3g} FAILED (dropped)")
    return s

def vertical(e):
    t, p0, p1, pm, c = edge_info(e)
    return t == GeomAbs_Line and abs(p0.X() - p1.X()) < 1e-7 and abs(p0.Y() - p1.Y()) < 1e-7

def at_z(z, tol=1e-6):
    def f(e):
        t, p0, p1, pm, c = edge_info(e)
        return abs(p0.Z() - z) < tol and abs(p1.Z() - z) < tol and abs(pm.Z() - z) < tol
    return f

def circle_r(r, tol=1e-6):
    def f(e):
        t, p0, p1, pm, c = edge_info(e)
        return t == GeomAbs_Circle and abs(c.Circle().Radius() - r) < tol
    return f

def prism_poly(pts2d, z0, h):
    poly = BRepBuilderAPI_MakePolygon()
    for x, y in pts2d: poly.Add(gp_Pnt(x, y, z0))
    poly.Close()
    face = BRepBuilderAPI_MakeFace(poly.Wire()).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, h)).Shape()

def revolve_profile(pts_rz, segs=None):
    """Revolve a closed polyline (r, z) around Z. segs: optional {i: ('arc', (rm, zm))} turns segment i into an arc."""
    w = BRepBuilderAPI_MakeWire()
    n = len(pts_rz)
    from OCP.GC import GC_MakeArcOfCircle
    for i in range(n):
        a, b = pts_rz[i], pts_rz[(i + 1) % n]
        pa, pb = gp_Pnt(a[0], 0, a[1]), gp_Pnt(b[0], 0, b[1])
        if segs and i in segs:
            m = segs[i]
            arc = GC_MakeArcOfCircle(pa, gp_Pnt(m[0], 0, m[1]), pb).Value()
            w.Add(BRepBuilderAPI_MakeEdge(arc).Edge())
        else:
            w.Add(BRepBuilderAPI_MakeEdge(pa, pb).Edge())
    face = BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), Z)).Shape()


# ---------------------------------------------------------------- families
# Each returns (shape, params dict, feature log list). Dimensions in mm.

def fam_plate(R):
    L, W, T = R.uniform(40, 160), R.uniform(30, 120), R.uniform(3, 15)
    log = []
    s = box(0, 0, 0, L, W, T)
    s = try_fillet(s, vertical, min(R.uniform(0, 10), 0.4 * min(L, W)) if R.random() < 0.8 else 0, log, "corner")
    nx, ny = R.randint(1, 4), R.randint(1, 3)
    d = R.uniform(3, min(14, 0.6 * min(L / (nx + 1), W / (ny + 1))))
    cb = R.random() < 0.4
    for i in range(nx):
        for j in range(ny):
            x, y = L * (i + 1) / (nx + 1), W * (j + 1) / (ny + 1)
            s = cut(s, cyl(x, y, -1, d / 2, T + 2))
            if cb and T > 5:
                s = cut(s, cyl(x, y, T - 0.4 * T, 0.8 * d, T))
    if R.random() < 0.5:  # rectangular pocket with corner radii
        pw, ph, pd = 0.3 * L, 0.25 * W, 0.5 * T
        pk = box(0.35 * L, 0.05 * W, T - pd, pw, ph, pd + 1)
        pk = try_fillet(pk, vertical, min(0.3 * min(pw, ph), R.uniform(1, 6)), log, "pocket-corner")
        s = cut(s, pk)
    top = at_z(T)
    if R.random() < 0.5:
        s = try_fillet(s, top, R.uniform(0.3, min(2.0, 0.3 * T)), log, "top-fillet")
    elif R.random() < 0.6:
        s = try_chamfer(s, top, R.uniform(0.3, min(2.0, 0.3 * T)), log, "top-chamfer")
    return s, dict(L=L, W=W, T=T, holes=nx * ny, d=d, counterbore=cb), log

def fam_flange(R):
    D, T = R.uniform(50, 180), R.uniform(6, 20)
    dh, hh = R.uniform(0.3, 0.55) * D, R.uniform(8, 40)
    bore = R.uniform(0.35, 0.7) * dh
    log = []
    s = fuse(cyl(0, 0, 0, D / 2, T), cyl(0, 0, T, dh / 2, hh))
    s = try_fillet(s, circle_r(dh / 2, 1e-5) if True else None, R.uniform(1, min(6, 0.3 * hh)), log, "hub-root") \
        if R.random() < 0.7 else s
    s = cut(s, cyl(0, 0, -1, bore / 2, T + hh + 2))
    n = R.choice([3, 4, 5, 6, 8])
    bc = 0.5 * (D / 2 + dh / 2)
    hd = R.uniform(3, min(16, 0.6 * (D / 2 - dh / 2)))
    for k in range(n):
        a = 2 * math.pi * k / n
        s = cut(s, cyl(bc * math.cos(a), bc * math.sin(a), -1, hd / 2, T + 2))
    outer = lambda e: circle_r(D / 2, 1e-5)(e)
    if R.random() < 0.6: s = try_chamfer(s, outer, R.uniform(0.5, 2), log, "rim-chamfer")
    if R.random() < 0.5: s = try_chamfer(s, circle_r(bore / 2, 1e-5), R.uniform(0.3, 1.5), log, "bore-chamfer")
    return s, dict(D=D, T=T, hub=dh, hub_h=hh, bore=bore, holes=n, hole_d=hd), log

def fam_lbracket(R):
    L, W, T = R.uniform(30, 120), R.uniform(20, 80), R.uniform(3, 10)
    H = R.uniform(25, 100)
    log = []
    s = fuse(box(0, 0, 0, L, W, T), box(0, 0, 0, T, W, H))
    inner = lambda e: (lambda t, p0, p1, pm, c: t == GeomAbs_Line and abs(pm.X() - T) < 1e-6 and abs(pm.Z() - T) < 1e-6)(*edge_info(e))
    s = try_fillet(s, inner, R.uniform(1, min(12, 0.8 * T + 3)), log, "inner-fillet")
    outer = lambda e: (lambda t, p0, p1, pm, c: t == GeomAbs_Line and abs(pm.X()) < 1e-6 and abs(pm.Z()) < 1e-6)(*edge_info(e))
    s = try_fillet(s, outer, R.uniform(1, 2 * T), log, "outer-fillet") if R.random() < 0.5 else s
    hd = R.uniform(3, min(12, 0.4 * W))
    for k in range(R.randint(1, 3)):
        s = cut(s, cyl(T + (L - T) * (k + 1) / 4 + 0.0, W / 2, -1, hd / 2, T + 2))
    for k in range(R.randint(1, 2)):
        s = cut(s, cyl(-1, W / 2, T + (H - T) * (k + 1) / 3, hd / 2, T + 2, X))
    if R.random() < 0.5:  # slot in the base
        sl, sw = 0.25 * L, 0.5 * hd
        cx = T + 0.6 * (L - T)
        slot = fuse(fuse(box(cx - sl / 2, W * 0.2 - sw, -1, sl, 2 * sw, T + 2), cyl(cx - sl / 2, W * 0.2, -1, sw, T + 2)),
                    cyl(cx + sl / 2, W * 0.2, -1, sw, T + 2))
        s = cut(s, slot)
    return s, dict(L=L, W=W, T=T, H=H, hole_d=hd), log

def fam_enclosure(R):
    L, W, H = R.uniform(40, 140), R.uniform(30, 100), R.uniform(15, 60)
    t = R.uniform(1.5, 4)
    log = []
    s = box(0, 0, 0, L, W, H)
    s = try_fillet(s, vertical, R.uniform(2, min(12, 0.3 * min(L, W))), log, "corner")
    s = try_fillet(s, at_z(0), R.uniform(1, min(5, 0.3 * H)), log, "bottom-fillet") if R.random() < 0.6 else s
    faces = TopTools_ListOfShape()
    ex = TopExp_Explorer(s, TopAbs_FACE)
    while ex.More():
        f = TopoDS.Face(ex.Current()); a = BRepAdaptor_Surface(f)
        if a.GetType() == GeomAbs_Plane and abs(a.Plane().Location().Z() - H) < 1e-6 and abs(a.Plane().Axis().Direction().Z()) > 0.99:
            faces.Append(f)
        ex.Next()
    try:
        mk = BRepOffsetAPI_MakeThickSolid(); mk.MakeThickSolidByJoin(s, faces, -t, 1e-4); mk.Build()
        sh = unify(mk.Shape())
        if valid(sh): s = sh; log.append(f"shell t={t:.3g}")
        else: log.append("shell FAILED (dropped)")
    except Exception:
        log.append("shell FAILED (dropped)")
    bd = R.uniform(4, 8)
    for x, y in ((0.15, 0.2), (0.85, 0.2), (0.15, 0.8), (0.85, 0.8)) if R.random() < 0.7 else ():
        b = cut(cyl(x * L, y * W, t * 0.5, bd / 2, 0.7 * H), cyl(x * L, y * W, t, bd / 5, H))
        s = fuse(s, b)
    return s, dict(L=L, W=W, H=H, wall=t), log

def fam_shaft(R):
    n = R.randint(2, 5)
    rs = sorted([R.uniform(4, 30) for _ in range(n)], reverse=R.random() < 0.5)
    ls = [R.uniform(8, 50) for _ in range(n)]
    log = []
    z = 0; s = None
    for r, l in zip(rs, ls):
        c = cyl(0, 0, z, r, l); s = c if s is None else fuse(s, c); z += l
    total = z
    if R.random() < 0.7: s = try_chamfer(s, lambda e: circle_r(rs[0], 1e-5)(e) and edge_info(e)[1].Z() < 1e-6, R.uniform(0.5, 2), log, "end-chamfer")
    if R.random() < 0.5:  # groove
        k = R.randrange(n); zg = sum(ls[:k]) + 0.5 * ls[k]; gw = min(3, 0.3 * ls[k]); gd = 0.15 * rs[k]
        ring = cut(cyl(0, 0, zg - gw / 2, rs[k] + 1, gw), cyl(0, 0, zg - gw / 2 - 1, rs[k] - gd, gw + 2))
        s = cut(s, ring); log.append(f"groove z={zg:.3g}")
    if R.random() < 0.6:  # keyway on the largest step
        k = max(range(n), key=lambda i: rs[i]); kw = 0.3 * rs[k]; kd = 0.2 * rs[k]
        z0 = sum(ls[:k]) + 0.2 * ls[k]
        s = cut(s, box(-kw / 2, rs[k] - kd, z0, kw, kd + 1, 0.6 * ls[k])); log.append("keyway")
    if R.random() < 0.5:  # cross hole
        k = R.randrange(n); zc = sum(ls[:k]) + 0.5 * ls[k]
        s = cut(s, cyl(-rs[k] - 1, 0, zc, 0.25 * rs[k], 2 * rs[k] + 2, X))
        log.append("cross-hole")
    return s, dict(steps=n, radii=rs, lengths=ls, length=total), log

def fam_knob(R):
    D, H = R.uniform(20, 70), R.uniform(10, 40)
    log = []
    s = cyl(0, 0, 0, D / 2, H)
    if R.random() < 0.6:   # domed top: sphere cap
        rs = R.uniform(0.6, 1.5) * D
        cap = common(BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, H - rs + 0.15 * D), rs).Shape(), cyl(0, 0, H - 1, D / 2, 0.15 * D + 2))
        s = fuse(s, cap); log.append(f"dome R={rs:.3g}")
    s = try_fillet(s, lambda e: circle_r(D / 2, 1e-5)(e), R.uniform(1, min(6, 0.25 * D)), log, "rim-fillet")
    s = cut(s, cyl(0, 0, -1, R.uniform(2, 0.2 * D), 0.6 * H))
    if R.random() < 0.6:  # grip flutes: cylinders cut around the rim
        n = R.choice([6, 8, 10, 12]); fr = R.uniform(0.04, 0.09) * D
        for k in range(n):
            a = 2 * math.pi * k / n
            s = cut(s, cyl((D / 2 + 0.3 * fr) * math.cos(a), (D / 2 + 0.3 * fr) * math.sin(a), 0.2 * H, fr, 0.6 * H))
        log.append(f"flutes n={n}")
    return s, dict(D=D, H=H), log

def fam_slotplate(R):
    L, W, T = R.uniform(60, 160), R.uniform(40, 100), R.uniform(3, 10)
    log = []
    s = box(0, 0, 0, L, W, T)
    s = try_fillet(s, vertical, R.uniform(1, 8), log, "corner")
    for k in range(R.randint(1, 4)):
        sl, sw = R.uniform(8, 0.3 * L), R.uniform(1.5, 5)
        cx, cy = R.uniform(0.25, 0.75) * L, W * (k + 1) / 5
        slot = fuse(fuse(box(cx - sl / 2, cy - sw, -1, sl, 2 * sw, T + 2), cyl(cx - sl / 2, cy, -1, sw, T + 2)),
                    cyl(cx + sl / 2, cy, -1, sw, T + 2))
        s = cut(s, slot)
    if R.random() < 0.7:
        pw, ph = 0.2 * L, 0.3 * W
        pk = box(0.05 * L, 0.35 * W, 0.5 * T, pw, ph, T)
        pk = try_fillet(pk, vertical, R.uniform(1, 0.3 * min(pw, ph)), log, "pocket-corner")
        s = cut(s, pk)
    s = try_chamfer(s, at_z(T), R.uniform(0.3, min(1.5, 0.3 * T)), log, "top-chamfer") if R.random() < 0.6 else s
    return s, dict(L=L, W=W, T=T), log

def fam_standoff(R):
    af, H = R.uniform(6, 30), R.uniform(8, 50)   # hex across flats
    log = []
    rv = af / math.sqrt(3)
    hexs = prism_poly([(rv * math.cos(math.pi / 3 * k), rv * math.sin(math.pi / 3 * k)) for k in range(6)], 0, H)
    if R.random() < 0.7:  # chamfered hex corners: intersect with double cone
        c = fuse(cone(0, 0, 0, 0.9 * rv, 0.9 * rv + H / 2, H / 2), cone(0, 0, H / 2, 0.9 * rv + H / 2, 0.9 * rv, H / 2))
        hexs = common(hexs, c); log.append("corner-cones")
    s = cut(hexs, cyl(0, 0, -1, R.uniform(0.15, 0.3) * af, H + 2))
    if R.random() < 0.4:
        s = cut(s, cyl(0, 0, H - 0.3 * H, 0.38 * af, H)); log.append("counterbore")
    return s, dict(across_flats=af, H=H), log

def fam_gear(R):
    z = R.randint(10, 36); m = R.uniform(1, 3); b = R.uniform(5, 25)
    log = []
    rp = m * z / 2; ra = rp + m; rf = rp - 1.25 * m; rb = rp * math.cos(math.radians(20))
    # one tooth flank (involute, B-spline through points), mirrored -> closed tooth profile, patterned
    def inv(rr):
        t = math.sqrt(max(0, (rr / rb) ** 2 - 1)); return rb * (math.cos(t) + t * math.sin(t)), rb * (math.sin(t) - t * math.cos(t))
    half = math.pi / (2 * z) + (math.tan(math.radians(20)) - math.radians(20))   # half tooth angle at base circle
    r0 = max(rb, rf + 1e-3)
    rr = [r0 + (ra - r0) * k / 12 for k in range(13)]
    pts = []
    for r_ in rr:
        x, y = inv(r_); a = math.atan2(y, x)
        rho = math.hypot(x, y); pts.append((rho, half - a))
    from OCP.GC import GC_MakeArcOfCircle
    def flank(sign):
        arr = TColgp_Array1OfPnt(1, len(pts))
        for i, (rho, a) in enumerate(pts):
            arr.SetValue(i + 1, gp_Pnt(rho * math.cos(sign * a), rho * math.sin(sign * a), 0))
        return GeomAPI_PointsToBSpline(arr, 3, 3).Curve()
    f1, f2 = flank(1), flank(-1)
    p1a, p1b = f1.StartPoint(), f1.EndPoint(); p2a, p2b = f2.StartPoint(), f2.EndPoint()
    tip = GC_MakeArcOfCircle(p1b, gp_Pnt(ra, 0, 0), p2b).Value()
    # tooth base: extend the flanks radially inward below the root circle so the union with the root disc is clean
    k = (rf - 0.5) / r0
    q1, q2 = gp_Pnt(p1a.X() * k, p1a.Y() * k, 0), gp_Pnt(p2a.X() * k, p2a.Y() * k, 0)
    w = BRepBuilderAPI_MakeWire()   # closed loop: q1 -> flank 1 -> tip arc -> flank 2 (reversed) -> q2 -> q1
    for e in (BRepBuilderAPI_MakeEdge(q1, p1a).Edge(), BRepBuilderAPI_MakeEdge(f1).Edge(), BRepBuilderAPI_MakeEdge(tip).Edge(),
              TopoDS.Edge(BRepBuilderAPI_MakeEdge(f2).Edge().Reversed()), BRepBuilderAPI_MakeEdge(p2a, q2).Edge(),
              BRepBuilderAPI_MakeEdge(q2, q1).Edge()):
        w.Add(e)
    tooth = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire(), True).Face(), gp_Vec(0, 0, b)).Shape()
    s = cyl(0, 0, 0, rf, b)
    for k in range(z):
        t = gp_Trsf(); t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), Z), 2 * math.pi * k / z)
        tk = BRepBuilderAPI_Transform(tooth, t, True).Shape()
        op = BRepAlgoAPI_Fuse(s, tk); op.Build(); s = op.Shape()
    s = unify(s)
    bore = R.uniform(0.2, 0.45) * rf
    s = cut(s, cyl(0, 0, -1, bore, b + 2))
    if R.random() < 0.5:
        kw = 0.5 * bore; s = cut(s, box(-kw / 2, bore - 0.3 * kw, -1, kw, 0.8 * kw, b + 2)); log.append("keyway")
    return s, dict(teeth=z, module=m, width=b, bore=bore), log

def fam_angled(R):
    L, W, H = R.uniform(30, 100), R.uniform(20, 80), R.uniform(15, 60)
    log = []
    s = box(0, 0, 0, L, W, H)
    for k in range(R.randint(1, 3)):  # planar cuts at random angles
        ang = math.radians(R.uniform(15, 60)); side = R.choice([0, 1])
        big = 4 * (L + W + H)
        t = gp_Trsf(); t.SetRotation(gp_Ax1(gp_Pnt(L * side, 0, H * R.uniform(0.4, 0.9)), Y), ang if side == 0 else -ang)
        cutter = BRepBuilderAPI_Transform(box(-big / 2 + L * side, -1, H * 0.7, big, W + 2, big), t, True).Shape()
        s2 = cut(s, cutter)
        if valid(s2) and s2.NbChildren() > 0: s = s2; log.append(f"cut {math.degrees(ang):.3g}deg")
    for k in range(R.randint(1, 3)):  # tilted holes
        d = R.uniform(3, 0.3 * min(L, W)); a = math.radians(R.uniform(0, 35))
        dr = gp_Dir(math.sin(a), 0, -math.cos(a))
        p = gp_Pnt(L * (k + 1) / 4, W / 2, H + 5)
        s2 = cut(s, BRepPrimAPI_MakeCylinder(gp_Ax2(p, dr), d / 2, 3 * H).Shape())
        if valid(s2): s = s2; log.append(f"hole tilt={math.degrees(a):.3g}deg")
    s = try_fillet(s, vertical, R.uniform(1, 5), log, "corner") if R.random() < 0.5 else s
    return s, dict(L=L, W=W, H=H), log

FAMILIES = dict(plate=fam_plate, flange=fam_flange, lbracket=fam_lbracket, enclosure=fam_enclosure, shaft=fam_shaft,
                knob=fam_knob, slotplate=fam_slotplate, standoff=fam_standoff, gear=fam_gear, angled=fam_angled)


# ---------------------------------------------------------------- output
def census(s):
    cnt = {}; area = {}
    ex = TopExp_Explorer(s, TopAbs_FACE)
    while ex.More():
        f = TopoDS.Face(ex.Current()); t = TYPE_NAME.get(BRepAdaptor_Surface(f).GetType(), "freeform")
        g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g)
        cnt[t] = cnt.get(t, 0) + 1; area[t] = area.get(t, 0) + g.Mass()
        ex.Next()
    return cnt, area

def random_rotation(R):
    t = gp_Trsf()
    ax = gp_Dir(R.gauss(0, 1), R.gauss(0, 1), R.gauss(0, 1))
    t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), ax), R.uniform(0, 2 * math.pi))
    return t

def write_part(s, outdir, meta):
    os.makedirs(outdir, exist_ok=True)
    Interface_Static.SetCVal_s("write.step.schema", "AP214")
    w = STEPControl_Writer(); w.Transfer(s, STEPControl_AsIs); w.Write(os.path.join(outdir, "truth.step"))
    BRepMesh_IncrementalMesh(s, CHORD_MM, False, ANGLE_RAD, True)
    st = StlAPI_Writer(); st.ASCIIMode = False
    st.Write(s, os.path.join(outdir, "part.stl"))
    with open(os.path.join(outdir, "part.stl"), "rb") as f:
        f.seek(80); meta["triangles"] = int.from_bytes(f.read(4), "little")
    with open(os.path.join(outdir, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)

def build_one(family, idx, seed, out):
    pid = f"{family}_{idx:03d}"
    R = random.Random(f"{seed}:{family}:{idx}")
    try:
        s, params, log = FAMILIES[family](R)
    except Exception as e:
        return pid, f"build error: {e.__class__.__name__}: {e}"
    if s is None or not valid(s):
        return pid, "invalid shape"
    nsol = 0; ex = TopExp_Explorer(s, TopAbs_SOLID)
    while ex.More(): nsol += 1; ex.Next()
    if nsol != 1:
        return pid, f"{nsol} solids"
    rotated = R.random() < 1 / 3
    if rotated:
        s = BRepBuilderAPI_Transform(s, random_rotation(R), True).Shape()
    g = GProp_GProps(); BRepGProp.VolumeProperties_s(s, g); vol = g.Mass()
    g2 = GProp_GProps(); BRepGProp.SurfaceProperties_s(s, g2)
    x0, y0, z0, x1, y1, z1 = bbox(s)
    cnt, area = census(s)
    meta = dict(id=pid, family=family, seed=seed, params=params, features=log, rotated=rotated,
                volume=vol, area=g2.Mass(), diag=math.dist((x0, y0, z0), (x1, y1, z1)),
                faces=sum(cnt.values()), faces_by_type=cnt, area_by_type=area,
                stl_chord_mm=CHORD_MM, stl_angle_deg=math.degrees(ANGLE_RAD))
    write_part(s, os.path.join(out, pid), meta)
    return pid, None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--per", type=int, default=30); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--only", default=""); ap.add_argument("--procs", type=int, default=16)
    a = ap.parse_args()
    fams = [f for f in FAMILIES if not a.only or f in a.only.split(",")]
    jobs = [(f, i, a.seed, a.out) for f in fams for i in range(a.per)]
    from concurrent.futures import ProcessPoolExecutor
    bad = []
    with ProcessPoolExecutor(a.procs) as ex:
        for pid, err in ex.map(_job, jobs):
            if err: bad.append((pid, err))
    print(f"built {len(jobs) - len(bad)} / {len(jobs)} parts in {a.out}")
    for pid, err in bad: print(f"  skipped {pid}: {err}")

def quiet():
    """OCCT's STEP writer prints a transfer report on stdout; send this worker's stdout to null."""
    fd = os.open(os.devnull, os.O_WRONLY); os.dup2(fd, 1)

def _job(j):
    quiet()
    try:
        return build_one(*j)
    except Exception:
        return f"{j[0]}_{j[1]:03d}", traceback.format_exc(limit=2).strip().splitlines()[-1]

if __name__ == "__main__":
    main()
