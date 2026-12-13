"""Score one converted STEP against the CAD it came from.

    from score import score_part;  score_part(truth_step, result_step, meta) -> dict

Measures (all against the true B-rep, not against the STL):
  valid / solids / open_shells   result read back with OCCT and checked (BRepCheck)
  vol_err_pct                    |V_result - V_truth| / V_truth, only when the result is one closed solid
  analytic_recovered_pct         area-weighted share of the truth's planes / cylinders / cones / spheres / tori that are covered
                                 by a result face of the SAME type and the same surface (axis, position, radius), sampled
                                 on the truth face; per type in recovered_by_type
  faces_recovered / analytic_faces  truth analytic faces with >= 95 % of their samples covered that way
  freeform_covered_pct           truth B-spline (and other) faces: share of samples within dev_tol of ANY result face
  result_faces, result_by_type, bspline_faces, face_ratio (result faces / truth faces)
  dev_p99 / dev_max, rev_p99 / rev_max   sampled distances truth surface -> result and result -> truth (mm),
                                 both shapes tessellated finely (deflection 2e-5 x diagonal)
  pass                           valid, exactly as many solids as the truth, vol_err <= 1 %, analytic_recovered >= 95 %,
                                 worst point (either direction) <= 0.1 mm (the STL export chord)
Tolerances: position tol_pos = max(0.01 mm, 1e-4 x diagonal); radius tol_pos + 0.1 % R; axis angle 0.2 deg;
dev_tol = max(0.02 mm, 2e-4 x diagonal).
"""
import math
import numpy as np

from OCP.STEPControl import STEPControl_Reader
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID, TopAbs_SHELL
from OCP.TopoDS import TopoDS
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Plane, GeomAbs_Cylinder, GeomAbs_Cone, GeomAbs_Sphere, GeomAbs_Torus
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRep import BRep_Builder
from OCP.TopoDS import TopoDS_Compound
from OCP.gp import gp_Pnt
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib

TYPE = {GeomAbs_Plane: "plane", GeomAbs_Cylinder: "cylinder", GeomAbs_Cone: "cone", GeomAbs_Sphere: "sphere",
        GeomAbs_Torus: "torus"}
ANALYTIC = set(TYPE.values())
SAMPLES_PER_FACE = 24
MAX_DEV_MM = 0.1   # = the STL export chord: a result may not be further from the CAD than the mesh it was made from


def load(path):
    r = STEPControl_Reader()
    if int(r.ReadFile(path)) != 1:   # IFSelect_RetDone
        return None
    r.TransferRoots()
    return r.OneShape()

def faces_of(s):
    out = []; ex = TopExp_Explorer(s, TopAbs_FACE)
    while ex.More(): out.append(TopoDS.Face(ex.Current())); ex.Next()
    return out

def count(s, kind):
    n = 0; ex = TopExp_Explorer(s, kind)
    while ex.More(): n += 1; ex.Next()
    return n

def diag_of(s):
    b = Bnd_Box(); BRepBndLib.Add_s(s, b); lo, hi = b.CornerMin(), b.CornerMax()
    return math.dist((lo.X(), lo.Y(), lo.Z()), (hi.X(), hi.Y(), hi.Z()))

def vec(p): return np.array([p.X(), p.Y(), p.Z()])

def surf_info(f):
    """(type, params) with params in a canonical form for comparison."""
    a = BRepAdaptor_Surface(f); t = TYPE.get(a.GetType(), "freeform")
    if t == "plane":
        pl = a.Plane(); return t, dict(p=vec(pl.Location()), n=vec(pl.Axis().Direction()))
    if t == "cylinder":
        c = a.Cylinder(); return t, dict(p=vec(c.Location()), d=vec(c.Axis().Direction()), r=c.Radius())
    if t == "cone":
        c = a.Cone(); return t, dict(p=vec(c.Apex()), d=vec(c.Axis().Direction()), ang=c.SemiAngle())
    if t == "sphere":
        c = a.Sphere(); return t, dict(p=vec(c.Location()), r=c.Radius())
    if t == "torus":
        c = a.Torus(); return t, dict(p=vec(c.Location()), d=vec(c.Axis().Direction()), r=c.MajorRadius(), r2=c.MinorRadius())
    return t, {}

def line_dist(p, d, q):
    w = q - p; return np.linalg.norm(w - d * np.dot(w, d))

def same_surface(t, a, b, tol, ang):
    ca = math.cos(ang)
    if t == "plane":
        return abs(np.dot(a["n"], b["n"])) > ca and abs(np.dot(b["p"] - a["p"], a["n"])) < tol
    if t == "cylinder":
        return abs(np.dot(a["d"], b["d"])) > ca and line_dist(a["p"], a["d"], b["p"]) < tol and abs(a["r"] - b["r"]) < tol + 1e-3 * a["r"]
    if t == "cone":
        return abs(np.dot(a["d"], b["d"])) > ca and line_dist(a["p"], a["d"], b["p"]) < tol and abs(abs(a["ang"]) - abs(b["ang"])) < ang
    if t == "sphere":
        return np.linalg.norm(a["p"] - b["p"]) < tol and abs(a["r"] - b["r"]) < tol + 1e-3 * a["r"]
    if t == "torus":
        return (abs(np.dot(a["d"], b["d"])) > ca and np.linalg.norm(a["p"] - b["p"]) < tol and abs(a["r"] - b["r"]) < tol + 1e-3 * a["r"]
                and abs(a["r2"] - b["r2"]) < tol + 1e-3 * a["r2"])
    return False

def tess(s, defl):
    BRepMesh_IncrementalMesh(s, defl, False, 0.2, True)

def face_samples(f, rng, k=SAMPLES_PER_FACE):
    """k random points inside the face, area-weighted over its own fine triangulation (off a curved surface by at most the
    tessellation deflection, far below tol). Mesh nodes alone would sit on the boundary of a planar face."""
    loc = TopLoc_Location(); tr = BRep_Tool.Triangulation_s(f, loc)
    if tr is None or tr.NbTriangles() == 0: return np.zeros((0, 3))
    T = loc.Transformation()
    V = np.array([vec(tr.Node(i).Transformed(T)) for i in range(1, tr.NbNodes() + 1)])
    F = np.array([tr.Triangle(i).Get() for i in range(1, tr.NbTriangles() + 1)]) - 1
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    w = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    if w.sum() <= 0: return V[:k]
    idx = rng.choice(len(F), k, p=w / w.sum())
    u, v = rng.random(k), rng.random(k)
    m = u + v > 1; u[m], v[m] = 1 - u[m], 1 - v[m]
    return a[idx] + u[:, None] * (b[idx] - a[idx]) + v[:, None] * (c[idx] - a[idx])

def mesh_arrays(s):
    Vs, Fs, off = [], [], 0
    for f in faces_of(s):
        loc = TopLoc_Location(); tr = BRep_Tool.Triangulation_s(f, loc)
        if tr is None: continue
        T = loc.Transformation()
        V = np.array([vec(tr.Node(i).Transformed(T)) for i in range(1, tr.NbNodes() + 1)])
        F = np.array([tr.Triangle(i).Get() for i in range(1, tr.NbTriangles() + 1)]) - 1
        Vs.append(V); Fs.append(F + off); off += len(V)
    if not Vs: return None, None
    return np.vstack(Vs), np.vstack(Fs)

def dist_point_shape(p, shape):
    d = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(), shape)
    return d.Value() if d.IsDone() else 1e300

def compound(fs):
    c = TopoDS_Compound(); b = BRep_Builder(); b.MakeCompound(c)
    for f in fs: b.Add(c, f)
    return c

def point_tri_dist(P, A, B, C):
    """Exact distance from points P[i] to triangles (A[i], B[i], C[i]), vectorised (Ericson, Real-Time Collision Detection 5.1.5)."""
    ab, ac, ap = B - A, C - A, P - A
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = P - B; d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = P - C; d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    den = va + vb + vc; den[den == 0] = 1e-300
    v, w = vb / den, vc / den
    Q = A + ab * v[:, None] + ac * w[:, None]                                    # inside the face
    with np.errstate(divide="ignore", invalid="ignore"):
        t_ab = np.clip(d1 / (d1 - d3), 0, 1); t_ac = np.clip(d2 / (d2 - d6), 0, 1)
        t_bc = np.clip((d4 - d3) / ((d4 - d3) + (d5 - d6)), 0, 1)
    edge = [A + ab * np.nan_to_num(t_ab)[:, None], A + ac * np.nan_to_num(t_ac)[:, None],
            B + (C - B) * np.nan_to_num(t_bc)[:, None]]
    inside = (va >= 0) & (vb >= 0) & (vc >= 0)
    dist = np.linalg.norm(P - Q, axis=1)
    de = np.min([np.linalg.norm(P - E, axis=1) for E in edge], axis=0)
    return np.where(inside, np.minimum(dist, de), de)

def surface_points(V, F, n, rng):
    """n area-weighted random points on a triangle mesh and the triangle each lies on."""
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    w = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    idx = rng.choice(len(F), n, p=w / w.sum())
    u, v = rng.random(n), rng.random(n); m = u + v > 1; u[m], v[m] = 1 - u[m], 1 - v[m]
    return a[idx] + u[:, None] * (b[idx] - a[idx]) + v[:, None] * (c[idx] - a[idx]), idx

def split_long(TA, TB, TC, h):
    """Bisect triangles along their longest edge until no edge is longer than h (planar faces come as long slivers)."""
    out = []
    while len(TA):
        lab, lbc, lca = (np.linalg.norm(TB - TA, axis=1), np.linalg.norm(TC - TB, axis=1), np.linalg.norm(TA - TC, axis=1))
        lmax = np.maximum(np.maximum(lab, lbc), lca)
        ok = lmax <= h
        out.append((TA[ok], TB[ok], TC[ok]))
        A, B, C, ab, bc = TA[~ok], TB[~ok], TC[~ok], lab[~ok], lbc[~ok]
        if not len(A): break
        # rotate each triangle so its longest edge is (A, B), then split at the midpoint of AB
        e = np.where(ab >= np.maximum(bc, np.linalg.norm(A - C, axis=1)), 0, np.where(bc >= np.linalg.norm(A - C, axis=1), 1, 2))
        A2 = np.where((e == 0)[:, None], A, np.where((e == 1)[:, None], B, C))
        B2 = np.where((e == 0)[:, None], B, np.where((e == 1)[:, None], C, A))
        C2 = np.where((e == 0)[:, None], C, np.where((e == 1)[:, None], A, B))
        M = 0.5 * (A2 + B2)
        TA, TB, TC = np.vstack([A2, M]), np.vstack([M, B2]), np.vstack([C2, C2])
    return tuple(np.vstack([o[i] for o in out]) for i in range(3))

def sampled_dev(Va, Fa, Vb, Fb, n, rng, h):
    """Distances from n area-weighted points on mesh A to mesh B. B is first split so that no edge is longer than h; the
    candidates below are exact (no missed triangle)."""
    P, _ = surface_points(Va, Fa, n, rng)
    return dist_to_mesh(P, Vb, Fb, h)

def dist_to_mesh(P, Vb, Fb, h):
    """Exact distances from points P to triangle mesh (Vb, Fb); B is first split so that no edge is longer than h."""
    from scipy.spatial import cKDTree
    n = len(P)
    TA, TB, TC = split_long(Vb[Fb[:, 0]], Vb[Fb[:, 1]], Vb[Fb[:, 2]], h)
    G = (TA + TB + TC) / 3
    # every point of a triangle is within its longest edge of the centroid, so with d0 = distance to the triangle of the
    # nearest centroid (an upper bound), the true nearest triangle has its centroid within d0 + rmax: check all of those
    rmax = max(np.linalg.norm(TB - TA, axis=1).max(), np.linalg.norm(TC - TB, axis=1).max(), np.linalg.norm(TA - TC, axis=1).max())
    tree = cKDTree(G)
    _, i0 = tree.query(P, k=1)
    best = point_tri_dist(P, TA[i0], TB[i0], TC[i0])
    lists = tree.query_ball_point(P, best + rmax)
    pi = np.repeat(np.arange(n), [len(l) for l in lists]); ti = np.concatenate([np.asarray(l, dtype=np.int64) for l in lists])
    for s in range(0, len(pi), 2_000_000):
        a, t = pi[s:s + 2_000_000], ti[s:s + 2_000_000]
        np.minimum.at(best, a, point_tri_dist(P[a], TA[t], TB[t], TC[t]))
    return best

def score_part(truth_path, result_path, meta):
    rng = np.random.default_rng(0)
    out = dict(id=meta["id"], family=meta["family"], truth_faces=meta["faces"])
    truth = load(truth_path)
    res = load(result_path) if result_path else None
    if res is None or res.IsNull() or count(res, TopAbs_FACE) == 0:
        out.update(read=False, valid=False, solids=0, passed=False); return out
    diag = meta["diag"]
    tol = max(0.01, 1e-4 * diag); ang = math.radians(0.2); dev_tol = max(0.02, 2e-4 * diag)
    out["read"] = True
    out["valid"] = bool(BRepCheck_Analyzer(res).IsValid())
    out["solids"] = count(res, TopAbs_SOLID)
    out["open_shells"] = max(0, count(res, TopAbs_SHELL) - out["solids"])
    if out["solids"] >= 1:
        g = GProp_GProps(); BRepGProp.VolumeProperties_s(res, g)
        out["vol_err_pct"] = 100 * abs(abs(g.Mass()) - meta["volume"]) / meta["volume"]
    rfaces = faces_of(res)
    rinfo = [surf_info(f) for f in rfaces]
    by = {}
    for t, _ in rinfo: by[t] = by.get(t, 0) + 1
    out.update(result_faces=len(rfaces), result_by_type=by, bspline_faces=by.get("freeform", 0),
               face_ratio=len(rfaces) / max(1, meta["faces"]))
    # sampling meshes
    tess(truth, 2e-5 * diag); tess(res, 2e-5 * diag)
    all_res = compound(rfaces)
    rec_area = 0.0; an_area = 0.0; rec_by = {}; area_by = {}; faces_ok = 0; an_faces = 0
    ff_cov = 0.0; ff_area = 0.0
    for f in faces_of(truth):
        t, prm = surf_info(f)
        g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g); A = g.Mass()
        P = face_samples(f, rng)
        if len(P) == 0: continue
        if t in ANALYTIC:
            cand = [rf for rf, (rt, rp) in zip(rfaces, rinfo) if rt == t and same_surface(t, prm, rp, tol, ang)]
            if cand:
                cs = compound(cand)
                frac = float(np.mean([dist_point_shape(p, cs) <= tol for p in P]))
            else:
                frac = 0.0
            an_area += A; rec_area += A * frac; an_faces += 1; faces_ok += frac >= 0.95
            area_by[t] = area_by.get(t, 0) + A; rec_by[t] = rec_by.get(t, 0) + A * frac
        else:
            frac = float(np.mean([dist_point_shape(p, all_res) <= dev_tol for p in P]))
            ff_area += A; ff_cov += A * frac
    out["analytic_recovered_pct"] = 100 * rec_area / an_area if an_area else None
    out["recovered_by_type"] = {t: round(100 * rec_by[t] / area_by[t], 2) for t in area_by}
    out["faces_recovered"], out["analytic_faces"] = int(faces_ok), an_faces
    out["freeform_covered_pct"] = 100 * ff_cov / ff_area if ff_area else None
    Vt, Ft = mesh_arrays(truth); Vr, Fr = mesh_arrays(res)
    if Vt is not None and Vr is not None:
        d1 = sampled_dev(Vt, Ft, Vr, Fr, 20000, rng, h=5e-3 * diag); d2 = sampled_dev(Vr, Fr, Vt, Ft, 20000, rng, h=5e-3 * diag)
        out.update(dev_p99=float(np.percentile(d1, 99)), dev_max=float(d1.max()),
                   rev_p99=float(np.percentile(d2, 99)), rev_max=float(d2.max()))
    worst = max(out.get("dev_max", 1e9), out.get("rev_max", 1e9))
    out["passed"] = bool(out["valid"] and out["solids"] == 1 and out.get("vol_err_pct", 1e9) <= 1.0
                         and (out["analytic_recovered_pct"] or 0) >= 95.0 and worst <= MAX_DEV_MM)
    return out
