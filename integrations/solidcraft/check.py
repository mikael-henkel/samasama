import json, glob, sys
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec = 90

def loops_of(rec):
    pts = [list(map(F, v["point"])) for v in rec["vertices"]]
    interior = {}
    for i, e in enumerate(rec["edges"]):
        c = e["curve"]
        if c["kind"] == "polyline":
            t0, t1 = e["interval"]
            ids = []
            for t, p in enumerate(c["points"]):
                if t0 < t < t1:
                    ids.append(len(pts)); pts.append(list(map(F, p)))
            interior[i] = ids
    faces = []
    for si, sh in enumerate(rec["shells"]):
        if sh["kind"] != "faces": continue
        for of in sh["faces"]:
            f = rec["faces"][of["face"]]
            ls = []
            for l in f["loops"]:
                if l["kind"] != "edges": continue
                seq = []
                for oe in l["edges"]:
                    e = rec["edges"][oe["edge"]]
                    v0, v1 = e["vertices"]
                    mid = interior.get(oe["edge"], [])
                    seq += [v0] + mid if oe["forward"] else [v1] + mid[::-1]
                ls.append(seq)
            faces.append((of["forward"], ls))
    return pts, faces

def sub(a, b): return [a[0]-b[0], a[1]-b[1], a[2]-b[2]]
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def dot(a, b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]

def props(pts, faces):
    # reference point: the first vertex (not the origin), fan from each loop's LAST vertex
    o = pts[0]
    V = F(0); M = [F(0)]*3; S = {}
    pairs = [(0,0),(1,1),(2,2),(1,2),(2,0),(0,1)]
    for k in pairs: S[k] = F(0)
    area = Decimal(0)
    for fwd, ls in faces:
        p0 = sub(pts[ls[0][0]], o)
        A = [F(0)]*3
        for l in ls:
            for i in range(len(l)):
                a = sub(pts[l[i]], o); b = sub(pts[l[(i+1) % len(l)]], o)
                if not fwd: a, b = b, a
                d = dot(p0, cross(a, b))
                V += d
                s = [p0[j]+a[j]+b[j] for j in range(3)]
                for j in range(3): M[j] += d*s[j]
                for (i2, j2) in pairs:
                    S[(i2,j2)] += d*(p0[i2]*p0[j2]+a[i2]*a[j2]+b[i2]*b[j2]+s[i2]*s[j2])
                c = cross(sub(a, p0), sub(b, p0))
                A = [A[j]+c[j] for j in range(3)]
        n = dot(A, A)
        area += (Decimal(n.numerator)/Decimal(n.denominator)).sqrt()/2
    V /= 6; M = [m/24 for m in M]; S = {k: v/120 for k, v in S.items()}
    c = [m/V for m in M]
    cen = [c[j] + o[j] for j in range(3)]
    Sc = {k: S[k] - M[k[0]]*M[k[1]]/V for k in pairs}
    mom = [Sc[(1,1)]+Sc[(2,2)], Sc[(2,2)]+Sc[(0,0)], Sc[(0,0)]+Sc[(1,1)]]
    prod = [Sc[(1,2)], Sc[(2,0)], Sc[(0,1)]]
    return V, area, cen, mom, prod


def main():
    bad = 0
    for fn in sorted(glob.glob(sys.argv[1] + "/case*.json")):
        d = json.load(open(fn))
        pts, faces = loops_of(d["record"])
        V, area, cen, mom, prod = props(pts, faces)
        ex = d["exact"]
        ok = (float(V) == ex["volume"] and [float(x) for x in cen] == ex["centroid"]
              and [float(x) for x in mom] == ex["moments"] and [float(x) for x in prod] == ex["products"]
              and float(area) == ex["area"])
        if not ok:
            bad += 1
            print("MISMATCH", d["name"], float(V), ex["volume"], [float(x) for x in mom], ex["moments"], float(area), ex["area"])
        else:
            print("ok", d["name"], "area_cr" if ex["area_cr"] else "area faithful", "planar" if ex.get("planar") else "non-planar")
    print("mismatches:", bad)
if __name__ == "__main__":
    main()
