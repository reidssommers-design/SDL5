#!/usr/bin/env python3
"""gen_parts.py: generate the test parts as binary STLs (units: mm).

  parabolic_plate.stl  region 0 <= x <= 40, 0 <= y <= 80 - x^2/20, extruded 3 mm
                       (the region 0 <= y <= 4 - u^2, 0 <= u <= 2 scaled by 20 mm)
  cone.stl             solid cone, base radius 15, height 30, base on z = 0
  icecream.stl         below the cone phi = pi/4 and inside a sphere rho <= 30
                       (apex at origin; computed only, not printed: it needs supports)
"""
import struct

import numpy as np

N = 200  # segments for curved edges


def write_stl(path, tris):
    tris = np.asarray(tris, dtype=np.float32)
    with open(path, "wb") as f:
        f.write(b"stl-mass-props".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t in tris:
            n = np.cross(t[1] - t[0], t[2] - t[0])
            n = n / (np.linalg.norm(n) or 1.0)
            f.write(struct.pack("<12fH", *n, *t[0], *t[1], *t[2], 0))


def extrude_convex(poly, h):
    """Extrude a convex CCW polygon (list of (x, y)) from z=0 to z=h."""
    p = np.asarray(poly, dtype=float)
    bot = np.c_[p, np.zeros(len(p))]
    top = np.c_[p, np.full(len(p), h)]
    tris = []
    for i in range(1, len(p) - 1):
        tris.append([bot[0], bot[i + 1], bot[i]])   # bottom faces -z (clockwise seen from above)
        tris.append([top[0], top[i], top[i + 1]])   # top faces +z
    for i in range(len(p)):
        j = (i + 1) % len(p)
        tris.append([bot[i], bot[j], top[j]])
        tris.append([bot[i], top[j], top[i]])
    return tris


def parabolic_plate(t=3.0):
    xs = np.linspace(0, 40, N + 1)
    curve = [(x, 80 - x**2 / 20) for x in xs[::-1]]   # (40,0) ... (0,80)
    poly = [(0.0, 0.0)] + curve                         # counter-clockwise outline
    return extrude_convex(poly, t)


def cone(r=15.0, h=30.0):
    th = np.linspace(0, 2 * np.pi, N, endpoint=False)
    rim = np.c_[r * np.cos(th), r * np.sin(th), np.zeros(N)]
    apex, base_c = np.array([0, 0, h]), np.zeros(3)
    tris = []
    for i in range(N):
        j = (i + 1) % N
        tris.append([rim[i], rim[j], apex])     # side, outward
        tris.append([base_c, rim[j], rim[i]])   # base, facing -z
    return tris


def icecream(R=30.0, phi_max=np.pi / 4, nphi=60):
    th = np.linspace(0, 2 * np.pi, N, endpoint=False)
    phis = np.linspace(0, phi_max, nphi + 1)

    def sph(p, t):
        return np.array([R * np.sin(p) * np.cos(t), R * np.sin(p) * np.sin(t), R * np.cos(p)])

    origin = np.zeros(3)
    tris = []
    for i in range(N):
        j = (i + 1) % N
        # cone side: apex -> rim at phi_max, outward normal points away from the axis and down
        tris.append([origin, sph(phi_max, th[j]), sph(phi_max, th[i])])
        # spherical cap
        for k in range(nphi):
            p0, p1 = phis[k], phis[k + 1]
            if k == 0:
                tris.append([sph(0, 0), sph(p1, th[i]), sph(p1, th[j])])
            else:
                tris.append([sph(p0, th[i]), sph(p1, th[i]), sph(p1, th[j])])
                tris.append([sph(p0, th[i]), sph(p1, th[j]), sph(p0, th[j])])
    return tris


if __name__ == "__main__":
    write_stl("parabolic_plate.stl", parabolic_plate())
    write_stl("cone.stl", cone())
    write_stl("icecream.stl", icecream())
    print("wrote parabolic_plate.stl, cone.stl, icecream.stl")
