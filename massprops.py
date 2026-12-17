#!/usr/bin/env python3
"""massprops.py: volume, surface area, mass and center of mass of a closed STL mesh.

Method (scalar triple product):
  Each triangle (a, b, c) of a closed, outward-oriented mesh forms a tetrahedron
  with the origin. Its signed volume is  V_i = (1/6) a . (b x c).
  The signed volumes add up to the enclosed volume: pieces outside the solid
  cancel because they are counted once positive and once negative.
  The centroid of tetrahedron i is (0 + a + b + c)/4, so
      centroid = sum(V_i * (a+b+c)/4) / sum(V_i).
  Surface area = sum( |(b-a) x (c-a)| / 2 ).

Usage: python3 massprops.py part.stl [--density 1.24]   (density in g/cm^3, mm units)
"""
import argparse
import struct
import sys

import numpy as np


def load_stl(path):
    """Return an (n, 3, 3) array of triangle vertices. Reads binary or ASCII STL."""
    with open(path, "rb") as f:
        data = f.read()
    if len(data) >= 84:
        n = struct.unpack("<I", data[80:84])[0]
        if 84 + 50 * n == len(data):  # binary STL
            rec = np.dtype([("normal", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
            return np.frombuffer(data, dtype=rec, count=n, offset=84)["v"].astype(np.float64)
    verts = [list(map(float, line.split()[1:4]))
             for line in data.decode("ascii", "ignore").splitlines()
             if line.strip().startswith("vertex")]
    return np.array(verts, dtype=np.float64).reshape(-1, 3, 3)


def mass_properties(tris):
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    v_i = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0      # signed tetra volumes
    volume = v_i.sum()
    centroid = (v_i[:, None] * (a + b + c) / 4.0).sum(axis=0) / volume
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum()
    return volume, area, centroid


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stl")
    p.add_argument("--density", type=float, default=1.24, help="g/cm^3 (PLA ~1.24)")
    args = p.parse_args()

    tris = load_stl(args.stl)
    vol, area, cen = mass_properties(tris)
    if vol < 0:
        print("warning: negative volume, the mesh normals point inward", file=sys.stderr)
        vol, cen = -vol, cen  # centroid formula is already sign-safe
    mass = vol / 1000.0 * args.density  # mm^3 -> cm^3 -> g

    print(f"file          {args.stl}")
    print(f"triangles     {len(tris)}")
    print(f"volume        {vol:.2f} mm^3  ({vol/1000:.4f} cm^3)")
    print(f"surface area  {area:.2f} mm^2")
    print(f"mass          {mass:.3f} g   (solid, density {args.density} g/cm^3)")
    print(f"centroid      ({cen[0]:.3f}, {cen[1]:.3f}, {cen[2]:.3f}) mm")


if __name__ == "__main__":
    main()
