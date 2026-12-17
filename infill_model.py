#!/usr/bin/env python3
"""infill_model.py: shell + infill density model for FDM prints, fitted to a measured mass.

An FDM print is not uniform. It has solid perimeter walls (horizontal thickness W),
solid bottom/top skins (vertical thickness TB/TT), and sparse infill of fill fraction f inside.
So the density is piecewise: delta = rho in the shell and f*rho in the core, and
    m = rho*V_shell + f*rho*V_core    ->  f = (m/rho - V_shell) / V_core
The center of mass is then the density-weighted average, which no longer equals the centroid.
The parts are voxelized at DX mm and each voxel is classified as shell or core.
"""
import numpy as np

RHO = 1.24e-3            # g/mm^3, PLA
W, TB, TT = 0.9, 0.8, 0.8   # mm: 2 perimeters x 0.45, 4 bottom / 4 top layers x 0.2 (assumed slicer settings)
DX = 0.1


def fit(name, inside, shell, cell_vol, coords, m_meas):
    vs = shell.sum() * cell_vol
    vc = (inside & ~shell).sum() * cell_vol
    f = (m_meas / RHO - vs) / vc
    w = np.where(shell, 1.0, f) * inside
    com = [(c * w).sum() / w.sum() for c in coords]
    cen = [(c * inside).sum() / inside.sum() for c in coords]
    print(f"{name}: V_shell={vs:.0f} mm^3  V_core={vc:.0f} mm^3  fitted infill f={f*100:.1f}%")
    print(f"   centroid (uniform)   = ({cen[0]:.2f}, {cen[1]:.2f}, {cen[2]:.2f}) mm")
    print(f"   center of mass (fit) = ({com[0]:.2f}, {com[1]:.2f}, {com[2]:.2f}) mm")
    return f


def plate(m_meas, t=3.0):
    x = np.arange(DX / 2, 40, DX); y = np.arange(DX / 2, 80, DX); z = np.arange(DX / 2, t, DX)
    X, Y = np.meshgrid(x, y, indexing="ij")
    top = 80 - X**2 / 20
    inside2 = Y <= top
    # horizontal distance to the outline: edges x=0, y=0, and the parabola (sampled)
    xs = np.linspace(0, 40, 4001); ps = np.c_[xs, 80 - xs**2 / 20]
    d_par = np.full(X.shape, np.inf)
    for px, py in ps[::4]:
        d_par = np.minimum(d_par, np.hypot(X - px, Y - py))
    d = np.minimum.reduce([X, Y, d_par])
    wall2 = inside2 & (d < W)
    Z = z[None, None, :]
    inside = np.broadcast_to(inside2[..., None], X.shape + (len(z),))
    shell = inside & (wall2[..., None] | (Z < TB) | (Z > t - TT))
    coords = [np.broadcast_to(X[..., None], inside.shape), np.broadcast_to(Y[..., None], inside.shape),
              np.broadcast_to(Z, inside.shape)]
    return fit("plate", inside, shell, DX**3, coords, m_meas)


def cone(m_meas, r0=15.0, h=30.0):
    # axisymmetric: integrate over (r, z) with weight 2*pi*r (cylindrical dV = r dr dtheta dz)
    r = np.arange(DX / 2, r0, DX); z = np.arange(DX / 2, h, DX)
    R, Z = np.meshgrid(r, z, indexing="ij")
    rs = r0 * (1 - Z / h)                     # surface radius at height z
    inside = R <= rs
    zs = h * (1 - R / r0)                      # surface height above radius r (top skin is vertical depth)
    d_side = (rs - R) * h / np.hypot(h, r0)    # perpendicular distance to the slanted surface
    horiz = rs - R                             # horizontal distance (perimeters are horizontal)
    shell = inside & ((horiz < W) | (Z < TB) | (zs - Z < TT))
    wgt = 2 * np.pi * R * DX * DX
    vs = (shell * wgt).sum(); vc = ((inside & ~shell) * wgt).sum()
    f = (m_meas / RHO - vs) / vc
    dens = np.where(shell, 1.0, f) * inside * wgt
    zc = (Z * dens).sum() / dens.sum(); zu = (Z * inside * wgt).sum() / (inside * wgt).sum()
    print(f"cone : V_shell={vs:.0f} mm^3  V_core={vc:.0f} mm^3  fitted infill f={f*100:.1f}%")
    print(f"   centroid z (uniform)   = {zu:.2f} mm   (h/4 = {h/4})")
    print(f"   center of mass z (fit) = {zc:.2f} mm")
    return f


if __name__ == "__main__":
    import sys
    mp = float(sys.argv[1]) if len(sys.argv) > 1 else 5.16
    mc = float(sys.argv[2]) if len(sys.argv) > 2 else 3.44
    plate(mp); cone(mc)
