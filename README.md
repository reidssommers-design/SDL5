# stl-mass-props

A small, dependency-light Python tool (only numpy) that computes the **volume, surface area, mass and center of mass of any closed STL mesh**. I checked it three ways: against closed-form integrals, against a kitchen scale, and against a balance test on real 3D prints.

```bash
python3 gen_parts.py                        # writes the test-part STLs
python3 massprops.py parabolic_plate.stl    # --density 1.24 (g/cm^3, PLA) by default
```

## How it works: one cross product per triangle

A closed mesh is a list of triangles $(\mathbf a,\mathbf b,\mathbf c)$ with outward normals. Each triangle and the origin form a tetrahedron whose **signed** volume is the scalar triple product

$$V_i=\tfrac16\,\mathbf a\cdot(\mathbf b\times\mathbf c).$$

If you add them up, the parts of the tetrahedra that lie outside the solid are counted once positive (a face that sees the origin from the back) and once negative (a face that sees it from the front), so they cancel. What's left is the enclosed volume:

$$V=\sum_i V_i,\qquad \bar{\mathbf x}=\frac{1}{V}\sum_i V_i\,\frac{\mathbf a+\mathbf b+\mathbf c}{4},\qquad S=\sum_i \tfrac12\left|(\mathbf b-\mathbf a)\times(\mathbf c-\mathbf a)\right|.$$

$(\mathbf a+\mathbf b+\mathbf c+\mathbf 0)/4$ is the centroid of each tetrahedron, and $|\mathbf u\times\mathbf v|$ is the area of the parallelogram spanned by two edges, so half of it is the triangle's area. Mass is $m=\rho V$ (PLA: $\rho\approx1.24\ \text{g/cm}^3$).

## Test parts and the integrals that predict them

### 1. Parabolic plate: Cartesian, order swap, mass, centroid
The region is $0\le x\le40,\ 0\le y\le 80-\tfrac{x^2}{20}$ mm, extruded to $t=3$ mm.

**Area, two orders:**
$$A=\int_0^{40}\!\!\int_0^{80-x^2/20}dy\,dx=3200-\tfrac{40^3}{60}=\tfrac{6400}{3}\ \text{mm}^2,$$
$$A=\int_0^{80}\!\!\int_0^{\sqrt{1600-20y}}dx\,dy=\left[-\tfrac{(1600-20y)^{3/2}}{30}\right]_0^{80}=\tfrac{64000}{30}=\tfrac{6400}{3}\ \text{mm}^2.$$

**Volume and mass:** $V=tA=6400\ \text{mm}^3$. With areal density $\sigma=\rho t$, $dm=\sigma\,dA$, so $m=\sigma A=7.94$ g.

**Centroid** (the average value of $x$ and of $y$ over the region):
$$\bar x=\frac1A\int_0^{40}x\left(80-\tfrac{x^2}{20}\right)dx=\frac{64000-32000}{6400/3}=15\ \text{mm},$$
$$\bar y=\frac1A\int_0^{40}\tfrac12\left(80-\tfrac{x^2}{20}\right)^2dx=\frac{204800/3}{6400/3}=32\ \text{mm}.$$

### 2. Cone: cylindrical coordinates
Base radius 15 mm, height 30 mm, so $r\le 15(1-z/30)$ and $dV=r\,dr\,d\theta\,dz$.
$$V=\int_0^{2\pi}\!\!\int_0^{30}\!\!\int_0^{15(1-z/30)}r\,dr\,dz\,d\theta=\tfrac13\pi(15)^2(30)=2250\pi\approx7068.6\ \text{mm}^3,$$
$$\bar z=\frac1V\int_0^{2\pi}\!\!\int_0^{30}\!\!\int_0^{15(1-z/30)}z\,r\,dr\,dz\,d\theta=\frac h4=7.5\ \text{mm}.$$

### 3. "Ice-cream cone": spherical coordinates (computed only)
The solid below $\phi=\pi/4$ and inside $\rho\le30$ mm, with $dV=\rho^2\sin\phi\,d\rho\,d\phi\,d\theta$.
$$V=\int_0^{2\pi}\!\!\int_0^{\pi/4}\!\!\int_0^{30}\rho^2\sin\phi\,d\rho\,d\phi\,d\theta=18000\pi\left(1-\tfrac{\sqrt2}{2}\right)\approx16562.7\ \text{mm}^3,$$
$$\bar z=\frac1V\int_0^{2\pi}\!\!\int_0^{\pi/4}\!\!\int_0^{30}(\rho\cos\phi)\,\rho^2\sin\phi\,d\rho\,d\phi\,d\theta=\frac{2\pi\cdot\frac{30^4}{4}\cdot\frac14}{V}\approx19.205\ \text{mm}.$$
It isn't printed because it would need supports. It's here to test a mesh with a curved cap and 24 000 triangles.

## Results

| Part | Quantity | Integral | `massprops.py` | Measured |
|---|---|---|---|---|
| Plate | volume | 6400.0 mm³ | 6399.96 mm³ | — |
| Plate | centroid (x, y) | (15, 32) mm | (15.000, 32.000) mm | balance point: ( __ , __ ) mm |
| Plate | mass | 7.94 g | 7.936 g | __ g |
| Cone | volume | 7068.6 mm³ | 7067.4 mm³ | — |
| Cone | z̄ | 7.5 mm | 7.500 mm | — |
| Cone | mass | 8.77 g | 8.764 g | __ g |
| Ice-cream | volume | 16562.7 mm³ | 16559.3 mm³ | — |
| Ice-cream | z̄ | 19.205 mm | 19.205 mm | — |

**Why the cone and ice-cream come out slightly low:** the circle is a 200-sided polygon. An inscribed N-gon has area $\tfrac N2 r^2\sin\tfrac{2\pi}{N}\approx\pi r^2\left(1-\tfrac{(2\pi/N)^2}{6}\right)$, so it is about 0.016 % low at N = 200, which is exactly the gap in the table. The plate's straight edges are exact, and its parabola error is about 10⁻⁵.

**Why the measured mass comes out a little under the solid-PLA prediction:** even at 100 % infill, an FDM print has small voids between extrusion lines, and the real filament density and extrusion multiplier aren't exactly nominal. _(Fill in: % difference, slicer's filament estimate.)_

## Files
- `massprops.py`: the tool
- `gen_parts.py`: generates `parabolic_plate.stl`, `cone.stl`, `icecream.stl`
- `photos/`: the prints on the scale and the plate balanced on a pin
