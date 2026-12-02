"""Phase map of RDX with many random circular air pores at a target porosity.

The map points are the FV cell centers of an Nx x Ny grid on Lx x Ly (nm), so use the same
Nx Ny Lx Ly when running the solver. Pores get a random diameter in [d_min, d_max] and are placed
by random sequential addition: no overlaps, at least --gap nm of RDX between pores and from the
domain edges, until the pore-cell fraction reaches --porosity.

Example (100 x 50 um, 10 nm cells, ~120 nm pores, 5 % porosity; 50 M cells, ~1.6 GB):
  python3 density_maps/generate_porous.py --nx 10000 --ny 5000 --lx 100000 --ly 50000 \\
      --diameter 100 140 --porosity 0.05 --output density_maps/porous_100x50um.csv

Writes <output> (x,y,rho,phase), <output stem>_pores.csv (cx,cy,r) and <output stem>.png.
"""
import argparse
import math
import time
from pathlib import Path

import numpy as np

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--nx", type=int, required=True)
parser.add_argument("--ny", type=int, required=True)
parser.add_argument("--lx", type=float, required=True, help="domain width in nm")
parser.add_argument("--ly", type=float, required=True, help="domain height in nm")
parser.add_argument("--diameter", type=float, nargs="+", default=[100.0, 140.0],
                    help="pore diameter in nm: one value, or min max (uniform)")
parser.add_argument("--porosity", type=float, default=0.05, help="target pore area fraction")
parser.add_argument("--gap", type=float, default=20.0, help="minimum RDX between pores and to the edges, nm")
parser.add_argument("--margin", type=float, nargs=4, default=[0, 0, 0, 0], metavar=("LEFT", "RIGHT", "BOTTOM", "TOP"),
                    help="pore-free bands at the left, right, bottom and top edges, nm")
parser.add_argument("--seed", type=int, default=0)
parser.add_argument("--rdx-density", type=float, default=1820e-9, help="solver units (kg/m^3 * 1e-9)")
parser.add_argument("--pore-density", type=float, default=1.2e-9, help="solver units (kg/m^3 * 1e-9)")
parser.add_argument("--output", type=Path, default=Path(__file__).with_name("porous.csv"))
parser.add_argument("--no-plot", action="store_true")
args = parser.parse_args()

dx, dy = args.lx / args.nx, args.ly / args.ny
d_lo, d_hi = (args.diameter[0], args.diameter[0]) if len(args.diameter) == 1 else args.diameter[:2]
if min(d_lo, d_hi) / max(dx, dy) < 6:
    print(f"warning: pores of {d_lo:g}-{d_hi:g} nm span fewer than 6 cells of {max(dx, dy):g} nm")
left, right, bottom, top = args.margin
x0, x1 = left + args.gap, args.lx - right - args.gap
y0, y1 = bottom + args.gap, args.ly - top - args.gap
region = (x1 - x0) * (y1 - y0)
if region <= 0:
    parser.error("the margins and gap leave no room for pores")

# ---------------------------------------------------------------- place pores (random sequential addition)
rng = np.random.default_rng(args.seed)
phase = np.zeros((args.ny, args.nx), dtype=bool)  # True = pore, indexed [j, i]
xc = (np.arange(args.nx) + 0.5) * dx
yc = (np.arange(args.ny) + 0.5) * dy
bin_size = d_hi + args.gap                         # neighbours are in the 3 x 3 surrounding bins
bins = {}
pores, pore_cells, target = [], 0, args.porosity * args.nx * args.ny
attempts, max_attempts, start = 0, 0, time.time()
batch = 4096
while pore_cells < target:
    r = 0.5 * rng.uniform(d_lo, d_hi, batch)
    cx = rng.uniform(x0, x1, batch)
    cy = rng.uniform(y0, y1, batch)
    placed_any = False
    for k in range(batch):
        attempts += 1
        rk, xk, yk = r[k], cx[k], cy[k]
        if xk - rk < x0 or xk + rk > x1 or yk - rk < y0 or yk + rk > y1:
            continue
        bi, bj = int(xk // bin_size), int(yk // bin_size)
        clear = True
        for a in (bi - 1, bi, bi + 1):
            for b in (bj - 1, bj, bj + 1):
                for (px, py, pr) in bins.get((a, b), ()):
                    if (xk - px) ** 2 + (yk - py) ** 2 < (rk + pr + args.gap) ** 2:
                        clear = False
                        break
                if not clear:
                    break
            if not clear:
                break
        if not clear:
            continue
        # rasterise: cell centers inside the circle
        i0, i1 = max(0, int((xk - rk) / dx)), min(args.nx, int((xk + rk) / dx) + 2)
        j0, j1 = max(0, int((yk - rk) / dy)), min(args.ny, int((yk + rk) / dy) + 2)
        inside = (xc[None, i0:i1] - xk) ** 2 + (yc[j0:j1, None] - yk) ** 2 <= rk * rk
        new = int(inside.sum())
        if new == 0:
            continue
        phase[j0:j1, i0:i1] |= inside
        pore_cells += new
        bins.setdefault((bi, bj), []).append((xk, yk, rk))
        pores.append((xk, yk, rk))
        placed_any = True
        if pore_cells >= target:
            break
    max_attempts = max_attempts + 1 if not placed_any else 0
    if max_attempts > 50:
        print(f"stopped: no room for more pores at porosity {pore_cells / phase.size:.4f} "
              f"(try a smaller --gap or --porosity)")
        break
porosity = pore_cells / phase.size
print(f"{len(pores)} pores, porosity {porosity:.4%} (target {args.porosity:.2%}), "
      f"{attempts} attempts, {time.time() - start:.1f} s")

# ---------------------------------------------------------------- write the map (rows: y outer, x inner)
start = time.time()
x_text = [f"{v:.12g}," for v in xc]
tail = {False: f",{args.rdx_density:.12g},rdx\n", True: f",{args.pore_density:.12g},pore\n"}
with args.output.open("w", newline="") as stream:
    stream.write("x,y,rho,phase\n")
    for j in range(args.ny):
        y_text = f"{yc[j]:.12g}"
        rdx_line = y_text + tail[False]
        pore_line = y_text + tail[True]
        row = phase[j]
        stream.write("".join(x_text[i] + (pore_line if row[i] else rdx_line) for i in range(args.nx)))
        if (j + 1) % max(1, args.ny // 10) == 0:
            print(f"  wrote {j + 1}/{args.ny} rows ({time.time() - start:.0f} s)", flush=True)
size_gb = args.output.stat().st_size / 1e9
print(f"{args.output}: {args.nx} x {args.ny} cells of {dx:g} x {dy:g} nm on {args.lx:g} x {args.ly:g} nm, "
      f"{pore_cells} pore cells, {size_gb:.2f} GB")

pores_path = args.output.with_name(args.output.stem + "_pores.csv")
np.savetxt(pores_path, np.array(pores).reshape(-1, 3), delimiter=",", header="cx_nm,cy_nm,r_nm", comments="",
           fmt="%.6g")
print(f"{pores_path}: pore centers and radii")
print(f"Run the solver with Nx Ny Lx Ly = {args.nx} {args.ny} {args.lx:g} {args.ly:g} "
      f"and --density-map {args.output}")

# ---------------------------------------------------------------- preview: whole domain + a zoom
if not args.no_plot:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    step = max(1, max(args.nx, args.ny) // 2000)  # whole-domain view: block-average to <= 2000 px
    ny_c, nx_c = args.ny // step, args.nx // step
    coarse = phase[:ny_c * step, :nx_c * step].reshape(ny_c, step, nx_c, step).mean(axis=(1, 3))
    zoom_w = min(args.lx, 40 * d_hi)
    zoom_h = min(args.ly, zoom_w * args.ly / args.lx if args.ly < args.lx else zoom_w)
    zi, zj = int(zoom_w / dx), int(zoom_h / dy)
    ci, cj = args.nx // 2 - zi // 2, args.ny // 2 - zj // 2

    fig, (a0, a1) = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True,
                                 gridspec_kw={"width_ratios": [args.lx / args.ly, zoom_w / zoom_h]})
    im = a0.imshow(coarse, origin="lower", extent=(0, args.lx / 1000, 0, args.ly / 1000), cmap="Greys",
                   vmin=0, vmax=max(0.2, 2 * porosity), interpolation="nearest")
    a0.add_patch(plt.Rectangle((ci * dx / 1000, cj * dy / 1000), zoom_w / 1000, zoom_h / 1000, fill=False,
                               ec="tab:red", lw=1.2))
    a0.set_title(f"pore fraction ({step * dx:g} nm blocks): {len(pores)} pores, porosity {porosity:.2%}")
    a0.set_xlabel("x (um)")
    a0.set_ylabel("y (um)")
    fig.colorbar(im, ax=a0, shrink=0.8)
    a1.imshow(np.where(phase[cj:cj + zj, ci:ci + zi], args.pore_density, args.rdx_density) * 1e9, origin="lower",
              extent=(ci * dx, (ci + zi) * dx, cj * dy, (cj + zj) * dy), cmap="viridis", interpolation="nearest")
    a1.set_title(f"zoom: density (kg/m$^3$), {dx:g} nm cells")
    a1.set_xlabel("x (nm)")
    a1.set_ylabel("y (nm)")
    png = args.output.with_suffix(".png")
    fig.savefig(png, dpi=200)
    print(f"{png}: preview")
