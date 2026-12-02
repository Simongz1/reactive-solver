"""Phase map for a Richtmyer-Meshkov setup: sinusoidal RDX surface | air gap | flat RDX surface.

Flow is along +x. The left RDX slab fills 0 <= x <= x_s(y), with
    x_s(y) = x_mean + A cos(2 pi y / wavelength + phase)
The air gap follows, then a flat RDX slab from x_flat to Lx. The gap is measured from the mean
of the sinusoid (default) or from its crest (--gap-from crest), so with A = 60 nm and a 120 nm gap
from the mean, the crests come within 60 nm of the flat surface.

Map points are FV cell centers of an Nx x Ny grid (square cells of --dx nm); run the solver with
the Nx Ny Lx Ly the script prints. Coordinates in nm, densities in solver units (kg/m^3 * 1e-9).

Example (defaults: 120 nm wide, A = 60 nm, wavelength 120 nm, 120 nm gap, 1 nm cells):
  python3 density_maps/generate_rm.py --output density_maps/rm.csv
"""
import argparse
from pathlib import Path

import numpy as np

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--width", type=float, default=120.0, help="domain size across the flow (y), nm")
parser.add_argument("--amplitude", type=float, default=60.0, help="sinusoid amplitude, nm")
parser.add_argument("--wavelength", type=float, default=120.0, help="sinusoid period, nm")
parser.add_argument("--phase", type=float, default=0.0, help="sinusoid phase shift, degrees")
parser.add_argument("--gap", type=float, default=120.0, help="air gap, nm")
parser.add_argument("--gap-from", choices=("mean", "crest"), default="mean",
                    help="measure the gap from the sinusoid mean or from its crest")
parser.add_argument("--left-thickness", type=float, default=300.0,
                    help="left RDX slab thickness at the sinusoid mean, nm (must exceed the amplitude)")
parser.add_argument("--right-thickness", type=float, default=300.0, help="downstream flat RDX slab thickness, nm")
parser.add_argument("--dx", type=float, default=1.0, help="square cell size, nm")
parser.add_argument("--target-phase", choices=("rdx", "ps"), default="rdx",
                    help="material label of the downstream slab (rdx keeps it RDX)")
parser.add_argument("--rdx-density", type=float, default=1820e-9)
parser.add_argument("--ps-density", type=float, default=1020e-9)
parser.add_argument("--pore-density", type=float, default=1.2e-9)
parser.add_argument("--output", type=Path, default=Path(__file__).with_name("rm.csv"))
parser.add_argument("--no-plot", action="store_true")
args = parser.parse_args()

A, lam, dx = args.amplitude, args.wavelength, args.dx
if args.left_thickness <= A:
    parser.error("--left-thickness must exceed --amplitude so the troughs stay inside the domain")
x_mean = args.left_thickness
x_flat = x_mean + args.gap + (A if args.gap_from == "crest" else 0.0)
if x_flat <= x_mean + A:
    parser.error(f"the crests (x = {x_mean + A:g}) reach the flat surface (x = {x_flat:g}); increase --gap")
lx, ly = x_flat + args.right_thickness, args.width
nx, ny = round(lx / dx), round(ly / dx)
if abs(nx * dx - lx) > 1e-9 or abs(ny * dx - ly) > 1e-9:
    parser.error(f"--dx {dx:g} must divide Lx = {lx:g} and Ly = {ly:g}")
if A / dx < 10 or lam / dx < 20:
    print(f"warning: only {A / dx:.0f} cells per amplitude and {lam / dx:.0f} per wavelength")
periods = ly / lam
if abs(periods * 2 - round(periods * 2)) > 1e-9:
    print(f"warning: the width {ly:g} nm holds {periods:.3g} wavelengths; with reflecting or periodic y "
          f"boundaries use a width that is a multiple of {lam / 2:g} nm (walls) or {lam:g} nm (periodic)")

xc = (np.arange(nx) + 0.5) * dx
yc = (np.arange(ny) + 0.5) * dx
surface = x_mean + A * np.cos(2 * np.pi * yc / lam + np.radians(args.phase))  # per row
code = np.full((ny, nx), 1, dtype=np.int8)                                    # 0 rdx, 1 pore, 2 target
code[xc[None, :] <= surface[:, None]] = 0
code[:, xc >= x_flat] = 0 if args.target_phase == "rdx" else 2

names = ("rdx", "pore", args.target_phase)
rho = (args.rdx_density, args.pore_density, args.rdx_density if args.target_phase == "rdx" else args.ps_density)
x_text = [f"{v:.12g}," for v in xc]
with args.output.open("w", newline="") as stream:
    stream.write("x,y,rho,phase\n")
    for j in range(ny):
        tails = [f"{yc[j]:.12g},{rho[k]:.12g},{names[k]}\n" for k in range(3)]
        stream.write("".join(x_text[i] + tails[code[j, i]] for i in range(nx)))

air = int((code == 1).sum())
print(f"{args.output}: {nx} x {ny} cells of {dx:g} nm on {lx:g} x {ly:g} nm")
print(f"  sinusoid x = {x_mean:g} + {A:g} cos(2 pi y / {lam:g}), flat surface at x = {x_flat:g}, "
      f"gap {x_flat - x_mean:g} nm from the mean, {x_flat - x_mean - A:g} nm from the crests")
print(f"  air cells {air} ({air / code.size:.1%}), {periods:.3g} wavelengths across")
print(f"Run the solver with Nx Ny Lx Ly = {nx} {ny} {lx:g} {ly:g} and --density-map {args.output}")

if not args.no_plot:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 8 * ly / lx + 1.2), constrained_layout=True)
    density = np.array(rho)[code] * 1e9
    im = ax.imshow(density, origin="lower", extent=(0, lx, 0, ly), cmap="viridis", interpolation="nearest")
    ax.plot(surface, yc, "w--", lw=0.8)
    ax.axvline(x_flat, color="w", ls="--", lw=0.8)
    ax.set_xlabel("x (nm)")
    ax.set_ylabel("y (nm)")
    ax.set_title(f"A = {A:g} nm, wavelength {lam:g} nm, gap {x_flat - x_mean:g} nm, {dx:g} nm cells")
    fig.colorbar(im, ax=ax, label="density (kg/m$^3$)", shrink=0.8)
    png = args.output.with_suffix(".png")
    fig.savefig(png, dpi=200)
    print(f"{png}: preview")
