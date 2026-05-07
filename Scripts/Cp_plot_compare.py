"""
    python cp_compare.py large.vtk medium.vtk small.vtk
    python cp_compare.py large.vtk medium.vtk small.vtk --out my_plot.png

    # Per-file cylinder params (cx cy R), same order as files:
    python cp_compare.py large.vtk medium.vtk small.vtk \
        --geom 25 20 1   \   # large.vtk:  cx=25, cy=20, R=1
               20 20 1   \   # medium.vtk: cx=20, cy=20, R=1
               10 10 1       # small.vtk:  cx=10, cy=10, R=1

    # If --geom is not given, defaults cx=20, cy=20, R=1 for all files
    python cp_compare.py large.vtk medium.vtk small.vtk --cx 20 --cy 20 --R 1
"""

import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from pathlib import Path


def parse_vtk(path):
    with open(path) as f:
        lines = f.read().split('\n')

    n_pts = int(next(l for l in lines if l.startswith('POINTS')).split()[1])
    pts, i = [], next(idx for idx, l in enumerate(lines) if l.startswith('POINTS')) + 1
    while len(pts) < n_pts:
        v = lines[i].split()
        if v:
            pts.append([float(x) for x in v])
        i += 1
    pts = np.array(pts)

    cells_start = next(idx for idx, l in enumerate(lines) if l.startswith('CELLS '))
    n_cells = int(lines[cells_start].split()[1])
    cells, i = [], cells_start + 1
    while len(cells) < n_cells:
        v = lines[i].split()
        if v:
            cells.append(list(map(int, v[1:])))
        i += 1

    def read_scalar(name):
        idx = next(i for i, l in enumerate(lines) if l.startswith(f'SCALARS {name}'))
        vals, i2 = [], idx + 2
        while len(vals) < n_cells:
            v = lines[i2].split()
            if v:
                vals.extend(float(x) for x in v)
            i2 += 1
        return np.array(vals[:n_cells])

    def read_vector(name):
        idx = next(i for i, l in enumerate(lines) if l.startswith(f'VECTORS {name}'))
        vals, i2 = [], idx + 1
        while len(vals) < n_cells:
            v = lines[i2].split()
            if v:
                vals.append([float(x) for x in v])
            i2 += 1
        return np.array(vals[:n_cells])

    return pts, cells, read_scalar('pressure'), read_scalar('density'), read_vector('velocity')


def compute_cp(path, cx, cy, R):
    pts, cells, pressures, densities, velocities = parse_vtk(path)

    dists  = np.sqrt((pts[:, 0] - cx)**2 + (pts[:, 1] - cy)**2)
    on_cyl = set(np.where(np.abs(dists - R) < R * 0.02)[0])

    far     = [ci for ci, cell in enumerate(cells) if all(dists[n] > 5 * R for n in cell)]
    p_inf   = float(np.median(pressures[far]))
    rho_inf = float(np.median(densities[far]))
    u_inf   = float(np.median(np.linalg.norm(velocities[far], axis=1)))
    q_inf   = 0.5 * rho_inf * u_inf**2

    print(f"  p_inf={p_inf:.5f}  rho_inf={rho_inf:.5f}  u_inf={u_inf:.5f}  q_inf={q_inf:.6f}")

    records = []
    for ci, cell in enumerate(cells):
        edge_nodes = [n for n in cell if n in on_cyl]
        if len(edge_nodes) < 2:
            continue
        mid       = pts[edge_nodes].mean(axis=0)
        theta_raw = np.arctan2(mid[1] - cy, mid[0] - cx)
        theta_std = np.degrees(np.pi - theta_raw) % 360
        if 0 <= theta_std <= 180:
            records.append((theta_std, (pressures[ci] - p_inf) / q_inf))

    records.sort()
    return np.array([r[0] for r in records]), np.array([r[1] for r in records])


def setup_style():
    plt.style.use("seaborn-v0_8-notebook")
    mpl.rcParams.update({
        'font.family': 'serif',
        'mathtext.fontset': 'cm',
        'font.size': 16,
        'axes.labelsize': 16,
        'legend.fontsize': 12,
        'xtick.labelsize': 14,
        'ytick.labelsize': 14,
        'axes.linewidth': 2.0,
        'lines.linewidth': 1.5,
        'xtick.major.size': 6, 'xtick.major.width': 1,
        'ytick.major.size': 6, 'ytick.major.width': 1,
        'xtick.minor.size': 3, 'xtick.minor.width': 1,
        'ytick.minor.size': 3, 'ytick.minor.width': 1,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True,
        'savefig.dpi': 300, 'savefig.bbox': 'tight',
    })


parser = argparse.ArgumentParser(
    formatter_class=argparse.RawDescriptionHelpFormatter,
    description=__doc__)

parser.add_argument('files', nargs='+')
parser.add_argument('--cx', type=float, default=20.0)
parser.add_argument('--cy', type=float, default=20.0)
parser.add_argument('--R',  type=float, default=1.0)
parser.add_argument('--geom', type=float, nargs='+', default=None, metavar='VAL')
parser.add_argument('--out', type=str, default=None)
parser.add_argument('--no-potential', action='store_true', dest='no_potential')
args = parser.parse_args()

n = len(args.files)
if args.geom is not None:
    if len(args.geom) != 3 * n:
        print(f"Error: --geom expects {3*n} values for {n} files, got {len(args.geom)}.")
        sys.exit(1)
    geoms = [(args.geom[3*i], args.geom[3*i+1], args.geom[3*i+2]) for i in range(n)]
else:
    geoms = [(args.cx, args.cy, args.R)] * n

datasets = []
for path, (cx, cy, R) in zip(args.files, geoms):
    label = Path(path).stem
    print(f"\n[{label}]  {path}  (cx={cx}, cy={cy}, R={R})")
    thetas, cps = compute_cp(path, cx, cy, R)
    datasets.append((thetas, cps, label))

setup_style()
fig, ax = plt.subplots(figsize=(10, 6))

if not args.no_potential:
    theta_th = np.linspace(0, 180, 400)
    cp_th    = 1.0 - 4.0 * np.sin(np.radians(theta_th))**2
    # ax.plot(theta_th, cp_th, 'k--', lw=1.5, alpha=0.6,
    #         label=r'Potential flow: $1 - 4\sin^2\theta$')

cmap = plt.get_cmap('tab10')
for idx, (thetas, cps, label) in enumerate(datasets):
    ax.plot(thetas, cps, 'o-', ms=4, lw=1.8, mew=0, color=cmap(idx % 10), label=label)

ax.set_xlabel(r'$\theta$, degrees')
ax.set_ylabel(r'$C_p(\theta)$')
ax.set_xlim(0, 180)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=14)
plt.tight_layout()

out_path = Path(args.out) if args.out else Path('Pics/cp_compare.png')
out_path.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out_path, dpi=150, bbox_inches='tight')
plt.close()
print(f"\nSaved {out_path}")