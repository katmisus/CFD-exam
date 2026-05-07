"""
    python Cd_comp.py flow.vtk
    python cylinder_cd.py flow.vtk --cx 20 --cy 20 --R 1
    python cylinder_cd.py flow.vtk --mach 0.5 --label "M=0.5 fine mesh"
    python cylinder_cd.py --all output/   # scan Mach_* subfolders
"""

import sys
import argparse
import re
import numpy as np
from pathlib import Path
from datetime import datetime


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


def mach_from_path(vtk_path):
    folder = Path(vtk_path).parent.name
    m = re.search(r'[Mm]ach[_\-](\d+)[_\-](\d+)', folder)
    if m:
        try:
            return f"{float(f'{m.group(1)}.{m.group(2)}'):g}"
        except ValueError:
            return f"{m.group(1)}.{m.group(2)}"
    m = re.search(r'[Mm]ach[_\-](\d+)$', folder)
    return m.group(1) if m else folder


def collect_vtk_files(out_dir):
    def sort_key(folder):
        try:
            return float(mach_from_path(str(folder / "x.vtk")))
        except (ValueError, TypeError):
            return 0.0

    folders = sorted(
        (p for p in Path(out_dir).iterdir()
         if p.is_dir() and re.match(r'[Mm]ach[_\-]', p.name)),
        key=sort_key,
    )
    vtk_files = []
    for folder in folders:
        candidate = folder / "final.vtk"
        if candidate.exists():
            vtk_files.append(candidate)
        else:
            candidates = sorted(folder.glob("*.vtk"))
            if candidates:
                vtk_files.append(candidates[-1])
    return vtk_files


def compute_cd(path, cx, cy, R):
    """
    Compute drag coefficient by integrating pressure over the cylinder surface.

        Cd = -1/R * integral( Cp * cos(theta) * ds )

    where ds is the arc length element along the cylinder boundary.
    For a circle of radius R: ds = R * d(theta), so:

        Cd = - integral( Cp(theta) * cos(theta) * d(theta) )   [0..2*pi]

    Integration is done numerically using the trapezoidal rule over
    all cylinder-surface cells found in the mesh.
    """
    pts, cells, pressures, densities, velocities = parse_vtk(path)

    dists  = np.sqrt((pts[:, 0] - cx)**2 + (pts[:, 1] - cy)**2)
    on_cyl = set(np.where(np.abs(dists - R) < R * 0.02)[0])

    centroids = np.array([pts[c].mean(axis=0) for c in cells])
    dists_c   = np.sqrt((centroids[:, 0] - cx)**2 + (centroids[:, 1] - cy)**2)
    far_mask  = dists_c > 5 * R

    p_inf   = float(np.median(pressures[far_mask]))
    rho_inf = float(np.median(densities[far_mask]))
    u_inf   = float(np.median(np.linalg.norm(velocities, axis=1)[far_mask]))
    q_inf   = 0.5 * rho_inf * u_inf**2
    M_inf   = u_inf / np.sqrt(1.4 * p_inf / rho_inf)

    records = []
    for ci, cell in enumerate(cells):
        edge_nodes = [n for n in cell if n in on_cyl]
        if len(edge_nodes) < 2:
            continue
        mid   = pts[edge_nodes].mean(axis=0)
        theta = np.arctan2(mid[1] - cy, mid[0] - cx)
        cp    = (pressures[ci] - p_inf) / q_inf
        ds    = float(np.linalg.norm(pts[edge_nodes[0]] - pts[edge_nodes[1]]))
        records.append((theta, cp, ds))

    if not records:
        raise ValueError(f"No cylinder surface cells found at cx={cx}, cy={cy}, R={R}.")

    records.sort()
    cd = -sum(cp * np.cos(t) * ds for t, cp, ds in records) / R
    cl =  sum(cp * np.sin(t) * ds for t, cp, ds in records) / R

    return cd, cl, M_inf


def append_result(out_file, vtk_path, mach_str, cd, cl, M_inf, label):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    is_new    = not out_file.exists()

    with open(out_file, 'a', encoding='utf-8') as f:
        if is_new:
            f.write("# Cylinder drag coefficient results\n")
            f.write(f"# {'Timestamp':<20}  {'M_folder':>10}  {'M_computed':>12}"
                    f"  {'Cd':>12}  {'Cl':>12}  Label / File\n")
            f.write("#" + "-" * 90 + "\n")
        f.write(f"  {timestamp:<20}  {mach_str:>10}  {M_inf:>12.6f}"
                f"  {cd:>12.6f}  {cl:>12.6f}  {label or Path(vtk_path).name}\n")

    print(f"-> appended to {out_file}")


# ── CLI ───────────────────────────────────────────────────────────────────────

parser = argparse.ArgumentParser(description=__doc__,
    formatter_class=argparse.RawDescriptionHelpFormatter)

parser.add_argument('vtk', nargs='?')
parser.add_argument('--all', metavar='OUT_DIR', default=None)
parser.add_argument('--cx',    type=float, default=20.0)
parser.add_argument('--cy',    type=float, default=20.0)
parser.add_argument('--R',     type=float, default=1.0)
parser.add_argument('--mach',  type=float, default=None)
parser.add_argument('--label', type=str,   default=None)
parser.add_argument('--out',   type=str,   default='Cd.txt')
args = parser.parse_args()

out_file = Path(args.out)

if args.all is not None:
    vtk_files = collect_vtk_files(args.all)
    if not vtk_files:
        print(f"No Mach_* subfolders found in '{args.all}'")
        sys.exit(1)
    for vtk_path in vtk_files:
        mach_str = f"{args.mach:g}" if args.mach else mach_from_path(str(vtk_path))
        try:
            cd, cl, M_inf = compute_cd(str(vtk_path), args.cx, args.cy, args.R)
            append_result(out_file, str(vtk_path), mach_str, cd / 2, cl, M_inf, args.label or "")
        except Exception as e:
            print(f"  ERROR: {e}")
    sys.exit(0)

if args.vtk is None:
    parser.print_help()
    sys.exit(1)

mach_str = f"{args.mach:g}" if args.mach else mach_from_path(args.vtk)
cd, cl, M_inf = compute_cd(args.vtk, args.cx, args.cy, args.R)
append_result(out_file, args.vtk, mach_str, cd / 2, cl, M_inf, args.label or "")