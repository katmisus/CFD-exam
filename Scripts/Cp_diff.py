"""
    # Auto mode: scan Geom_test/ for large/medium/small and compare pairs
    python cp_diff.py

    # Explicit mode: compare two specific files
    python cp_diff.py path/to/file1.vtk path/to/file2.vtk

    # Custom cylinder params
    python cp_diff.py --cx 10 --cy 10 --R 1
"""

import sys
import argparse
import numpy as np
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

    records = []
    for ci, cell in enumerate(cells):
        edge_nodes = [n for n in cell if n in on_cyl]
        if len(edge_nodes) < 2:
            continue
        mid       = pts[edge_nodes].mean(axis=0)
        theta_std = np.degrees(np.pi - np.arctan2(mid[1] - cy, mid[0] - cx)) % 360
        if 0 <= theta_std <= 180:
            records.append((theta_std, (pressures[ci] - p_inf) / q_inf))

    records.sort()
    return np.array([r[0] for r in records]), np.array([r[1] for r in records])


def compare(path_a, path_b, cx_a, cy_a, R_a, cx_b, cy_b, R_b, label_a, label_b):
    th_a, cp_a = compute_cp(str(path_a), cx_a, cy_a, R_a)
    th_b, cp_b = compute_cp(str(path_b), cx_b, cy_b, R_b)

    theta_common = np.linspace(max(th_a.min(), th_b.min()),
                               min(th_a.max(), th_b.max()), 500)
    diff    = np.abs(np.interp(theta_common, th_a, cp_a) -
                     np.interp(theta_common, th_b, cp_b))
    idx_max = int(diff.argmax())

    return {
        'label_a':   label_a,    'label_b':   label_b,
        'path_a':    str(path_a), 'path_b':   str(path_b),
        'geom_a':    (cx_a, cy_a, R_a),
        'geom_b':    (cx_b, cy_b, R_b),
        'max_diff':  float(diff.max()),
        'mean_diff': float(diff.mean()),
        'theta_max': float(theta_common[idx_max]),
        'cp_a_at':   float(np.interp(theta_common, th_a, cp_a)[idx_max]),
        'cp_b_at':   float(np.interp(theta_common, th_b, cp_b)[idx_max]),
        'n_pts_a':   len(th_a), 'n_pts_b': len(th_b),
    }


def write_report(results, out_path):
    lines = ["=" * 60, "  Cp(theta) domain sensitivity report", "=" * 60]

    for r in results:
        cx_a, cy_a, R_a = r['geom_a']
        cx_b, cy_b, R_b = r['geom_b']
        verdict = ("OK  (< 0.09)"     if r['max_diff'] < 0.09 else
                   "WARN (0.09-0.15)" if r['max_diff'] < 0.15 else
                   "FAIL (>= 0.15)")
        lines += [
            "",
            f"  Comparison: {r['label_a']}  vs  {r['label_b']}",
            f"  File A : {r['path_a']}  ({r['n_pts_a']} pts)",
            f"           cx={cx_a:.4f}  cy={cy_a:.4f}  R={R_a:.4f}",
            f"  File B : {r['path_b']}  ({r['n_pts_b']} pts)",
            f"           cx={cx_b:.4f}  cy={cy_b:.4f}  R={R_b:.4f}",
            "",
            f"  Max |Cp_A - Cp_B|  = {r['max_diff']:.6f}  at theta = {r['theta_max']:.1f} deg",
            f"    Cp_A = {r['cp_a_at']:.6f}",
            f"    Cp_B = {r['cp_b_at']:.6f}",
            f"  Mean |Cp_A - Cp_B| = {r['mean_diff']:.6f}",
            f"  Verdict: {verdict}",
            "-" * 60,
        ]

    with open(out_path, 'a', encoding='utf-8') as f:
        f.write("\n".join(lines) + "\n")
    print(f"report -> {out_path}")


# ── CLI ───────────────────────────────────────────────────────────────────────

parser = argparse.ArgumentParser()
parser.add_argument('files', nargs='*')
parser.add_argument('--dir', default='Geom_test')
parser.add_argument('--cx',  type=float, default=20.0)
parser.add_argument('--cy',  type=float, default=20.0)
parser.add_argument('--R',   type=float, default=1.0)
parser.add_argument('--cx-a', type=float, default=None, dest='cx_a')
parser.add_argument('--cy-a', type=float, default=None, dest='cy_a')
parser.add_argument('--R-a',  type=float, default=None, dest='R_a')
parser.add_argument('--cx-b', type=float, default=None, dest='cx_b')
parser.add_argument('--cy-b', type=float, default=None, dest='cy_b')
parser.add_argument('--R-b',  type=float, default=None, dest='R_b')
parser.add_argument('--out', default='difference.txt')
args = parser.parse_args()

def geom(cx_ov, cy_ov, R_ov):
    return (cx_ov if cx_ov is not None else args.cx,
            cy_ov if cy_ov is not None else args.cy,
            R_ov  if R_ov  is not None else args.R)

cx_a, cy_a, R_a = geom(args.cx_a, args.cy_a, args.R_a)
cx_b, cy_b, R_b = geom(args.cx_b, args.cy_b, args.R_b)
results = []

if args.files:
    if len(args.files) != 2:
        print("provide exactly 2 VTK files")
        sys.exit(1)
    pa, pb = Path(args.files[0]), Path(args.files[1])
    results.append(compare(pa, pb, cx_a, cy_a, R_a, cx_b, cy_b, R_b, pa.stem, pb.stem))

else:
    base = Path(args.dir)
    if not base.is_dir():
        print(f"directory '{base}' not found")
        sys.exit(1)

    def find(name):
        for pat in [f'*{name}*.vtk', f'*{name.capitalize()}*.vtk', f'*{name.upper()}*.vtk']:
            hits = list(base.glob(pat))
            if hits:
                return hits[0]
        return None

    large, medium, small = find('large'), find('medium'), find('small')
    missing = [n for n, f in [('large', large), ('medium', medium), ('small', small)] if f is None]
    if missing:
        print(f"could not find: {missing} in '{base}'")
        sys.exit(1)

    results.append(compare(large,  medium, cx_a, cy_a, R_a, cx_b, cy_b, R_b, 'large',  'medium'))
    results.append(compare(medium, small,  cx_a, cy_a, R_a, cx_b, cy_b, R_b, 'medium', 'small'))

write_report(results, Path(args.out))

for r in results:
    print(f"  {r['label_a']} vs {r['label_b']}: max={r['max_diff']:.6f} at theta={r['theta_max']:.1f} deg")