"""
    python cp_upper.py                             # file dialog for single file
    python cp_upper.py output/Mach_0_3/final.vtk   # single specific file
    python cp_upper.py --all output/               # all Mach_* subfolders
    python cp_upper.py --cx 20 --cy 20 --R 1       # custom cylinder params

Compressibility corrections (single-file mode only):
    python cp_upper.py file.vtk --pg               # Prandtl-Glauert
    python cp_upper.py file.vtk --kt               # Karman-Tsien
    python cp_upper.py file.vtk --laitone          # Laitone
    python cp_upper.py file.vtk --corrections all  # all three
    python cp_upper.py file.vtk --mach 0.3 --kt    # explicit Mach number

Other flags:
    --no-potential    hide the potential flow curve
"""

import sys
import argparse
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from pathlib import Path


def cp_prandtl_glauert(cp0, M):
    return cp0 / np.sqrt(1.0 - M**2)

def cp_karman_tsien(cp0, M):
    beta = np.sqrt(1.0 - M**2)
    return cp0 / (beta + M**2 / (1.0 + beta) * cp0 / 2.0)

def cp_laitone(cp0, M, gamma=1.4):
    beta  = np.sqrt(1.0 - M**2)
    denom = beta + M**2 / beta * (1.0 + (gamma - 1.0) / 2.0 * M**2) * cp0 / 2.0
    return cp0 / np.where(denom > 0, denom, np.nan)

def corrections_for_mach(M, theta_deg):
    cp0 = 1.0 - 4.0 * np.sin(np.radians(theta_deg))**2
    return {
        'PG':      cp_prandtl_glauert(cp0, M),
        'KT':      cp_karman_tsien(cp0, M),
        'Laitone': cp_laitone(cp0, M),
    }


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


def pick_file():
    try:
        import tkinter as tk
        from tkinter import filedialog
        root = tk.Tk(); root.withdraw()
        path = filedialog.askopenfilename(
            title="Select VTK file",
            filetypes=[("VTK files", "*.vtk"), ("All files", "*.*")],
        )
        root.destroy()
        return path or None
    except Exception:
        return input("Enter path to VTK file: ").strip() or None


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


def resolve_out(out_arg, default_name):
    p = Path(out_arg) if out_arg else Path("Pics") / default_name
    if out_arg and Path(out_arg).parent == Path('.'):
        p = Path("Pics") / Path(out_arg).name
    p.parent.mkdir(parents=True, exist_ok=True)
    return str(p)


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
    return [r[0] for r in records], [r[1] for r in records]


def plot_cp_single(thetas, cps, vtk_path, out_png=None,
                   show_pg=False, show_kt=False, show_laitone=False,
                   mach_override=None, show_potential=True):

    mach_str = f"{mach_override:g}" if mach_override is not None else mach_from_path(vtk_path)
    out_png  = resolve_out(out_png, f"Cp_M{mach_str.replace('.', '_')}.png")
    theta_th = np.linspace(0, 180, 400)
    cp_th    = 1.0 - 4.0 * np.sin(np.radians(theta_th))**2

    setup_style()
    fig, ax = plt.subplots(figsize=(9, 5.5))

    ax.plot(np.asarray(thetas), np.asarray(cps), 'o-', c='navy', lw=1.8, ms=5, mew=0, label='CFD')
    if show_potential:
        ax.plot(theta_th, cp_th, 'k--', lw=1.5, alpha=0.6, label=r'$C^{pot}_p$')

    if show_pg or show_kt or show_laitone:
        try:
            M    = float(mach_str)
            corr = corrections_for_mach(M, theta_th)
            if show_pg:
                ax.plot(theta_th, corr['PG'],      color='tab:orange', ls='--', lw=1.4, alpha=0.6, label=r'$C^{PG}_p$')
            if show_kt:
                ax.plot(theta_th, corr['KT'],      color='tab:green',  ls='--', lw=1.6, alpha=0.6, label=r'$C^{KT}_p$')
            if show_laitone:
                ax.plot(theta_th, corr['Laitone'], color='tab:red',    ls='--', lw=1.4, alpha=0.6, label=r'$C^{L}_p$')
        except ValueError:
            pass

    ax.set_xlabel(r'$\theta$, degrees')
    ax.set_ylabel(r'$C_p(\theta)$')
    ax.set_xlim(0, 180)
    ax.grid(True, alpha=0.3)
    ax.legend()
    plt.tight_layout()
    fig.savefig(out_png, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_png}")


def plot_cp_multi(datasets, out_png=None, show_potential=True):
    """Plot Cp for multiple Mach numbers. Corrections are NOT shown in this mode."""
    out_png  = resolve_out(out_png, "Cp_all.png")
    theta_th = np.linspace(0, 180, 400)
    cp_th    = 1.0 - 4.0 * np.sin(np.radians(theta_th))**2

    setup_style()
    fig, ax = plt.subplots(figsize=(10, 6))

    if show_potential:
        ax.plot(theta_th, cp_th, 'k--', lw=1.5, alpha=0.6,
                label=r'Potential flow: $1 - 4\sin^2\theta$')

    cmap = plt.get_cmap('tab10')
    for idx, (thetas, cps, mach_str) in enumerate(datasets):
        ax.plot(np.asarray(thetas), np.asarray(cps), 'o-', lw=1.8, ms=4, mew=0,
                color=cmap(idx % 10), label=rf'$M = {mach_str}$')

    ax.set_xlabel(r'$\theta$, degrees')
    ax.set_ylabel(r'$C_p(\theta)$')
    ax.set_xlim(0, 180)
    ax.grid(True, alpha=0.3)
    ax.legend()
    plt.tight_layout()
    fig.savefig(out_png, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_png}")


# ── CLI ───────────────────────────────────────────────────────────────────────

parser = argparse.ArgumentParser(
    formatter_class=argparse.RawDescriptionHelpFormatter,
    description=__doc__)

parser.add_argument('vtk', nargs='?')
parser.add_argument('--all', metavar='OUT_DIR', default=None)
parser.add_argument('--cx',  type=float, default=20.0)
parser.add_argument('--cy',  type=float, default=20.0)
parser.add_argument('--R',   type=float, default=1.0)
parser.add_argument('--out', type=str,   default=None)
parser.add_argument('--pg',          action='store_true')
parser.add_argument('--kt',          action='store_true')
parser.add_argument('--laitone',     action='store_true')
parser.add_argument('--corrections', metavar='LIST', default=None)
parser.add_argument('--mach',        type=float, default=None)
parser.add_argument('--no-potential', action='store_true', dest='no_potential')
args = parser.parse_args()

show_pg, show_kt, show_laitone = args.pg, args.kt, args.laitone
if args.corrections:
    tokens = [t.strip().lower() for t in args.corrections.split(',')]
    if 'all' in tokens:
        show_pg = show_kt = show_laitone = True
    else:
        if 'pg'      in tokens: show_pg      = True
        if 'kt'      in tokens: show_kt      = True
        if 'laitone' in tokens: show_laitone = True

if args.all is not None:
    vtk_files = collect_vtk_files(args.all)
    if not vtk_files:
        print(f"No Mach_* subfolders found in '{args.all}'")
        sys.exit(1)
    datasets = []
    for vtk_path in vtk_files:
        datasets.append((*compute_cp(str(vtk_path), args.cx, args.cy, args.R),
                         mach_from_path(str(vtk_path))))
    plot_cp_multi(datasets, args.out, show_potential=not args.no_potential)
    sys.exit(0)

vtk_path = args.vtk or pick_file()
if not vtk_path:
    print("No file selected.")
    sys.exit(1)

thetas, cps = compute_cp(vtk_path, args.cx, args.cy, args.R)
plot_cp_single(thetas, cps, vtk_path, args.out,
               show_pg=show_pg, show_kt=show_kt, show_laitone=show_laitone,
               mach_override=args.mach, show_potential=not args.no_potential)