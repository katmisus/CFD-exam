"""Plot Cd (and optionally Cl) vs Mach number from Cd.txt"""

import argparse
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from pathlib import Path


def parse_cd_file(path):
    records = []
    with open(path, encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            try:
                records.append((float(parts[3]), float(parts[4]), float(parts[5])))
            except (IndexError, ValueError):
                continue
    return np.array(records)


def setup_style():
    plt.style.use("seaborn-v0_8-notebook")
    mpl.rcParams.update({
        'font.family': 'serif',
        'mathtext.fontset': 'cm',
        'font.size': 14,
        'axes.labelsize': 14,
        'legend.fontsize': 11,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'axes.linewidth': 1.8,
        'lines.linewidth': 1.6,
        'xtick.major.size': 5, 'xtick.major.width': 1,
        'ytick.major.size': 5, 'ytick.major.width': 1,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True,
        'savefig.dpi': 300, 'savefig.bbox': 'tight',
    })


parser = argparse.ArgumentParser()
parser.add_argument('--input', default='Cd.txt')
parser.add_argument('--out', default=None)
parser.add_argument('--cl', action='store_true')
args = parser.parse_args()

data = parse_cd_file(args.input)
if not len(data):
    print(f"No data in '{args.input}'")
    raise SystemExit

data = data[data[:, 0].argsort()]
M, Cd, Cl = data[:, 0], data[:, 1], data[:, 2]

out_png = args.out or 'Pics/Cd.png'
Path(out_png).parent.mkdir(parents=True, exist_ok=True)

setup_style()

if args.cl:
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
else:
    fig, ax1 = plt.subplots(figsize=(8, 5))

ax1.plot(M, Cd, 'o-', color='navy', ms=6, lw=1.8, mew=0)
ax1.set_ylabel(r'$C_d$')
ax1.grid(True, alpha=0.3)

if args.cl:
    ax2.plot(M, Cl, 's-', color='tab:orange', ms=6, lw=1.8, mew=0)
    ax2.axhline(0, color='k', lw=0.8, ls='--', alpha=0.4)
    ax2.set_xlabel(r'$M_\infty$')
    ax2.set_ylabel(r'$C_l$')
    ax2.grid(True, alpha=0.3)
else:
    ax1.set_xlabel(r'$M_\infty$')

plt.tight_layout()
fig.savefig(out_png, dpi=150, bbox_inches='tight')
plt.close()
print(f"Saved {out_png}")
