"""
Compute theoretical stagnation Cp(theta=0) for a cylinder
at different Mach numbers.
For M <= 1: isentropic stagnation (Anderson, Ch. 3)
For M > 1:  Rayleigh Pitot formula -- stagnation behind normal shock (Anderson, Ch. 4)
Usage:
    python cp_theory.py                        # default M list
    python cp_theory.py --mach 0.3 0.5 0.8    # custom Mach numbers
    python cp_theory.py --out theory.txt       # save to file
"""
import argparse
import numpy as np
from pathlib import Path


def cp_stag_isentropic(M, gamma=1.4):
    """
    Stagnation Cp for subsonic flow (M <= 1).
    Isentropic deceleration, no shock.
    Anderson (2003), eq. 3.30.
    """
    return (2 / (gamma * M**2)) * ((1 + (gamma - 1) / 2 * M**2)**(gamma / (gamma - 1)) - 1)


def cp_stag_rayleigh(M, gamma=1.4):
    """
    Stagnation Cp for supersonic flow (M > 1).
    Deceleration through a normal shock (Rayleigh Pitot formula).
    Anderson (2003), eq. 4.79.
    """
    p02_p1 = (
        ((gamma + 1) / 2 * M**2) ** (gamma / (gamma - 1)) *
        ((2 * gamma * M**2 / (gamma + 1) - (gamma - 1) / (gamma + 1)) ** (-1 / (gamma - 1)))
    )
    return (2 / (gamma * M**2)) * (p02_p1 - 1)


def cp_stag(M, gamma=1.4):
    """Choose correct formula based on Mach number."""
    return cp_stag_isentropic(M, gamma) if M <= 1.0 else cp_stag_rayleigh(M, gamma)


def cp_sonic(M, gamma=1.4):
    """
    Minimum Cp at which local flow reaches M_local = 1 (sonic condition).
    Physical lower bound for Cp in isentropic flow.
    """
    return (2 / (gamma * M**2)) * ((2 / (gamma + 1))**(gamma / (gamma - 1)) - 1)


parser = argparse.ArgumentParser(description=__doc__,
    formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--mach', nargs='+', type=float,
                    default=[0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0])
parser.add_argument('--gamma', type=float, default=1.4)
parser.add_argument('--out',   type=str,   default=None)
args = parser.parse_args()

gamma = args.gamma
machs = sorted(args.mach)

header = (f"{'M':>6}  {'Cp_stag (theory)':>18}  "
          f"{'Cp_sonic (floor)':>18}  {'Formula':>20}")
lines = [
    "Theoretical stagnation Cp for cylinder",
    f"gamma = {gamma}",
    "",
    "References:",
    "  Subsonic:    Anderson (2003) Modern Compressible Flow, eq. 3.30",
    "  Supersonic:  Anderson (2003) Modern Compressible Flow, eq. 4.79 (Rayleigh Pitot)",
    "",
    header,
    "-" * len(header),
]
print("\n".join(lines))

data_lines = []
for M in machs:
    formula = "isentropic" if M <= 1.0 else "Rayleigh (normal shock)"
    line = f"{M:>6.3f}  {cp_stag(M, gamma):>18.6f}  {cp_sonic(M, gamma):>18.6f}  {formula:>20}"
    print(line)
    data_lines.append(line)

if args.out:
    out_path = Path(args.out)
    with open(out_path, 'w', encoding='utf-8') as f:
        f.write("\n".join(lines) + "\n")
        f.write("\n".join(data_lines) + "\n")
    print(f"\nSaved to {out_path}")