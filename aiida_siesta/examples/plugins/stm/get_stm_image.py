#!/usr/bin/env runaiida
# -*- coding: utf-8 -*-

# Plot the STM image of a SIESTA STM calculation.
#
# Usage:
#
#   verdi run get_stm_image.py PK [FILE]
#
# PK is the pk of an STMCalculation, of a SiestaSTMWorkChain, or of their `stm_array` output.
# With FILE (e.g. stm.png or stm.pdf), the figure is saved to that file. Without it, the figure is
# shown on screen; if matplotlib has no interactive backend (e.g. on a machine without a display),
# it is saved to `stm_<PK>.png` instead.
#
# matplotlib is not a dependency of aiida-siesta: install it with `pip install matplotlib`.

import sys

from aiida.orm import ArrayData, load_node

try:
    import matplotlib
    import matplotlib.pyplot as plt
except ImportError:
    print("This script needs matplotlib: pip install matplotlib", file=sys.stderr)
    sys.exit(1)

try:
    pk = int(sys.argv[1])
except (IndexError, ValueError):
    print("Usage: verdi run get_stm_image.py PK [FILE]", file=sys.stderr)
    print("PK: an STMCalculation, a SiestaSTMWorkChain or their stm_array output", file=sys.stderr)
    sys.exit(1)
filename = sys.argv[2] if len(sys.argv) > 2 else None

node = load_node(pk)
if isinstance(node, ArrayData):
    arraydata = node
elif 'stm_array' in getattr(node, 'outputs', ()):
    arraydata = node.outputs.stm_array
else:
    print(f"Node {pk} is not an stm_array and has no stm_array output", file=sys.stderr)
    sys.exit(1)

X = arraydata.get_array("grid_X")
Y = arraydata.get_array("grid_Y")


def plot(ax, values, title):
    """Draw one heat map with its colour bar."""
    cp = ax.pcolormesh(X, Y, values)
    ax.set_aspect('equal', 'box')
    ax.set_title(title)
    ax.set_xlabel('x (bohr)')
    ax.set_ylabel('y (bohr)')
    ax.figure.colorbar(cp, ax=ax)


if "STM" in arraydata.get_arraynames():
    fig, ax = plt.subplots(1, 1)
    plot(ax, arraydata.get_array("STM"), 'Total charge (q)')
else:
    # Non-collinear spin: charge and the three spin components
    fig, ax = plt.subplots(2, 2)
    plot(ax[0, 0], arraydata.get_array("STM_q"), 'Total charge (q)')
    plot(ax[0, 1], arraydata.get_array("STM_sx"), 'Spin direction x')
    plot(ax[1, 0], arraydata.get_array("STM_sy"), 'Spin direction y')
    plot(ax[1, 1], arraydata.get_array("STM_sz"), 'Spin direction z')
fig.tight_layout()

if filename is None and matplotlib.get_backend().lower() in ('agg', 'pdf', 'ps', 'svg', 'cairo', 'template'):
    filename = f'stm_{pk}.png'
if filename is None:
    plt.show()
else:
    fig.savefig(filename)
    print(f"STM image saved to {filename}")
