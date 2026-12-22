"""Which bug did the damage? Switch them one at a time and measure the outcome."""

import sys
from dataclasses import fields, replace

import numpy as np

import legacy
import pm


def measure(n, box, bugs, seeds=(1, 2, 3)):
    """copies, a_start, growth / linear growth, rms delta, share of mass in >10x cells."""
    rows = []
    for seed in seeds:
        state = {}

        def keep(a, x, p):
            state.setdefault("first", (a, x))
            state["last"] = (a, x)

        legacy.simulate(n, box, bugs, seed=seed, on_step=keep)
        a0, x0 = state["first"]
        a1, x1 = state["last"]
        m = n**3
        q = pm.lattice(n) + (0 if bugs.ngp else 0.5)
        disp = [
            np.sqrt(np.mean(((x[-m:] - q + n / 2) % n - n / 2) ** 2)) for x in (x0, x1)
        ]
        delta = pm.density_contrast(x1, n)
        rows.append(
            (len(x0) / m, a0, disp[1] / disp[0] / (a1 / a0), delta.std(), (1 + delta)[delta > 9].sum() / m)
        )
    return np.mean(rows, axis=0)


def main(n=64, box=200):
    print(f"N={n} box={box} Mpc, Om=1 as in the original; mean of 3 seeds")
    print(f"{'':44}copies  a_start  growth/linear  rms delta  mass in >10x cells")

    def show(name, bugs):
        c, a, g, d, m = measure(n, box, bugs)
        print(f"{name:44}{c:6.1f}{a:9.3f}{g:15.2f}{d:11.2f}{m:12.1%}", flush=True)

    all_bugs = legacy.Bugs()
    show("original (all bugs)", all_bugs)
    print("original with ONE bug fixed:")
    for f in fields(all_bugs):
        show(f"  {f.name} fixed", replace(all_bugs, **{f.name: False}))
    print("corrected with ONE bug put back:")
    show("  (none)", legacy.FIXED)
    for f in fields(all_bugs):
        show(f"  {f.name} broken", replace(legacy.FIXED, **{f.name: True}))


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
