"""Run the 2015 code and the corrected code from the same random seed, saving positions.

Writes output/{original,fixed}.npz: x is (frame, particle, 3) uint16 across the box.
"""

import argparse
import time
from pathlib import Path

import numpy as np

import legacy
import pm

OUT = Path(__file__).parent / "output"


class Recorder:
    def __init__(self, mesh, every, last_step):
        self.mesh, self.every, self.last = mesh, every, last_step
        self.step, self.a, self.x, self.start = 0, [], [], time.time()

    def __call__(self, a, x, p):
        if self.step % self.every == 0 or self.step == self.last:
            self.a.append(a)
            self.x.append((x % self.mesh / self.mesh * 65536).astype(np.uint32).astype(np.uint16))
            print(f"  a = {a:.3f}  ({time.time() - self.start:.0f}s)", flush=True)
        self.step += 1

    def save(self, name, box):
        np.savez(OUT / f"{name}.npz", a=self.a, x=np.array(self.x), box=box)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, default=128, help="particles per side")
    ap.add_argument("--box", type=float, default=200, help="box side in Mpc")
    ap.add_argument("--seed", type=int, default=30091874)
    ap.add_argument("--steps", type=int, default=120)
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)

    print("original (2015) code")
    rec = Recorder(args.n, 3, None)
    legacy.simulate(args.n, args.box, seed=args.seed, on_step=rec)
    print(f"  {len(rec.x[0]) / args.n**3:.0f} copies of every particle")
    rec.save("original", args.box)

    print("corrected code")
    mesh = 2 * args.n
    rec = Recorder(mesh, 2, args.steps)
    x, _ = pm.simulate(args.n, args.box, steps=args.steps, seed=args.seed, mesh=mesh, on_step=rec)
    rec.save("fixed", args.box)
    k, p = pm.power_spectrum(x, mesh, args.box)
    np.savetxt(OUT / "power_spectrum.txt", np.c_[k, p], header="k [1/Mpc]  P [Mpc^3]")


if __name__ == "__main__":
    main()
