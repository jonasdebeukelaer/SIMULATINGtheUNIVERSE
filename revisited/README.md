# Simulating the universe, revisited

The 2015 particle-mesh code ran without crashing but never formed structure. This folder
has a corrected version, the original with each bug on a switch, and tests.

![The 2015 code and the fixed code, from the same random seed](media/universe.gif)

`media/` has this as a video (`universe.mp4`) and as a 3D view you can spin and scrub
through (`universe.html`: download it and open it in a browser).

    pip install -r requirements.txt
    pytest                  # 11 checks, a few seconds
    python record.py        # runs both codes, saves positions (~3 min, 1.5 GB in output/)
    python movie.py         # output/universe.mp4 (needs ffmpeg)
    python viewer.py        # output/universe.html, a 3D view that opens in any browser
    python ablation.py      # the table below (~3 min)

## What was wrong

Line numbers refer to the original files in the parent folder.

1. **Gravity could not see the starting perturbations.** `CalculateStartingA`
   (`pmInitialisation.py:20`) starts when the largest displacement is half a cell, but
   nearest-grid-point assignment (`pmCore.py:9`) only notices a particle once it has moved
   more than half a cell. The density field was uniform, so the force was almost zero.
   Fixed with cloud-in-cell weights.
2. **The right amplitude in the wrong equation.** `2e-9` (`pmInitialisation.py:57`) is the
   amplitude of the primordial *curvature* spectrum. Matter needs Poisson's equation and a
   transfer function on top: `P = 2 pi^2 A_s / k^3 * (2/5 * k^2 c^2 / (Om H0^2) * T(k))^2`.
   The volume normalisation `1/sqrt(V)` was also missing, and displacements were out by
   `(lBox/nGrid)^2`. The errors partly cancelled, by an amount that depends on box and grid.
3. **Starting momenta too small.** `a^2 S` should be `a^2 dD/dt S`, which is `a^1.5 S` for
   Om = 1 (`pmInitialisation.py:109`). At a = 0.1 that is a factor of 3.
4. **Duplicated particles.** The retry loop (`pmInitialisation.py:86`) never empties
   `particleList`, so each pass adds another full copy. Two copies double gravity.
5. **Time factors one step early.** `f(a - da)` and `(a - da/2)^-2` (`pmExecutable.py:161`)
   should be `f(a)` and `(a + da/2)^-2`.
6. **kz spacing.** `pi n / (N/2 + 1)` should be `pi n / (N/2)` (`pmCore.py:47`), so gravity
   was slightly stronger along z.

## What each one cost

`python ablation.py`: 64^3 particles, 200 Mpc, Om = 1, mean of 3 seeds. The last column is
the share of mass in cells above 10x the mean density.

| | rms density contrast | mass in >10x cells |
|---|---|---|
| Original | 0.29 | 0.0% |
| Original, only 1 fixed | 1.16 | 1.6% |
| Original, only 2 fixed | 0.35 | 0.3% |
| Original, only 3 fixed | 0.53 | 0.0% |
| All fixed | 4.72 | 40.5% |
| All fixed, 1 put back | 0.99 | 2.4% |
| All fixed, 2 put back | 0.75 | 0.0% |
| All fixed, 3 put back | 3.59 | 30.0% |
| All fixed, 4 put back | 11.87 | 74.6% |
| All fixed, 5 put back | 5.79 | 47.6% |
| All fixed, 6 put back | 4.86 | 41.7% |

## How we know it is right now

- The 2015 amplitude gives sigma8 = 0.83; the observed value is about 0.81.
- A collapsing plane wave follows the exact solution to within 3%.
- Large scales grow at the linear-theory rate to within 1%.
- With every bug on, `legacy.py` matches a Python 3 port of the original (syntax and integer
  division only) to 1e-6 of a cell for every particle. `original_run.npz` holds that port's
  output.

Known limits: gravity only (no gas or galaxies), and forces are softened below about two
mesh cells, so cluster cores are puffier than they should be.
