"""Pack a sample of the recorded positions into one self-contained 3D page."""

import base64
import json
import sys
from pathlib import Path

import numpy as np

import pm

HERE = Path(__file__).parent
# Fewer particles and frames make a smaller file: python viewer.py 30000 16
PARTICLES = int(sys.argv[1]) if len(sys.argv) > 1 else 50_000
FRAMES = int(sys.argv[2]) if len(sys.argv) > 2 else 26


def pack(name, frames):
    d = np.load(HERE / "output" / f"{name}.npz")
    a, x = d["a"], d["x"]
    # Evenly spaced in sqrt(a), like the page's clock.
    want = np.linspace(np.sqrt(a[0]), np.sqrt(a[-1]), frames) ** 2
    pick = sorted({int(np.abs(a - w).argmin()) for w in want})
    chosen = np.random.default_rng(0).choice(128**3, PARTICLES, replace=False)
    out = np.empty((len(pick), PARTICLES, 4), dtype="<u2")
    for i, f in enumerate(pick):
        pos = x[f] / 65536 * 128
        rho = (1 + pm.density_contrast(pos, 128)).ravel()
        cell = np.round(pos[chosen]).astype(int) % 128
        local = rho[(cell[:, 0] * 128 + cell[:, 1]) * 128 + cell[:, 2]]
        heat = np.clip(np.log10(np.maximum(local, 0.3) / 0.3) / 2.7, 0, 1)
        out[i, :, :3] = x[f][chosen]
        out[i, :, 3] = heat * 65535
    return {"a": [float(a[f]) for f in pick], "count": PARTICLES, "x": base64.b64encode(out.tobytes()).decode()}


data = {"fixed": pack("fixed", FRAMES), "original": pack("original", 4)}
page = (HERE / "viewer.html").read_text().replace("/*DATA*/null", json.dumps(data))
(HERE / "output" / "universe.html").write_text(page)
print(f"output/universe.html: {len(page) / 1e6:.1f} MB")
