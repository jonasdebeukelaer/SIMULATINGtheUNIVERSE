"""Render output/*.npz side by side: a rotating glow of every particle. Needs ffmpeg."""

import subprocess
import sys
from pathlib import Path

import numpy as np
from matplotlib import colormaps
from PIL import Image, ImageDraw, ImageFont
from matplotlib import font_manager
from scipy.ndimage import gaussian_filter

OUT = Path(__file__).parent / "output"
W, H, PANEL = 1920, 1080, 960
FPS, EVOLVE, HOLD = 30, 420, 150
CMAP = (colormaps["inferno"](np.linspace(0, 1, 1024))[:, :3] * 255).astype(np.uint8)
FONT = font_manager.findfont("DejaVu Sans")


class Run:
    def __init__(self, name):
        d = np.load(OUT / f"{name}.npz")
        self.a, self.x, self.box = d["a"], d["x"], float(d["box"])

    def at(self, a):
        """Positions in [-0.5, 0.5), interpolated between snapshots across the periodic edge."""
        i = int(np.clip(np.searchsorted(self.a, a) - 1, 0, len(self.a) - 2))
        t = np.clip((a - self.a[i]) / (self.a[i + 1] - self.a[i]), 0, 1)
        step = (self.x[i + 1] - self.x[i]).astype(np.int16)  # wraps correctly mod 65536
        return ((self.x[i] + t * step) / 65536) % 1 - 0.5


def project(x, angle, tilt=0.42):
    c, s = np.cos(angle), np.sin(angle)
    u, v, w = x[:, 0] * c - x[:, 1] * s, x[:, 0] * s + x[:, 1] * c, x[:, 2]
    ct, st = np.cos(tilt), np.sin(tilt)
    depth = v * ct - w * st
    height = v * st + w * ct
    scale = 2.6 / (2.6 + depth)
    return u * scale, height * scale, scale


def panel(x, angle):
    u, v, scale = project(x, angle)
    zoom = PANEL * 0.62
    px = (PANEL / 2 + u * zoom).astype(int)
    py = (H / 2 - v * zoom).astype(int)
    ok = (px >= 0) & (px < PANEL) & (py >= 0) & (py < H)
    img = np.bincount(py[ok] * PANEL + px[ok], weights=scale[ok] ** 2, minlength=PANEL * H)
    img = img.reshape(H, PANEL) * (128**3 / len(x))
    img = gaussian_filter(img, 0.8) + 0.35 * gaussian_filter(img, 4)
    level = np.log1p(img / 3.5) / np.log1p(200 / 3.5)
    return CMAP[(np.clip(level, 0, 1) * 1023).astype(int)]


def frame(runs, a, angle):
    im = Image.fromarray(np.hstack([panel(r.at(a), angle) for r in runs]))
    d = ImageDraw.Draw(im)
    big, small = ImageFont.truetype(FONT, 34), ImageFont.truetype(FONT, 22)
    grey = (190, 190, 200)
    d.text((40, 32), "2015 code", font=big, fill="white")
    d.text((PANEL + 40, 32), "Fixed code", font=big, fill="white")
    if a < runs[0].a[0]:
        d.text((40, 80), f"waiting: its run starts at a = {runs[0].a[0]:.2f}", font=small, fill=grey)
    d.text((W / 2, H - 50), f"a = {a:.2f}    redshift z = {1 / a - 1:.1f}", font=big, fill="white", anchor="mm")
    d.text((W - 40, H - 50), f"{runs[1].box:.0f} Mpc box, 128³ particles", font=small, fill=grey, anchor="rm")
    return im


def main():
    runs = [Run("original"), Run("fixed")]
    if len(sys.argv) > 1:
        frame(runs, float(sys.argv[1]), 0.6).save(OUT / f"still_a{sys.argv[1]}.png")
        return
    cmd = f"ffmpeg -y -loglevel error -f rawvideo -pix_fmt rgb24 -s {W}x{H} -r {FPS} -i - -c:v libx264 -crf 21 -preset slow -pix_fmt yuv420p -movflags +faststart".split()
    ff = subprocess.Popen([*cmd, str(OUT / "universe.mp4")], stdin=subprocess.PIPE)
    scale = np.concatenate([np.geomspace(0.03, 0.15, 90), np.linspace(0.15, 1, EVOLVE - 90), np.ones(HOLD)])
    for i, a in enumerate(scale):
        ff.stdin.write(frame(runs, a, 0.6 + i * 0.006).tobytes())
    ff.stdin.close()
    ff.wait()


if __name__ == "__main__":
    main()
