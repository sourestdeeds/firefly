"""
The animated banner of the documentation site (ADR 0043): a few stars that flash as the firefly of the terminal does.

Each star uses `firefly.flicker.Flicker`, the model of the status line (ADR 0038), so a flash rises, holds and falls on the
same timings, with the same colours and the same three glyphs (a star from intensity 0.7, a small star from 0.35, a dot
below). Every star is dark at the start and the end of the 8 second loop, so that it repeats without a jump; the gif then begins at the busiest moment.

    python validation/docs_banner/make_stars.py docs/_static/stars.gif
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))

from PIL import Image, ImageDraw  # noqa: E402

from firefly.flicker import Flicker, colour, glyph  # noqa: E402

W, H = 360, 112               # drawn larger than shown (240 x 75 in the sidebar), so that it stays sharp on a high-density screen
BACKGROUND = (0x0b, 0x12, 0x20)         # the sidebar's night
LOOP = 8.0                   # seconds
FPS = 12
SCALE = 3                     # supersampling
STARS = [(45, 30), (112, 75), (176, 34), (248, 78), (308, 28), (82, 92), (218, 16)]    # where the stars are


def seed_for(k):
    '''A seed whose flicker is dark at the start and the end of the loop and flashes at least twice in it.'''
    for seed in range(1000 * k, 1000 * k + 5000):
        f = Flicker(seed)
        if f.at(0) < 0.01 and f.at(LOOP) < 0.01 and f.at(LOOP - 0.05) < 0.05:
            flashes = sum(1 for t in range(int(LOOP * 20)) if f.at(t / 20) > 0.9 and f.at(t / 20 - 0.05) <= 0.9)
            if flashes >= 2:
                return seed
    raise RuntimeError('no seed')


def star(draw, x, y, r, rgb, points=4, inner=0.28):
    '''A star of `points` points and outer radius r, as a polygon.'''
    pts = []
    for k in range(points * 2):
        a = math.pi * k / points - math.pi / 2
        rr = r if k % 2 == 0 else r * inner
        pts.append((x + rr * math.cos(a), y + rr * math.sin(a)))
    draw.polygon(pts, fill=rgb)


def hex_rgb(h):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))


def frame(t, flickers):
    img = Image.new('RGB', (W * SCALE, H * SCALE), BACKGROUND)
    glow = Image.new('RGB', img.size, (0, 0, 0))
    gd, d = ImageDraw.Draw(glow), ImageDraw.Draw(img)
    for (x, y), f in zip(STARS, flickers):
        i = f.at(t % LOOP)
        x, y = x * SCALE, y * SCALE
        # a faint resting dot, so that the sky is not empty between flashes
        d.ellipse([x - 2 * SCALE / 2, y - 2 * SCALE / 2, x + 2 * SCALE / 2, y + 2 * SCALE / 2], fill=(0x2a, 0x34, 0x4c))
        if i < 0.05:
            continue
        rgb = hex_rgb(colour(i))
        g = glyph(i)
        if g == '✦':
            star(d, x, y, 13 * SCALE * (0.6 + 0.4 * i), rgb)
        elif g == '✧':
            star(d, x, y, 9 * SCALE, rgb, inner=0.4)
        else:
            d.ellipse([x - 3 * SCALE, y - 3 * SCALE, x + 3 * SCALE, y + 3 * SCALE], fill=rgb)
        radius = (8 + 16 * i) * SCALE
        gd.ellipse([x - radius, y - radius, x + radius, y + radius], fill=tuple(int(c * 0.32 * i) for c in rgb))
    from PIL import ImageChops, ImageFilter
    glow = glow.filter(ImageFilter.GaussianBlur(10 * SCALE))
    img = ImageChops.add(img, glow)
    return img.resize((W, H), Image.LANCZOS)


def main(out):
    flickers = [Flicker(seed_for(k + 1)) for k in range(len(STARS))]
    n = int(LOOP * FPS)
    # begin at the busiest moment (the loop is seamless, so it can start anywhere): a viewer that shows only the first frame sees stars
    start = max(range(n), key=lambda k: sum(f.at(k / FPS) for f in flickers)) / FPS
    frames = [frame(start + k / FPS, flickers).quantize(colors=64, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for k in range(n)]
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=int(1000 / FPS), loop=0, optimize=True, disposal=1)
    print(out, f'{os.path.getsize(out) / 1024:.0f} KB, {n} frames')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'stars.gif')
