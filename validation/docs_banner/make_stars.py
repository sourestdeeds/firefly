"""
The animated banner of the documentation site (ADR 0043): a few stars that flash as the firefly of the terminal does, as an SVG.

Each star uses `firefly.flicker.Flicker`, the model of the status line (ADR 0038), so a flash rises, holds and falls on the same timings and
passes through the same colours (olive, chartreuse, pale gold). The intensity is piecewise linear, so the keyframes are written at the
breakpoints only and the browser interpolates exactly. Every star is dark at the start and the end of the 6 second loop, so that it repeats
without a jump; the animation is started part-way in (a negative delay) so that the first frame already has stars. With `prefers-reduced-motion`
the stars are drawn still.

An SVG is a vector drawing: sharp at any screen density, and a few kilobytes where the first version of this banner, a gif, was 111 KB.

    python validation/docs_banner/make_stars.py docs/_static/stars.svg
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))

from firefly.flicker import Flicker, colour  # noqa: E402

W, H = 288, 90
MARGIN = 24                    # room round the picture, so that a star's glow at the edge is not cut off
LOOP = 6.0                     # seconds
STARS = [(36, 24), (90, 60), (141, 27), (198, 62), (246, 22), (66, 74), (174, 13)]    # where the stars are


def seed_for(k):
    '''A seed whose flicker is dark at the start and the end of the loop and flashes at least twice in it.'''
    for seed in range(1000 * k, 1000 * k + 5000):
        f = Flicker(seed)
        if f.at(0) < 0.01 and f.at(LOOP) < 0.01 and f.at(LOOP - 0.05) < 0.05:
            flashes = sum(1 for t in range(int(LOOP * 20)) if f.at(t / 20) > 0.9 and f.at(t / 20 - 0.05) <= 0.9)
            if flashes >= 2:
                return seed
    raise RuntimeError('no seed')


def breakpoints(f):
    '''The times in [0, LOOP] where the intensity changes slope, with its value there.'''
    times = {0.0, LOOP}
    for start, (duration, hold, _) in zip(f.starts, f.segments):
        if hold is not None and start < LOOP:
            for t in (start, start + 0.1, start + 0.1 + hold, start + duration):      # RISE is 0.1 s
                if 0 <= t <= LOOP:
                    times.add(round(t, 4))
    return [(t, f.at(t)) for t in sorted(times)]


def polygon(r, inner=0.28, points=4):
    pts = []
    for k in range(points * 2):
        a = math.pi * k / points - math.pi / 2
        rr = r if k % 2 == 0 else r * inner
        pts.append(f'{rr * math.cos(a):.1f},{rr * math.sin(a):.1f}')
    return ' '.join(pts)


def build():
    flickers = [Flicker(seed_for(k + 1)) for k in range(len(STARS))]
    n = int(LOOP * 20)
    start = max(range(n), key=lambda k: sum(f.at(k / 20) for f in flickers)) / 20      # the busiest moment
    css = ['.s{opacity:0;animation-duration:%gs;animation-iteration-count:infinite;animation-timing-function:linear;animation-delay:-%gs}'
           '.s polygon{fill:currentColor}' % (LOOP, start)]
    body = []
    for j, ((x, y), f) in enumerate(zip(STARS, flickers)):
        points = breakpoints(f)
        # one animation per star: the group's opacity and size follow the intensity, and its colour (the star's fill) the colour ramp
        css.append('@keyframes a%d{%s}.s%d{animation-name:a%d}' % (j, ''.join(
            f'{100 * t / LOOP:.1f}%{{opacity:{i:.2f};transform:scale({0.55 + 0.45 * i:.2f});color:{colour(i)}}}'.replace('.0%', '%')
            for t, i in points), j, j))
        body.append(f'<g transform="translate({x} {y})"><circle r="2" fill="#2a344c"/>'
                    f'<g class="s s{j}"><circle r="22" fill="url(#glow)"/><polygon points="{polygon(13)}"/></g></g>')
    css.append('@media (prefers-reduced-motion:reduce){.s{animation:none;opacity:.85;color:#b6e02a}}')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{-MARGIN} {-MARGIN} {W + 2 * MARGIN} {H + 2 * MARGIN}" width="{W + 2 * MARGIN}" height="{H + 2 * MARGIN}" role="img" aria-label="Flashing stars">'
            '<defs><radialGradient id="glow"><stop offset="0" stop-color="#e8ff6a" stop-opacity=".9"/>'
            '<stop offset=".4" stop-color="#b6f23c" stop-opacity=".35"/><stop offset="1" stop-color="#7ed321" stop-opacity="0"/></radialGradient></defs>'
            f'<style>{"".join(css)}</style>{"".join(body)}</svg>')


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'stars.svg'
    open(out, 'w').write(build())
    print(out, f'{os.path.getsize(out) / 1024:.1f} KB')
