"""
The animated banner of the documentation site (ADR 0043): a few stars that flash as the firefly of the terminal does, as an SVG.

Each star uses `firefly.console.flicker.Flicker`, the model of the status line (ADR 0038), so a flash rises, holds and falls on the same timings and
passes through the same colours (olive, chartreuse, pale gold). The intensity is piecewise linear, so the keyframes are written at the
breakpoints only and the browser interpolates exactly. Every star is dark at the start and the end of the 6 second loop, so that it repeats
without a jump; the animation is started part-way in (a negative delay) so that the first frame already has stars. With `prefers-reduced-motion`
the stars are drawn still.

The star of the page titles never goes dark (`resting`): it has a dim glow between flashes, and a seed with at least four flashes in the loop. Its image is shared
by the pages of a visit, so it is not restarted on each page and may be between flashes when a page opens; a star that is dark for a second looked like one that was not animating.

An SVG is a vector drawing: sharp at any screen density, and a few kilobytes where the first version of this banner, a gif, was 111 KB.

    python validation/docs_banner/make_stars.py docs/_static        # writes stars.svg (the sidebar), stars-night.svg (the README) and star.svg (the page titles)
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))

from firefly.console.flicker import WARM, Flicker  # noqa: E402

W, H = 288, 90
MARGIN = 24                    # room round the picture, so that a star's glow at the edge is not cut off
LOOP = 6.0                     # seconds
ROUND = 12.0                   # seconds for a star to go through the colours
STARS = [(36, 24), (90, 60), (141, 27), (198, 62), (246, 22), (66, 74), (174, 13)]    # where the stars are


def seed_for(k, flashes=2):
    '''A seed whose flicker is dark at the start and the end of the loop and flashes at least `flashes` times in it.'''
    for seed in range(1000 * k, 1000 * k + 5000):
        f = Flicker(seed)
        if f.at(0) < 0.01 and f.at(LOOP) < 0.01 and f.at(LOOP - 0.05) < 0.05:
            count = sum(1 for t in range(int(LOOP * 20)) if f.at(t / 20) > 0.9 and f.at(t / 20 - 0.05) <= 0.9)
            if count >= flashes:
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


def build(stars=STARS, view=None, seeds=None, label='Flashing stars', on_light=False, background=False, display_width=None, resting=0.0):
    '''The SVG of `stars` ((x, y) of each), seen through `view` = (x, y, width, height); `seeds` are the flicker seeds (default: one found for each).'''
    view = view or (-MARGIN, -MARGIN, W + 2 * MARGIN, H + 2 * MARGIN)
    flickers = [Flicker(seed_for(k + 1) if seeds is None else seeds[k]) for k in range(len(stars))]
    n = int(LOOP * 20)
    start = max(range(n), key=lambda k: sum(f.at(k / 20) for f in flickers)) / 20      # the busiest moment
    css = ['.s{opacity:%g;animation-duration:%gs,%gs;animation-iteration-count:infinite;animation-timing-function:linear}'
           '.s polygon,.s circle{fill:currentColor}' % (resting, LOOP, ROUND),
           '@keyframes hue{%s}' % ''.join('%d%%{color:#%02x%02x%02x}' % (100 * k // len(WARM), *WARM[k % len(WARM)]) for k in range(len(WARM) + 1))]
    body = []
    for j, ((x, y), f) in enumerate(zip(stars, flickers)):
        points = breakpoints(f)
        # one animation per star: the group's opacity and size follow the intensity, and its colour (the star's fill) the colour ramp
        later = (x - view[0]) / view[2] * ROUND / 2                 # a star further right comes to each colour later
        css.append('@keyframes a%d{%s}.s%d{animation-name:a%d,hue;animation-delay:-%gs,-%.2fs}' % (j, ''.join(
            f'{100 * t / LOOP:.1f}%{{opacity:{resting + (1 - resting) * i:.2f};transform:scale({0.55 + 0.45 * i:.2f})}}'.replace('.0%', '%')
            for t, i in points), j, j, start, ROUND - later))
        body.append(f'<g transform="translate({x} {y})"><circle r="2" fill="#2a344c"/>'
                    f'<g class="s s{j}"><circle r="22" mask="url(#glow)"/><polygon points="{polygon(13)}"/></g></g>')
    if on_light:           # a star on the page's own background, which is light in a light colour scheme: amber, as the firefly of a light terminal
        css.append('@media (prefers-color-scheme:light){.s{filter:brightness(.62) saturate(1.8)}}')
    css.append('@media (prefers-reduced-motion:reduce){.s{animation:none;opacity:.85;color:#ff8c1a}}')
    if background:         # for a page whose own background is not the night of the sidebar (the README on GitHub): the night, in a rounded rectangle
        body.insert(0, f'<rect x="{view[0]}" y="{view[1]}" width="{view[2]}" height="{view[3]}" rx="14" fill="#0b1220"/>')
    shown = display_width or view[2]
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{view[0]} {view[1]} {view[2]} {view[3]}" width="{shown}" height="{round(view[3] * shown / view[2])}" role="img" aria-label="{label}">'
            '<defs><radialGradient id="fade"><stop offset="0" stop-color="#fff" stop-opacity=".9"/><stop offset=".4" stop-color="#fff" stop-opacity=".35"/>'
            '<stop offset="1" stop-color="#fff" stop-opacity="0"/></radialGradient>'
            '<mask id="glow" maskContentUnits="userSpaceOnUse" maskUnits="userSpaceOnUse" x="-22" y="-22" width="44" height="44"><circle r="22" fill="url(#fade)"/></mask></defs>'
            f'<style>{"".join(css)}</style>{"".join(body)}</svg>')


if __name__ == '__main__':
    folder = sys.argv[1] if len(sys.argv) > 1 else '.'
    # the banner of the sidebar, the same on its own night for the README, and one star, which the stylesheet puts to the left of every page title
    for name, svg in (('stars.svg', build()), ('stars-night.svg', build(background=True, display_width=420)), ('star.svg', build([(0, 0)], (-32, -32, 64, 64), [seed_for(3, 4)], 'A flashing star', True, resting=0.4))):
        out = os.path.join(folder, name)
        open(out, 'w').write(svg)
        print(out, f'{os.path.getsize(out) / 1024:.1f} KB')
