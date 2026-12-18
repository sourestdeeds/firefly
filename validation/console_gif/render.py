"""
Turn a pseudo-terminal recording (record.py) into the README's console gif.

The recorded bytes are fed to a pyte terminal emulator (100 columns by 30 rows, as recorded), the visible screen after each
chunk is drawn with Menlo on a dark ground, and the frames are written as a gif. The two lines typed at the Python prompt are
drawn here (a recording starts after the call is made); everything under them is the recorded output of the real run.
Time: output plays at the speed it was written, but any wait (a stretch of over QUIET_SECONDS in which only a few cells of the
screen change: a download, the sampler) is squeezed into a couple of seconds, the whole is scaled to fit BUDGET seconds and the
last screen is held for HOLD seconds.
Use: python render.py raw.jsonl out.gif
"""
import base64
import json
import sys

import pyte
from PIL import Image, ImageDraw, ImageFont

COLS, ROWS = 100, 30
CW, CH = 8, 16
PAD = 12
FONT = '/System/Library/Fonts/Menlo.ttc'
BG, FG = (24, 24, 27), (220, 220, 224)
QUIET_SECONDS, QUIET_CELLS, HOLD, BUDGET = 1.5, 160, 4.0, 75.0     # BUDGET is soft: about a minute, a little over if the pacing needs it
HOME = b'/Users/scharles/DEV/firefly-runs/readme_gif_1218'      # the folder the demo ran in: shown as ~/transits
TYPED = [">>> from firefly import firefly", ">>> firefly('wasp43b', curve_sample=0.1, seed=43, nlive=500)"]
NAMES = {'black': (24, 24, 27), 'red': (232, 98, 98), 'green': (120, 200, 120), 'brown': (230, 190, 70), 'yellow': (230, 190, 70),
         'blue': (110, 150, 235), 'magenta': (200, 130, 220), 'cyan': (90, 200, 210), 'white': (220, 220, 224),
         'brightblack': (120, 120, 128), 'brightred': (255, 120, 120), 'brightgreen': (140, 230, 140), 'brightbrown': (255, 215, 90),
         'brightyellow': (255, 215, 90), 'brightblue': (140, 180, 255), 'brightmagenta': (225, 160, 240), 'brightcyan': (120, 225, 235),
         'brightwhite': (245, 245, 247)}
regular = ImageFont.truetype(FONT, 13, index=0)
bold = ImageFont.truetype(FONT, 13, index=1)


def colour(name, default):
    if name == 'default':
        return default
    if name in NAMES:
        return NAMES[name]
    if len(name) == 6:
        try:
            return tuple(int(name[i:i + 2], 16) for i in (0, 2, 4))
        except ValueError:
            pass
    return default


def snapshot(screen):
    rows = []
    for y in range(ROWS):
        line = screen.buffer[y]
        rows.append(tuple((line[x].data, line[x].fg, line[x].bg, line[x].bold, line[x].reverse) for x in range(COLS)))
    return tuple(rows)


def cells_apart(a, b):
    return sum(1 for ra, rb in zip(a, b) for ca, cb in zip(ra, rb) if ca != cb)


def draw(snap):
    img = Image.new('RGB', (COLS * CW + 2 * PAD, ROWS * CH + 2 * PAD), BG)
    d = ImageDraw.Draw(img)
    for y, row in enumerate(snap):
        for x, (ch, fg, bg, b, rev) in enumerate(row):
            f, g = colour(fg, FG), colour(bg, BG)
            if rev:
                f, g = g, f
            if g != BG:
                d.rectangle([PAD + x * CW, PAD + y * CH, PAD + (x + 1) * CW - 1, PAD + (y + 1) * CH - 1], fill=g)
            if ch != ' ':
                d.text((PAD + x * CW, PAD + y * CH), ch, font=bold if b else regular, fill=f)
    return img


def main(raw, out, real=False):
    chunks = [(t, base64.b64decode(b).replace(HOME, b'~/transits')) for t, b in map(json.loads, open(raw))]
    screen = pyte.Screen(COLS, ROWS)
    stream = pyte.ByteStream(screen)
    frames = []          # (time in the recording, snapshot)
    # the typed lines, 45 ms a character, before the output (not with --real: a clip of a piece of output)
    t = 0.0
    for n, line in enumerate([] if real else TYPED):
        for ch in line:
            stream.feed(ch.encode())
            t += 0.045
            frames.append((t - 100.0, snapshot(screen)))
        stream.feed(b'\r\n')
        t += 0.35
        frames.append((t - 100.0, snapshot(screen)))
    for t, data in chunks:
        stream.feed(data)
        snap = snapshot(screen)
        if not frames or snap != frames[-1][1]:
            frames.append((t - (0 if frames else t), snap))
    # frames before the recording have negative times (-100 + typing): shift so that the first is 0
    t0 = frames[0][0]
    frames = [(t - t0, s) for t, s in frames]
    # Waiting is squeezed: a stretch longer than QUIET_SECONDS in which the screen stays within QUIET_CELLS cells of where it
    # began (a spinner turning, a status line counting: a download, the sampler) is shown in at most a couple of seconds
    schedule = []        # (snapshot, seconds)
    i = 0
    while i < len(frames) and real:       # real speed: every screen for as long as it lasted, no waits squeezed, no budget
        nxt = frames[i + 1][0] if i + 1 < len(frames) else frames[i][0] + 0.2
        schedule.append((frames[i][1], min(max(nxt - frames[i][0], 0.02), 0.5)))
        i += 1
    while i < len(frames):
        j = i
        while j + 1 < len(frames) and cells_apart(frames[i][1], frames[j + 1][1]) < QUIET_CELLS:
            j += 1
        real = frames[j][0] - frames[i][0]
        if j > i and real > QUIET_SECONDS:
            k = int(min(max(real / 6.0, 5), 14))         # how many frames the stretch is shown in
            for n in range(k):
                target = frames[i][0] + real * n / (k - 1)
                snap = min(frames[i:j + 1], key=lambda p: abs(p[0] - target))[1]
                schedule.append((snap, 0.15))
            i = j + 1
            continue
        nxt = frames[i + 1][0] if i + 1 < len(frames) else frames[i][0] + 0.2
        schedule.append((frames[i][1], min(max(nxt - frames[i][0], 0.04), 0.5)))
        i += 1
    # the whole gif fits BUDGET seconds: if it runs over, every frame is shown proportionally shorter (not under 40 ms)
    total = sum(d for _, d in schedule)
    if total + HOLD > BUDGET and not real:
        scale = (BUDGET - HOLD) / total
        schedule = [(s, max(d * scale, 0.04)) for s, d in schedule]
    schedule.append((schedule[-1][0], HOLD))
    drawn = [draw(s) for s, _ in schedule]
    step = max(len(drawn) // 12, 1)
    sheet = Image.new('RGB', (drawn[0].width, drawn[0].height * len(drawn[::step])))
    for n, im in enumerate(drawn[::step]):
        sheet.paste(im, (0, n * drawn[0].height))
    palette = sheet.quantize(colors=40, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)       # one palette for every frame
    images = [im.quantize(palette=palette, dither=Image.Dither.NONE) for im in drawn]
    images[0].save(out, save_all=True, append_images=images[1:], duration=[int(d * 1000) for _, d in schedule], loop=0, optimize=False, disposal=1)
    total = sum(d for _, d in schedule)
    print(f'{len(frames)} distinct screens, {len(schedule)} frames, {total:.0f} s, recorded {chunks[-1][0]:.0f} s')


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    for a in sys.argv[1:]:
        if a.startswith('--rows='):
            ROWS = int(a.split('=')[1])
    main(args[0], args[1], real='--real' in sys.argv)
