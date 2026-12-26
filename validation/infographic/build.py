"""The one page infographic of Firefly, docs/_static/firefly-infographic.pdf, with its chart drawn from a scoreboard file.
python -I build.py <chrome or chromium> [<scoreboard text file>]        (run from the root of the repository)"""
import base64, pathlib, re, statistics, subprocess, sys, tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
chrome = sys.argv[1]
board = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / 'validation/scoreboard/reported_0660_both_rounds_2026-12-25.txt'
rows, text = [], board.read_text()
for line in text.split('\n'):
    m = re.match(r'\s*(\S.*? [a-z])\s+Rp/R\*\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+[\d.]+\s+([\d.]+)', line)
    if m:
        value, error, target, percent = map(float, m.groups()[1:])
        rows.append((m[1], percent if value >= target else -percent, 100 * error / target))
rows.sort(key=lambda r: -r[1])
planets = len(rows)
missed = int(re.search(r'new: \d+ planets, (\d+) without', text)[1])
median = statistics.median(abs(p) for _, p, _ in rows)          # not from the last line, which is rounded once already
close = sum(abs(p) < 5 for _, p, _ in rows)

# the chart: one dot for each planet, with the error of the fit
W, left, top, step = 340, 78, 24, 16.4
lo, hi = -11, 6
x = lambda v: left + (v - lo) / (hi - lo) * (W - left - 8)
H = top + step * planets + 20
svg = [f'<svg viewBox="0 0 {W} {H:.0f}" role="img" aria-label="Difference between the fitted and published radius of {planets} planets">']
for v in (-10, -5, 0, 5):
    svg.append(f'<line x1="{x(v):.1f}" x2="{x(v):.1f}" y1="{top - 8}" y2="{H - 18:.1f}" stroke="{"#8a97ad" if v == 0 else "#24314d"}" stroke-width="1"/>'
               f'<text x="{x(v):.1f}" y="{H - 5:.1f}" text-anchor="middle" class="t">{v:+d}%</text>'.replace('+0%', '0').replace('-', '−') .replace('text−anchor', 'text-anchor').replace('stroke−width', 'stroke-width'))
svg.append(f'<text x="{x(0):.1f}" y="{top - 13}" text-anchor="middle" class="t">published value</text>')
for i, (name, p, e) in enumerate(rows):
    y = top + step * (i + .5)
    svg.append(f'<text x="{left - 8}" y="{y + 3.2:.1f}" text-anchor="end" class="n">{name}</text>'
               f'<line x1="{x(p - e):.1f}" x2="{x(p + e):.1f}" y1="{y:.1f}" y2="{y:.1f}" stroke="#b6f23c" stroke-width="1.6" opacity=".55"/>'
               f'<circle cx="{x(p):.1f}" cy="{y:.1f}" r="4" fill="#b6f23c" stroke="#0b1220" stroke-width="1.5"/>')
svg = ''.join(svg) + '</svg>'
plot = base64.b64encode((ROOT / 'docs/images/density_star_planet_wasp43b.webp').read_bytes()).decode()
star = '<svg viewBox="-14 -14 28 28" class="star"><polygon points="0,-13 2.6,-2.6 13,0 2.6,2.6 0,13 -2.6,2.6 -13,0 -2.6,-2.6" fill="#b6f23c"/></svg>'
steps = [('Priors', 'The period, radius and orbit are taken from the exoplanet archives.'),
         ('Data', 'The public lightcurves are downloaded, and split into separate transits.'),
         ('Timing', 'The time of each transit is measured, to correct the published period.'),
         ('Fit', 'TransitFit fits the transits together using nested sampling.'),
         ('Verdict', 'The result is checked for signs of a problem, and compared with the archive.')]
flow = ''.join(f'<li><b>{a}</b><span>{b}</span></li>' for a, b in steps)
scopes = ''.join(f'<li><b>{a}</b><span>{b}</span></li>' for a, b in [
    ('TESS', 'The default'), ('JWST', 'White-light curves'), ('Hubble', 'WFC3 G141'), ('Kepler', 'All quarters'), ('K2', 'Experimental'), ('CHEOPS', 'Public visits'), ('Your own', 'Any filter')])
html = f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Firefly: fit an exoplanet from its name</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;600&family=JetBrains+Mono:wght@500&family=Space+Grotesk:wght@600;700&display=block">
<style>
@page {{ size: A4; margin: 0 }}
* {{ box-sizing: border-box; margin: 0; padding: 0 }}
html {{ background: #0b1220; -webkit-print-color-adjust: exact; print-color-adjust: exact }}
body {{ width: 794px; height: 1122px; background: #0b1220; color: #dfe6f1; font: 12.5px/1.45 Inter, Helvetica, Arial, sans-serif; padding: 34px 44px 26px; display: flex; flex-direction: column; justify-content: space-between; overflow: hidden }}
h1, h2, .big {{ font-family: "Space Grotesk", Helvetica, Arial, sans-serif }}
h1 {{ font-size: 46px; line-height: 1; letter-spacing: -.02em; display: flex; align-items: center; gap: 12px }}
.star {{ width: 38px; height: 38px }}
h2 {{ font-size: 16px; margin-bottom: 8px }}
header {{ display: grid; grid-template-columns: 1fr auto; align-items: end; gap: 24px }}
header p {{ font-size: 16px; line-height: 1.4; max-width: 400px; margin-top: 10px; color: #c3cddd }}
code {{ font-family: "JetBrains Mono", Menlo, monospace }}
.cmd {{ background: #121b2e; border: 1px solid #24314d; border-radius: 8px; padding: 12px 16px; font-size: 14px; line-height: 1.6; color: #b6f23c }}
.cmd i {{ color: #98a4b8; font-style: normal }}
.top {{ display: grid; grid-template-columns: 446px 1fr; gap: 28px; align-items: start }}
figure img {{ display: block; width: 100%; background: #fff; border-radius: 8px; padding: 6px }}
figcaption, .note {{ color: #98a4b8; font-size: 11px; margin-top: 6px }}
ol, ul {{ list-style: none; display: grid; gap: 10px }}
ol {{ gap: 9px }}
li b {{ display: block; font: 600 14px "Space Grotesk", Helvetica, sans-serif; color: #fff }}
li span {{ color: #b4bfd1; font-size: 11.5px; line-height: 1.4; display: block }}
ol li {{ border-left: 2px solid #b6f23c; padding-left: 11px }}
.scopes {{ grid-template-columns: repeat(7, 1fr); background: #121b2e; border-radius: 8px; padding: 11px 14px }}
.scopes span {{ font-size: 10.5px }}
.two {{ display: grid; grid-template-columns: 1.12fr 1fr; gap: 30px }}
.t {{ font: 9px Inter, Helvetica, sans-serif; fill: #98a4b8 }} .n {{ font: 10px Inter, Helvetica, sans-serif; fill: #dfe6f1 }}
.stats {{ display: grid; gap: 11px }}
.stats div {{ display: grid; grid-template-columns: 104px 1fr; align-items: center; gap: 12px }}
.big {{ white-space: nowrap; font-weight: 700; font-size: 27px; line-height: 1; color: #fff }}
.stats p {{ color: #c3cddd; font-size: 12px; line-height: 1.4 }}
.limits {{ border-top: 1px solid #24314d; margin-top: 13px; padding-top: 11px }}
.limits p {{ color: #b4bfd1; font-size: 11.5px }}
footer {{ border-top: 1px solid #24314d; padding-top: 11px; display: flex; justify-content: space-between; gap: 20px; font-size: 11px; color: #98a4b8 }}
footer a {{ color: #b6f23c; text-decoration: none }}
</style></head><body>
<header><div><h1>{star}Firefly</h1><p>Fits the transits of an exoplanet, given only the name of the planet.</p></div>
<div class="cmd"><code><i>from</i> firefly <i>import</i> firefly<br>firefly('wasp43b')</code></div></header>
<section class="top"><figure><img src="data:image/webp;base64,{plot}" alt="The folded transits of WASP-43 b"><figcaption>The result for WASP-43 b. 138 transits observed by TESS are folded together, with the fitted model as a black line. The inset shows the star and planet to scale.</figcaption></figure>
<div><h2>From a name to a result</h2><ol>{flow}</ol></div></section>
<section><h2>One planet, many telescopes</h2><ul class="scopes">{scopes}</ul><p class="note">Each can be fitted separately, or together in a single fit.</p></section>
<section class="two"><div><h2>Fitted against published Rp/R*</h2>{svg}<p class="note">Rp/R* is the radius of the planet compared with that of its star. Fitted to TESS alone, using only the name of each planet and the default settings. The mean of two runs of each, version 0.66.0, December 2026. The bars are the errors of the fit alone.</p></div>
<div><h2>How well does it do?</h2><div class="stats">
<div><span class="big">{planets - missed} of {planets}</span><p>test planets had their transit found, in both runs.</p></div>
<div><span class="big">{median:.1f}%</span><p>is the median difference from the published Rp/R*.</p></div>
<div><span class="big">{close} of {planets}</span><p>are within 5%. The furthest, {max(rows, key=lambda r: abs(r[1]))[0].replace(' ', '&nbsp;').replace('-', '&#8209;')}, differs by {max(abs(r[1]) for r in rows):.0f}%.</p></div></div>
<div class="limits"><h2>Where to be careful</h2><p>Not every wrong fit is recognised. Of 29 earlier fits which were far from the published values, 11 showed no sign of a problem. The errors are also too small. In a test with 96 transits of a known size, the true Rp/R* was within the error in 53% of the fits, where 68% is expected. A result should always be compared with published values.</p></div></div></section>
<footer><span>Documentation: <a href="https://sourestdeeds.github.io/firefly/">sourestdeeds.github.io/firefly</a><br>Install: <code>pip install firefly-transitfit</code><br>Code: <a href="https://github.com/sourestdeeds/firefly">github.com/sourestdeeds/firefly</a> (GPL-3.0)</span>
<span style="text-align:right">Stephen Charles, Joshua Hayes and Eamonn Kerins<br>Fits are made with TransitFit (<a href="https://arxiv.org/abs/2103.12139">Hayes et al., arXiv:2103.12139</a>)</span></footer>
</body></html>'''
with tempfile.TemporaryDirectory() as d:
    page = pathlib.Path(d) / 'page.html'
    page.write_text(html)
    out = ROOT / 'docs/_static/firefly-infographic.pdf'
    subprocess.run([chrome, '--no-sandbox', '--headless', '--no-pdf-header-footer', '--virtual-time-budget=8000', f'--print-to-pdf={out}', page.as_uri()], check=True, capture_output=True)
    if len(sys.argv) > 3:
        subprocess.run([chrome, '--no-sandbox', '--headless', '--hide-scrollbars', '--window-size=794,1123', '--force-device-scale-factor=2', '--virtual-time-budget=8000', f'--screenshot={sys.argv[3]}', page.as_uri()], check=True, capture_output=True)
print(planets, 'planets;', missed, 'missed; median', median, '; within 5%:', close, '; ', out.stat().st_size // 1024, 'kB')
