"""The star and planet inset (ADR 0036): the numbers, the classes, the colour, placement."""
import os
import shutil

import numpy as np
import pytest

from firefly.plotting import system
from firefly.plotting.system import SystemInfo, impact_parameter, planet_class, star_colour

FIX = os.path.join(os.path.dirname(__file__), 'fixtures')


@pytest.fixture
def fit_folder(tmp_path, monkeypatch):
    out = tmp_path / 'firefly' / 'WASP-43 b' / 'output_parameters'
    out.mkdir(parents=True)
    shutil.copy(f'{FIX}/wasp43b_summary_output.csv', out / 'summary_output.csv')
    monkeypatch.chdir(tmp_path)


def test_fitted_values_are_read_not_priors(fit_folder):
    info = system.read_fit('WASP-43 b', 0)
    assert (info.a, info.inc, info.k) == pytest.approx((4.825886, 82.041350, 0.158260), abs=1e-5)
    assert (info.u1, info.u2) == pytest.approx((0.375674, 0.286286), abs=1e-5)
    assert info.b == pytest.approx(4.825886 * np.cos(np.radians(82.04135)), abs=1e-4)          # the figure prints b 0.67


def test_unreadable_fit_gives_none(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert system.read_fit('Nowhere b', 0) is None


def test_impact_parameter_includes_eccentricity():
    assert impact_parameter(10, 88, 0, 90) == pytest.approx(10 * np.cos(np.radians(88)))
    assert impact_parameter(10, 88, 0.3, 90) == pytest.approx(10 * np.cos(np.radians(88)) * 0.91 / 1.3)
    assert impact_parameter(10, 88, 0.3, 270) > impact_parameter(10, 88, 0.3, 90)     # transit at periastron or apastron


def test_classes_follow_chen_and_kipping_and_fulton():
    assert planet_class(mass_earth=1.0)[0] == 'Terran'
    assert planet_class(mass_earth=1.4)[0] == 'Terran'                 # just under 2.04 - 0.59
    assert planet_class(mass_earth=2.8)[0] == 'Neptunian'              # just over 2.04 + 0.66
    assert planet_class(mass_earth=2.04)[0] == 'Terran/Neptunian boundary'
    assert planet_class(mass_earth=8.0)[0] == 'Neptunian'
    assert planet_class(mass_earth=0.414 * 317.83)[0] == 'Neptunian/Jovian boundary'
    assert planet_class(mass_earth=1.5 * 317.83) == ('Jovian', 'mass')
    assert planet_class(rp_earth=1.2) == ('rocky', 'radius')
    assert planet_class(rp_earth=1.7)[0] == 'radius-gap'
    assert planet_class(rp_earth=3.0)[0] == 'gas-rich'
    assert planet_class() == ('unknown', 'none')


def test_mass_is_used_before_radius():
    assert planet_class(rp_earth=1.2, mass_earth=300.0)[0] == 'Jovian'


def test_star_colour_runs_red_to_blue_and_is_white_near_6500K():
    cols = np.array([star_colour(t) for t in (2500, 3500, 4500, 5772, 6500, 8000, 10000)])
    ratio = cols[:, 2] / cols[:, 0]                       # blue over red, rising with temperature
    assert np.all(np.diff(ratio) > 0)
    assert np.allclose(star_colour(6500), 1.0, atol=0.05)
    assert star_colour(np.nan) == star_colour(5772)
    x, y = system.chromaticity(6500)                      # blackbody chromaticities: the colour matching functions
    assert (x, y) == pytest.approx((0.3135, 0.3237), abs=0.003)


def test_archive_values_are_labelled_missing_not_invented():
    info = system.add_archive(SystemInfo(k=0.1, a=5, inc=88), None)
    assert np.isnan(info.rstar) and np.isnan(info.mass) and info.notes
    assert planet_class(info.rp_earth, info.mass)[0] == 'unknown'


def test_inset_avoids_the_data_and_a_failure_keeps_the_plot(fit_folder):
    from matplotlib import pyplot as plt
    from firefly.plotting import density
    x = np.linspace(-0.2, 0.2, 4000)
    y = 1 + np.random.default_rng(1).normal(0, 0.002, x.size)
    d = type('D', (), dict(x=x, y=y, legend=[], name='x', system=SystemInfo(k=0.158, a=4.83, inc=82.04, u1=0.37, u2=0.29, rstar=0.6, teff=4400, mass=600.0)))
    fig, ax = plt.subplots()
    ax.scatter(x, y)
    ax.set_ylim(0.96, 1.04)
    x0, y0, sc = density.inset_place(ax, d)
    assert density._count_under(ax, d, (x0, y0, density.INSET_BOX[0] * sc, density.INSET_BOX[1] * sc)) == 0
    first = next((sx, sy, sc2) for sc2 in density.INSET_SCALES for sx, sy in density.INSET_SPOTS
                 if density._count_under(ax, d, (sx, sy, density.INSET_BOX[0] * sc2, density.INSET_BOX[1] * sc2)) == 0)
    assert (x0, y0, sc) == first                                # the first empty spot, not just any
    d.system = SystemInfo(k=np.nan, a=np.nan, inc=np.nan)            # nonsense: drawing must not raise
    d.t1 = d.t4 = None
    density._annotate(ax, d)
    plt.close(fig)


def test_equilibrium_temperature_and_thermal_classes():
    assert system.equilibrium_temperature(5772, 215.03) == pytest.approx(278.3, abs=1.0)    # the Earth, no albedo
    assert system.equilibrium_temperature(np.nan, 5) != system.equilibrium_temperature(np.nan, 5)
    assert [system.thermal_class(t) for t in (500, 899, 900, 1399, 1400, 2500)] == ['cooler', 'cooler', 'IV', 'IV', 'V', 'V']
    assert system.thermal_class(np.nan) == 'unknown'
    assert system.glow_weight(1400) == 0 and system.glow_weight(2200) == 1 and system.glow_weight(1800) == pytest.approx(0.5)
    assert system.glow_weight(np.nan) == 0


def test_hot_planets_are_tinted():
    cool, iv = system.planet_colour('Jovian', 600), system.planet_colour('Jovian', 1100)
    assert np.mean(iv) < np.mean(cool) and iv[2] / iv[0] > cool[2] / cool[0]       # darker and bluer


def test_pictures_are_seeded_and_have_a_disc():
    from firefly.plotting import textures
    a = textures.planet_image('Jovian', 1500, 80, 'WASP-18 b')
    assert np.array_equal(a, textures.planet_image('Jovian', 1500, 80, 'WASP-18 b'))
    assert not np.array_equal(a, textures.planet_image('Jovian', 1500, 80, 'other'))
    assert a[0, 0, 3] == 0 and a[40, 40, 3] == 1
    cold, hot = textures.planet_image('rocky', 300, 80, 'x'), textures.planet_image('rocky', 2500, 80, 'x')
    assert hot[40, 40, 0] > cold[40, 40, 0]                                         # a hot planet glows
    star = textures.star_image(SystemInfo(k=.1, a=5, inc=88, u1=.4, u2=.2, teff=5000), 100, 'x')
    assert star[50, 50, 3] == 1 and star[0, 0, 3] == 0
    assert 0 < star[50, 13, 3] < 0.4                                                # a faint haze just outside the limb (r = 1.1)


def test_the_orbit_crosses_the_star_in_front_at_mid_transit_and_behind_at_eclipse():
    """sky_points: at true anomaly 90 - w the planet is in front (depth > 0) at x = 0 and y = a cos i (1-e^2)/(1+e sin w) = b."""
    from firefly.plotting.orbit import sky_points
    for a, inc, ecc, w in ((8.0, 88.0, 0.0, 90.0), (8.0, 86.0, 0.3, 20.0), (5.0, 85.0, 0.3, 250.0)):
        x, y, depth = sky_points(a, inc, ecc, w, n=36001)
        front = depth > 0
        k = np.argmin(np.where(front, np.abs(x), np.inf))               # the crossing of x = 0 on the near side
        b = a * np.cos(np.radians(inc)) * (1 - ecc ** 2) / (1 + ecc * np.sin(np.radians(w)))
        assert abs(x[k]) < 1e-2 and y[k] == pytest.approx(b, abs=2e-3)
        j = np.argmin(np.where(~front, np.abs(x), np.inf))              # and behind it half an orbit later
        assert abs(x[j]) < 1e-2 and depth[j] < 0


def test_fit_errors_and_b_error(fit_folder):
    info = system.read_fit('WASP-43 b', 0)
    assert (info.k_err, info.a_err, info.inc_err) == pytest.approx((0.000265094, 0.0219401, 0.0939426), rel=1e-4)
    i = np.radians(info.inc)
    assert info.b_err == pytest.approx(np.hypot(np.cos(i) * info.a_err, info.a * np.sin(i) * np.radians(info.inc_err)))
    assert np.isnan(SystemInfo(k=.1, a=5, inc=88).b_err)          # a fixed parameter: no error is invented


def test_radius_error_needs_both_errors_and_moves_the_class():
    i = SystemInfo(k=0.1, a=5, inc=88, rstar=1.0, k_err=0.001)
    assert np.isnan(i.rp_jup_err)                                  # no archive error on R*: nothing is made up
    i.rstar_err = 0.05
    assert i.rp_jup_err == pytest.approx(i.rp_jup * np.hypot(0.01, 0.05))
    assert planet_class(1.4, np.nan, 0.0)[0] == 'rocky' and planet_class(1.4, np.nan, 0.2)[0] == 'radius-gap'
    assert planet_class(2.1, np.nan, 0.0)[0] == 'gas-rich' and planet_class(2.1, np.nan, 0.3)[0] == 'radius-gap'


def test_inclination_flag_uses_the_adr_0026_width():
    base = dict(k=.1, a=5, inc=85.0, inc_err=0.1, inc_archive_err=0.1)
    assert SystemInfo(**base, inc_archive=87.9).inclination_mismatch()[1] is False     # 2.9 degrees
    assert SystemInfo(**base, inc_archive=88.2).inclination_mismatch()[1] is True      # 3.2 degrees
    wide = dict(k=.1, a=5, inc=85.0, inc_err=2.0, inc_archive_err=2.0)
    assert SystemInfo(**wide, inc_archive=89.0).inclination_mismatch()[1] is False      # 4 degrees, under 3 sigma (8.5)
    assert SystemInfo(k=.1, a=5, inc=95.0, inc_archive=84.0, inc_err=.1).inclination_mismatch()[0] == pytest.approx(1.0)   # 95 folds to 85
    assert np.isnan(SystemInfo(k=.1, a=5, inc=85).inclination_mismatch()[0])


def test_pm_rounds_to_the_error():
    assert system.pm(0.15826, 0.00026) == '0.1583 ± 0.0003'
    assert system.pm(12.46, 1.2) == '12 ± 1'
    assert system.pm(0.5, np.nan) == '0.50'


def test_earth_is_drawn_to_scale_and_the_hot_glow_is_dayside_only():
    from firefly.plotting import textures
    e = textures.earth_image(40)
    assert e[20, 20, 3] == 1 and e[0, 0, 3] == 0
    p = textures.planet_image('rocky', 2500, 80, 'x', light=(-0.75, 0.35))
    day, night = p[40, 18, 0], p[40, 62, 0]          # the lit side is to the left
    assert day > 2 * night


def test_inset_stays_inside_the_axes_at_the_least_crowded_spot_when_the_data_fill_the_panel():
    """With no clear spot the inset is not moved outside the axes: it takes the spot with the fewest points under it."""
    from matplotlib import pyplot as plt
    from firefly.plotting import density
    rng = np.random.default_rng(2)
    x = rng.uniform(-0.2, 0.2, 60000)
    y = rng.uniform(0.96, 1.04, 60000)
    d = type('D', (), dict(x=x, y=y, legend=[], system=None))
    fig, ax = plt.subplots()
    ax.scatter(x, y)
    x0, y0, scale = density.inset_place(ax, d)
    w, h = density.INSET_BOX[0] * scale, density.INSET_BOX[1] * scale
    assert 0 <= x0 and x0 + w <= 1 and 0 <= y0 and y0 + h <= 1                      # never above or beside the axes
    counts = [density._count_under(ax, d, (sx, sy, density.INSET_BOX[0] * sc, density.INSET_BOX[1] * sc))
              for sc in density.INSET_SCALES for sx, sy in density.INSET_SPOTS]
    assert density._count_under(ax, d, (x0, y0, w, h)) == min(counts) > 0           # the fewest, and the panel really is full
    plt.close(fig)


def test_earth_is_at_the_ratio_of_the_radii_and_hot_nights_do_not_glow():
    from matplotlib import pyplot as plt
    from firefly.plotting import density, textures
    x = np.linspace(-0.2, 0.2, 500)
    info = SystemInfo(k=0.05, a=8, inc=89, u1=.3, u2=.2, rstar=1.0, teff=5500, mass=300.0)
    d = type('D', (), dict(x=x, y=np.ones_like(x) + 0.001, legend=[], system=info, name='x'))
    fig, ax = plt.subplots()
    ax.scatter(x, d.y)
    ax.set_ylim(0.9, 1.1)
    density._star_planet_inset(ax, d)
    place = density.inset_place(ax, d)
    earth, chip = ax.child_axes[1], ax.child_axes[2]
    assert earth.get_position().width / chip.get_position().width == pytest.approx(1 / info.rp_earth, rel=1e-3)
    plt.close(fig)
    hot, cold = (textures.planet_image('rocky', t, 80, 'x', light=(-0.75, 0.35)) for t in (2500, 300))
    assert hot[40, 62, :3].sum() <= 0.7 * cold[40, 62, :3].sum()       # the night side is not lit by the glow


def test_class_relation_is_the_continuous_broken_power_law_of_table_1():
    t1, t2 = 2.04, 0.414 * 317.83
    assert system.relation_radius('Terran', t1) == pytest.approx(system.relation_radius('Neptunian', t1))          # Eq. 5: joined
    assert system.relation_radius('Neptunian', t2) == pytest.approx(system.relation_radius('Jovian', t2))
    assert system.relation_radius('Terran', 1.0) == pytest.approx(1.008)                                            # Table 1's constant
    assert system.relation_radius('Neptunian', 17.15) == pytest.approx(1.008 * 2.04 ** 0.279 * (17.15 / 2.04) ** 0.589)


@pytest.mark.parametrize('name, mass, radius, label, look, note', [
    ('KELT-11 b', 65.2, 13.7, 'Neptunian', 'Jovian', 'radius like a Jovian'),         # a Saturn-mass giant is not an ice giant
    ('WASP-39 b', 89.3, 14.6, 'Neptunian', 'Jovian', 'radius like a Jovian'),
    ('HAT-P-26 b', 22.2, 6.8, 'Neptunian', 'Neptunian', ''),   # +2.1 scatters off its relation, still a Neptune in size: no text
    ('GJ 3470 b', 13.9, 4.5, 'Neptunian', 'Neptunian', ''),
    ('WASP-43 b', 565.7, 10.4, 'Jovian', 'Jovian', ''),
    ('TrES-3 b', 607.0, 14.9, 'Jovian', 'Jovian', ''),
])
def test_radius_decides_the_look_and_flags_outliers(name, mass, radius, label, look, note):
    assert planet_class(mass_earth=mass)[0] == label
    assert system.radius_note(label, radius, mass) == (look, note)


def test_radius_note_leaves_boundaries_and_unknowns_alone():
    assert system.radius_note('Neptunian/Jovian boundary', 17.3, 140.0) == ('Neptunian/Jovian boundary', '')
    assert system.radius_note('Neptunian', np.nan, 50.0) == ('Neptunian', '')
    assert system.radius_note('rocky', 1.0, np.nan) == ('rocky', '')


def test_a_drawing_failure_prints_a_line_and_keeps_the_plot(monkeypatch, capsys):
    from matplotlib import pyplot as plt
    from firefly.plotting import density
    def boom(ax, d):
        raise RuntimeError('boom')
    monkeypatch.setattr(density, '_star_planet_inset', boom)
    fig, ax = plt.subplots()
    d = type('D', (), dict(t1=None, t4=None))
    density._annotate(ax, d)                                  # must not raise
    assert 'The star and planet inset was left out: boom' in capsys.readouterr().out
    plt.close(fig)
