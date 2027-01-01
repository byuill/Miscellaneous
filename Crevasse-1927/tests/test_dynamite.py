import numpy as np
import pytest

import dynamite as D


def one(**change):
    n = len(D.MILES); v = dict(width=np.full((n, 1), 800.), bed=np.full((n, 1), -16.), n=np.full((n, 1), .022), gulf=np.zeros(1)); v.update(change); return v


def test_deep_uniform_flow_follows_manning():
    """On a bed sloping 20 cm a km, far from the Gulf, depth settles to (q n / sqrt(S)) ** 0.6."""
    s, q = 2e-4, 30000.; x = (D.MILES - D.MILES[0]) * D.MILE; v = one(bed=(-12. + s * x)[:, None]); h = D.level(v, q)[:, 0]; assert (h - v['bed'][:, 0])[-20:].mean() == pytest.approx((q / 800 * .022 / s ** .5) ** .6, rel=.01)


def test_taking_water_out_lowers_the_river_most_at_the_breach_and_less_upstream():
    v = one(); drop = D.level(v, 40000.) - D.level(v, 40000., [(D.CAERNARVON, 7000.)]); here, city, up = (D.at(drop, m)[0] for m in (D.CAERNARVON, D.NEW_ORLEANS, D.BATON_ROUGE)); assert here > city > up > 0


def test_the_flow_finder_gets_back_the_flow_it_was_given():
    v = one(); h = D.level(v, 41000.); q = D.solve(v, {D.NEW_ORLEANS: D.at(h, D.NEW_ORLEANS)}); assert q[0] == pytest.approx(41000., rel=.001)


def test_the_published_answer_passes_its_own_checks():
    import json
    o = json.loads((D.HERE / 'dynamite.json').read_text()); low, middle, high = o['test_1927']['new_orleans_predicted_ft']; assert low < 20.5 < high; a = o['test_1937_spillway_211k']['spillway_lowered_ft']; assert a[0] < 3.5 < a[2]; w = o['without_breach']; assert w['new_orleans_highest_ft'][0] > D.RECORD and w['new_orleans_from_donaldsonville_ft'][0] > D.RECORD
