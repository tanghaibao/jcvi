#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import pytest

from jcvi.algorithms.formula import calc_ldscore, spearmanr


@pytest.mark.parametrize(
    "a,b,expected",
    [
        ("AAA", "AAA", 0.0),
        ("AAB", "ABB", 0.25),
        ("AAB", "BBB", 0.0),
        ("AABB", "BBAA", 1.0),
    ],
)
def test_calc_ldscore(a: str, b: str, expected: float):
    assert calc_ldscore(a, b) == expected


@pytest.mark.parametrize("x,y", [((1, 1, 1), (1, 2, 3)), ((1, 2), (5, 5)), ((), ())])
def test_spearmanr_undefined(x, y):
    assert spearmanr(x, y) == 0
