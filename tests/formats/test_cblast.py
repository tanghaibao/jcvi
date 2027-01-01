#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import pickle
import unittest
from importlib import import_module

import pytest


class TestCblast(unittest.TestCase):
    """Test formats.cblast - BLAST parsing"""

    def setUp(self):
        from jcvi.formats.cblast import BlastLine

        # Test parser
        self.b = BlastLine(
            "Os09g11510	Os08g13650	92.31	39	3	0	2273	2311	3237	3199	0.001	54.0"
        )

    def test_getters(self):
        assert self.b.query == "Os09g11510"
        assert self.b.hitlen == 39

    def test_setters(self):
        # Test setters
        self.b.query = "At5g54690"
        self.b.hitlen = 1234
        assert str(self.b).startswith("At5g54690")
        assert self.b.hitlen == 1234

    def test_swap(self):
        query, subject = self.b.query, self.b.subject
        self.b.query, self.b.subject = subject, query
        assert str(self.b).startswith("Os08g13650")

    def test_str_keeps_score(self):
        from jcvi.formats.cblast import BlastLine

        for score in (0.04, 9.87, 54.0, 1234.5, 1234567.0):
            b = BlastLine(
                f"q\ts\t92.31\t39\t3\t0\t2273\t2311\t3237\t3199\t0.001\t{score}"
            )
            assert BlastLine(str(b)).score == pytest.approx(score)

    def test_long_names(self):
        from jcvi.formats.cblast import BlastLine

        for size in (127, 128, 600):
            query, subject = "q" * size, "s" * size
            b = BlastLine(
                f"{query}\t{subject}\t92.31\t39\t3\t0\t2273\t2311\t3199\t3237\t0.001\t54.0"
            )
            assert (b.query, b.subject, b.hitlen) == (query, subject, 39)
            assert str(b).split("\t")[:2] == [query, subject]
            assert str(b.swapped).split("\t")[:2] == [subject, query]
            assert b.bedline.startswith(f"{subject}\t3198\t3237\t{query}:2273-2311\t")
            b.query, b.subject = subject, query
            assert (b.query, b.subject, b.hitlen) == (subject, query, 39)

    def test_pickle(self):
        b = pickle.loads(pickle.dumps(self.b))
        assert str(b) == str(self.b)
        assert b.orientation == self.b.orientation


@pytest.mark.parametrize("module", ["cblast", "pyblast"])
@pytest.mark.parametrize(
    "coords,expected,orientation",
    [
        ("10 20 30 40", "10 20 30 40", "+"),
        ("10 20 40 30", "10 20 40 30", "-"),
        ("20 10 30 40", "10 20 40 30", "-"),
        ("20 10 40 30", "10 20 30 40", "+"),
    ],
)
def test_orientation(module, coords, expected, orientation):
    BlastLine = import_module(f"jcvi.formats.{module}").BlastLine

    fields = ["q", "s", "92.31", "39", "3", "0", *coords.split(), "0.001", "54.0"]
    b = BlastLine("\t".join(fields))
    assert b.orientation == orientation
    assert (b.qstart, b.qstop, b.sstart, b.sstop) == (10, 20, 30, 40)
    assert str(b).split("\t")[6:10] == expected.split()
    assert BlastLine(str(b)).orientation == orientation
    assert b.swapped.orientation == orientation
    assert str(b.swapped.swapped).split("\t")[6:10] == expected.split()
    assert b.bedline.split("\t")[-1] == orientation


@pytest.mark.parametrize("module", ["cblast", "pyblast"])
@pytest.mark.parametrize("score", [0.04, 9.87, 54.0, 1234.5, 1234567.0])
def test_bedline_keeps_score(module, score):
    BlastLine = import_module(f"jcvi.formats.{module}").BlastLine

    b = BlastLine(f"q\ts\t92.31\t39\t3\t0\t2273\t2311\t3237\t3199\t0.001\t{score}")
    assert float(b.bedline.split("\t")[4]) == pytest.approx(score)
