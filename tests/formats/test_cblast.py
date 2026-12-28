#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import unittest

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
