#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import numpy as np


def test_consensus(tmp_path):
    from jcvi.apps.uclust import BASES, ClustStore, consensus

    # The first cluster has a single sequence, the second one has a consensus
    clusts = tmp_path / "sample.clustS"
    clusts.write_text(
        ">read1;size=5;\nACGTAC\n//\n//\n"
        ">read2;size=4;\nACGA\n>read3;size=3;\nACGA\n>CONSENS0\nACGA\n//\n//\n"
    )

    consensfile, _, idxfile = consensus([str(clusts), "--minlength=4"])

    with open(consensfile) as fp:
        assert fp.read().split() == [
            ">read1;size=5;",
            "ACGTAC",
            ">read2;size=7;",
            "ACGA",
        ]
    with open(idxfile) as fp:
        assert [row.split() for row in fp] == [
            [">read1;size=5;", "0", "6"],
            [">read2;size=7;", "6", "10"],
        ]

    store = ClustStore(consensfile)
    for name, seq, depth in (
        ("read1;size=5;", "ACGTAC", 5),
        ("read2;size=7;", "ACGA", 7),
    ):
        expected = np.zeros((len(seq), len(BASES)), dtype=int)
        for i, base in enumerate(seq):
            expected[i, BASES.index(base)] = depth
        assert np.array_equal(store[name], expected)
