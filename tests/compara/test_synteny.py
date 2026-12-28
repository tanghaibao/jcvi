#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import pytest


@pytest.mark.parametrize(
    "ia,ib,expected",
    [
        ((), (), "+"),
        ((1,), (2,), "+"),
        ((1, 2, 3), (4, 5, 6), "+"),
        ((3, 2), (1, 2), "-"),
        (list(range(10)), list(reversed(range(10))), "-"),
    ],
)
def test_get_orientation(ia, ib, expected):
    from jcvi.compara.synteny import get_orientation

    assert get_orientation(ia, ib) == expected


@pytest.mark.parametrize(
    "hintfile,bed_filenames",
    [
        ("grape.peach.last", ("grape.bed", "peach.bed")),
        ("./grape.peach.last", ("./grape.bed", "./peach.bed")),
        (
            "../../test/opt/grape.peach.last",
            ("../../test/opt/grape.bed", "../../test/opt/peach.bed"),
        ),
    ],
)
def test_get_bed_filenames(hintfile, bed_filenames):
    from types import SimpleNamespace
    from jcvi.compara.synteny import get_bed_filenames

    opts = SimpleNamespace()
    opts.qbed, opts.sbed = None, None
    assert get_bed_filenames(hintfile, None, opts) == bed_filenames


def test_process_blast_for_liftover(tmp_path):
    from jcvi.compara.synteny import process_blast_for_liftover
    from jcvi.formats.bed import Bed

    bed = tmp_path / "a.bed"
    bed.write_text(
        "".join(
            f"chr{c}\t{i * 100}\t{i * 100 + 50}\tg{c}{i}\n"
            for c in (1, 2)
            for i in range(5)
        )
    )
    order = Bed(str(bed)).order
    hit = "{}\t{}\t90\t100\t1\t0\t1\t100\t1\t100\t1e-50\t{}\n"
    blast = tmp_path / "a.b.last"
    blast.write_text(
        hit.format("g10", "g11", 50)  # anchor pair
        + hit.format("g10", "g11", 80)  # second HSP, ignored
        + hit.format("g12", "g13", 70)  # same chr pair, near anchor
        + hit.format("g12", "g13", 90)  # second HSP, ignored
        + hit.format("g20", "g10", 60)  # chr pair without anchors
    )

    accepted, all_hits, nblast = process_blast_for_liftover(
        str(blast), order, order, {("g10", "g11")}, {("chr1", "chr1")}, ostrip=False
    )
    assert nblast == 5
    assert accepted == {("g10", "g11"): "50"}
    assert list(all_hits) == [("chr1", "chr1")]
    assert all_hits[("chr1", "chr1")].tolist() == [[0, 1, 50], [2, 3, 70]]


def test_mcscan_self_comparison_keeps_all_blocks(tmp_path):
    from jcvi.compara.synteny import mcscan

    bed = tmp_path / "a.bed"
    bed.write_text(
        "".join(f"chr1\t{i * 100}\t{i * 100 + 50}\tg{i}\n" for i in range(30))
    )
    # Triplicated region: g0-g4, g10-g14 and g20-g24 all match each other
    blocks = [(0, 10), (10, 20), (0, 20)]
    anchors = tmp_path / "a.a.anchors"
    anchors.write_text(
        "".join(
            "###\n" + "".join(f"g{a + i}\tg{b + i}\t50\n" for i in range(5))
            for a, b in blocks
        )
    )
    outfile = tmp_path / "a.blocks"
    mcscan([str(bed), str(anchors), "--trackids", f"--outfile={outfile}"])

    rows = [row.split() for row in outfile.read_text().splitlines()]
    matches = {gene: {x for x in atoms if x != "."} for gene, *atoms in rows}
    for i in range(5):
        copies = {f"g{i}", f"g{i + 10}", f"g{i + 20}"}
        for gene in copies:
            assert matches[gene] == copies - {gene}

    tracks = (tmp_path / "a.blocks.tracks").read_text().splitlines()
    assert {x for row in tracks for x in row.split(",")} == {"0", "1", "2"}
