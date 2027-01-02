#!/usr/bin/env python3
# -*- coding:utf-8 -*-
#
# test_dotplot.py
# graphics
#
# Created by Haibao Tang on 06/19/21
# Copyright © 2021 Haibao Tang. All rights reserved.
#


def test_downsample():
    from random import random
    from jcvi.graphics.dotplot import downsample

    lots_of_data = [random() for _ in range(20000)]
    assert len(lots_of_data) == 20000
    assert len(downsample(lots_of_data)) == 10000
    assert len(downsample(lots_of_data, 5000)) == 5000

    few_data = [random() for _ in range(10)]
    assert len(few_data) == 10
    assert len(downsample(few_data)) == 10
    assert len(downsample(few_data, 1)) == 1


def test_synteny_boxes(tmp_path, monkeypatch):
    from jcvi.graphics import dotplot

    monkeypatch.chdir(tmp_path)
    for pf in "ab":
        with open(f"{pf}.bed", "w") as fw:
            for i in range(80):
                print(f"chr{i // 40 + 1}", i, i + 1, f"{pf}{i}", sep="\t", file=fw)
    # One run of matches that crosses from chr1 to chr2 in both genomes
    with open("a.b.anchors", "w") as fw:
        for i in range(30, 50):
            print(f"a{i}", f"b{i}", 100, sep="\t", file=fw)

    boxes = []
    draw_box = dotplot.draw_box
    monkeypatch.setattr(
        dotplot, "draw_box", lambda c, ax: (boxes.extend(c), draw_box(c, ax))
    )
    dotplot.dotplot_main(["a.b.anchors", "--synteny", "--notex", "--format=png"])
    dotplot.plt.close("all")
    assert [(c[0][:2], c[-1][:2]) for c in boxes] == [
        ((30, 30), (39, 39)),
        ((40, 40), (49, 49)),
    ]
