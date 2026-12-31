#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import os
import os.path as op
import tempfile

import pytest

from jcvi.formats.bed import merge
from jcvi.graphics.synteny import Layout, LayoutLine, main as synteny_main
from jcvi.utils.validator import ValidationError


@pytest.mark.parametrize(
    "row,delimiter",
    [
        ("0.5, 0.6,        0, center,    top,      ,     1,       grape Chr1", ","),
        (
            "0.5, 0.4,        0, leftalign, center, #fc8d62,     1, peach scaffold_1",
            ",",
        ),
        ("0.5, 0.6, 0, left, center, g", ","),
        ("0.25, 0.7, 45, center, center, m", ","),
    ],
)
def test_valid_layoutline(row, delimiter):
    assert LayoutLine(row, delimiter) is not None


@pytest.mark.parametrize(
    "row,delimiter,error",
    [
        (
            "0.5, 0.6,        0, center,    top,      ,     1,       grape Chr1",
            ".",
            ValueError,
        ),
        (
            "0.5, 0.4,        0, topalign, center, #fc8d62,     1, peach scaffold_1",
            ",",
            ValidationError,
        ),
        ("0.5, 0.6, 0, left, rightalign, g", ",", ValidationError),
        ("1.5, 0.7, 45, center, center, m", ",", ValidationError),
    ],
)
def test_invalid_layoutline(row, delimiter, error):
    with pytest.raises(error):
        _ = LayoutLine(row, delimiter)


def test_main(copy_data):
    copy_data(op.join(op.dirname(__file__), "data"))

    merge(["grape.bed", "peach.bed", "-o", "grape_peach.bed"])
    image_name = synteny_main(["blocks", "grape_peach.bed", "blocks.layout"])
    assert op.exists(image_name)


def test_layout_with_blank_lines():
    """Test that Layout handles blank lines in the layout file gracefully."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".layout", delete=False) as f:
        f.write("# x,y,rotation,ha,va,color\n")
        f.write("\n")
        f.write("0.5, 0.6, 0, left, center, m\n")
        f.write("\n")
        f.write("0.5, 0.4, 0, left, center, k\n")
        tmpfile = f.name

    try:
        layout = Layout(tmpfile)
        assert len(layout) == 2
        assert layout[0].color == "m"
        assert layout[1].color == "k"
    finally:
        os.unlink(tmpfile)


TRACKS = "0.5, 0.6, 0, left, center, m\n0.5, 0.4, 0, left, center, k\n"


@pytest.mark.parametrize(
    "text",
    [
        TRACKS + "e, 0, 1\n",
        "\n" + TRACKS + "\n  \t\ne, 0, 1\n\n",  # blank lines
        "# x, y\n" + TRACKS + "   # edges\ne, 0, 1\n",  # comments
        TRACKS.replace(", ", ",\t ") + "\te,0 ,\t1\n",  # mixed tabs and spaces
        TRACKS.replace("m\n", "m, , , \n") + "e, 0, 1, , \n",  # empty fields
        "e, 0, 1\n" + TRACKS,  # edges before tracks
        TRACKS.replace("\n", "\r\n") + "e, 0, 1\r\n",
    ],
)
def test_layout_format(tmp_path, text):
    layoutfile = tmp_path / "blocks.layout"
    layoutfile.write_bytes(text.encode())
    layout = Layout(str(layoutfile))
    assert [(x.x, x.y, x.color, x.ratio) for x in layout] == [
        (0.5, 0.6, "m", 1),
        (0.5, 0.4, "k", 1),
    ]
    assert [x.label_fontsize for x in layout] == [10, 10]
    assert layout.edges == [(0, 1, None, None)]


def test_layout_label_and_edge_options(tmp_path):
    layoutfile = tmp_path / "blocks.layout"
    layoutfile.write_text(
        "*0.5, 0.6, 0, left, center, , 2, grape Chr1, 8\n"
        "0.5, 0.4, 0, left, center, k\n"
        "e, 0, 1, #fc8d62, above\n"
    )
    layout = Layout(str(layoutfile))
    assert (layout[0].hidden, layout[1].hidden) == (True, False)
    assert (layout[0].ratio, layout[0].label_fontsize) == (2, 8)
    assert layout[0].label == "grape Chr1"  # spaces within a field are kept
    assert layout[0].color  # assigned when empty
    assert layout.edges == [(0, 1, "#fc8d62", "above")]


@pytest.mark.parametrize(
    "row,error,match",
    [
        ("0.5\t0.2\t0\tleft\tcenter\tg", ValueError, "6 columns separated by `,`"),
        ("0.5, 0.2, 0, left, center", ValueError, "6 columns"),
        (", 0.2, 0, left, center, g", ValueError, "could not convert"),
        ("0.5, 0.2, 0, left, middle, g", ValidationError, "VerticalAlignment"),
        ("e, 0", ValueError, "3 columns"),
        ("e\t0\t1", ValueError, "3 columns separated by `,`"),
        ("edge, 0, 1", ValueError, "3 columns"),
        ("e, 0, x", ValueError, "invalid literal"),
        ("e, 0, 2", ValueError, "0-1"),
        ("e, -1, 0", ValueError, "0-1"),
    ],
)
def test_layout_invalid_line(tmp_path, row, error, match):
    layoutfile = tmp_path / "blocks.layout"
    layoutfile.write_text("# comment\n\n" + TRACKS + row + "\n")
    with pytest.raises(error, match=match) as e:
        Layout(str(layoutfile))
    # The offending line is always named
    assert f"line 5 of `{layoutfile}`" in str(e.value)


@pytest.mark.parametrize("rotation", [0, 180])
def test_main_genelabels(copy_data, rotation):
    from jcvi.graphics.base import plt

    copy_data(op.join(op.dirname(__file__), "data"))
    merge(["grape.bed", "peach.bed", "-o", "grape_peach.bed"])
    with open("blocks.layout") as fp:
        layout = fp.read().replace("0.6,        0,", f"0.6, {rotation},")
    with open("rotated.layout", "w") as fw:
        fw.write(layout)

    # https://github.com/tanghaibao/jcvi/issues/558, labels need no size option
    gene = "GSVIVT01012261001"  # first gene of the grape track
    synteny_main(
        ["blocks", "grape_peach.bed", "rotated.layout", f"--genelabels={gene}"]
        + ["--genelabelrotation=0", "--notex"]
    )
    (label,) = [t for t in plt.gcf().axes[0].texts if t.get_text() == gene]
    plt.close("all")
    # Labels follow the gene when its track is rotated
    assert (label.get_position()[0] > 0.5) == (rotation == 180)

    # An explicit size of 0 still hides labels
    synteny_main(
        ["blocks", "grape_peach.bed", "rotated.layout", f"--genelabels={gene}"]
        + ["--genelabelsize=0", "--notex"]
    )
    assert gene not in [t.get_text() for t in plt.gcf().axes[0].texts]
    plt.close("all")
