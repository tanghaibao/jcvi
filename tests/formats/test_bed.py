import os.path as op

import pytest

from jcvi.formats.bed import BedLine, summary


class _Sizes:
    def get_size(self, seqid):
        return {"chr1": 100}[seqid]


@pytest.mark.parametrize(
    "strand, expected", [("+", "-"), ("-", "+"), (".", "."), (None, None)]
)
def test_bedline_reverse_complement(strand, expected):
    line = "chr1\t9\t20\tgene1"
    if strand is not None:
        line += f"\t0\t{strand}"
    b = BedLine(line)
    b.reverse_complement(_Sizes())
    assert (b.start, b.end, b.strand) == (81, 91, expected)
    expected_line = "chr1\t80\t91\tgene1"
    if expected is not None:
        expected_line += f"\t0\t{expected}"
    assert str(b) == expected_line


def test_summary():
    data_dir = op.join(op.dirname(__file__), "data")
    summary([op.join(data_dir, "custom.bed")])
