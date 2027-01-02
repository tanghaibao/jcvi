import os.path as op

import pytest

from jcvi.formats.bed import BedLine, filter, summary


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


def test_filter_minscore_decimal_score(tmp_path):
    bedfile = tmp_path / "in.bed"
    bedfile.write_text("chr1\t0\t10\ta\t54.7\t+\nchr1\t0\t10\tb\t55.5\t+\n")
    outfile = tmp_path / "out.bed"
    filter([str(bedfile), "--minscore", "55", "-o", str(outfile)])
    assert outfile.read_text() == "chr1\t0\t10\tb\t55.5\t+\n"
