import pytest

from jcvi.formats.psl import PslLine

PSL_ROWS = [
    "59\t9\t0\t0\t1\t823\t1\t96\t+-\tFS_CONTIG_48080_1\t1955\t171\t1062\t"
    "Chr06\t59942485\t47162263\t47163036\t2\t44,24,\t171,1038,\t"
    "59942422,59942427,",
    "120\t0\t0\t0\t0\t0\t0\t0\t-\tq1\t200\t10\t130\tt1\t5000\t300\t420\t"
    "2\t60,60,\t70,130,\t300,360,",
]


@pytest.mark.parametrize("row", PSL_ROWS, ids=["translated", "single_strand"])
def test_psl_line_str_round_trip(row):
    p = PslLine(row)
    assert str(p) == row
    q = PslLine(str(p))
    assert (q.qstrand, q.strand) == (p.qstrand, p.strand)
    assert q.blockSizes == p.blockSizes
    assert q.qStarts == p.qStarts
    assert q.tStarts == p.tStarts
