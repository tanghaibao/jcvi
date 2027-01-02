import pytest

from jcvi.formats.psl import PslLine, gff

PSL_ROWS = [
    "59\t9\t0\t0\t1\t823\t1\t96\t+-\tFS_CONTIG_48080_1\t1955\t171\t1062\t"
    "Chr06\t59942485\t47162263\t47163036\t2\t44,24,\t171,1038,\t"
    "12779449,12780198,",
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


def test_psl_line_swap():
    # Same alignment as PSL_ROWS[0] with query and target exchanged
    swapped = (
        "59\t9\t0\t0\t1\t96\t1\t823\t-+\tChr06\t59942485\t47162263\t"
        "47163036\tFS_CONTIG_48080_1\t1955\t171\t1062\t2\t44,24,\t"
        "12779449,12780198,\t171,1038,"
    )
    p = PslLine(PSL_ROWS[0])
    p.swap()
    assert str(p) == swapped
    p.swap()
    assert str(p) == PSL_ROWS[0]


def test_psl_line_swap_single_minus():
    # kent pslSwap reverse-complements the blocks of a single "-" row
    swapped = (
        "120\t0\t0\t0\t0\t0\t0\t0\t-\tt1\t5000\t300\t420\tq1\t200\t10\t130\t"
        "2\t60,60,\t4580,4640,\t10,70,"
    )
    p = PslLine(PSL_ROWS[1])
    p.swap()
    assert str(p) == swapped
    p.swap()
    assert str(p) == PSL_ROWS[1]


def test_psl_line_swap_pct_id():
    row = (
        "100\t0\t0\t0\t0\t0\t2\t50\t+\tq1\t200\t0\t100\tt1\t5000\t"
        "300\t450\t3\t30,30,40,\t0,30,60,\t300,350,410,"
    )
    p = PslLine(row)
    p.swap()
    # pct_id counts query gaps only: 1000 * (2 + round(3 * log(1 + 50))) / 100
    assert p.pct_id() == pytest.approx(86.0)


def _gff_match_parts(tmp_path, row, *args):
    pslfile, gfffile = tmp_path / "in.psl", tmp_path / "out.gff"
    pslfile.write_text(row + "\n")
    gff([str(pslfile), "--outfile", str(gfffile), *args])
    rows = [x.split("\t") for x in gfffile.read_text().splitlines()[1:]]
    return [
        (r[0], int(r[3]), int(r[4]), r[6], r[8].split("Target=")[1])
        for r in rows
        if r[2] == "match_part"
    ]


@pytest.mark.parametrize(
    "row, expected",
    [
        (
            PSL_ROWS[0],
            [
                ("FS_CONTIG_48080_1", 172, 215, "-", "Chr06 47162993 47163036"),
                ("FS_CONTIG_48080_1", 1039, 1062, "-", "Chr06 47162264 47162287"),
            ],
        ),
        (
            PSL_ROWS[1],
            [
                ("q1", 11, 70, "-", "t1 361 420"),
                ("q1", 71, 130, "-", "t1 301 360"),
            ],
        ),
    ],
    ids=["translated", "single_strand"],
)
def test_psl_gff_swap(tmp_path, row, expected):
    assert _gff_match_parts(tmp_path, row, "--swap") == expected
    # Without --swap, the same blocks come out with the two sides exchanged
    unswapped = _gff_match_parts(tmp_path, row)
    assert sorted(unswapped) == sorted(
        (
            t.split()[0],
            int(t.split()[1]),
            int(t.split()[2]),
            strand,
            f"{name} {start} {end}",
        )
        for name, start, end, strand, t in expected
    )


@pytest.mark.parametrize(
    "row, expected",
    [
        (PSL_ROWS[0], "- 47162263 47163036 2 24,44 0,729"),
        (PSL_ROWS[1], "- 300 420 2 60,60 0,60"),
        # Protein query, its block sizes are in amino acids
        (
            "50\t0\t0\t0\t0\t0\t1\t100\t+-\tp1\t50\t0\t50\tt1\t1000\t"
            "200\t450\t2\t20,30,\t0,20,\t550,710,",
            "- 200 450 2 90,60 0,190",
        ),
    ],
    ids=["translated", "single_strand", "protein"],
)
def test_psl_bed12line(row, expected):
    atoms = PslLine(row).bed12line.split("\t")
    assert " ".join(atoms[5:8] + atoms[9:]) == expected
