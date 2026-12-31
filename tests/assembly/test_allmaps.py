import os.path as op
from jcvi.assembly.allmaps import path


def datafile(path: str) -> str:
    """Returns the path to a file in the designated test directory."""
    return op.join(op.dirname(__file__), "allmaps.py", path)


def test_weights():
    from jcvi.assembly.allmaps import Weights

    weightsfile = datafile("inputs/weights.txt")
    weights = Weights(weightsfile, ["JMMale", "JMFemale"])
    assert weights.maps == ["JMMale", "JMFemale"]

    weights = Weights(weightsfile, ["JMMale", "b"])
    assert weights.maps == ["JMMale", "JMFemale"]


def test_liftover():
    from jcvi.assembly.allmaps import liftover
    from ..config import compare_line_by_line

    chainfile = datafile("inputs/JM-2.chain")
    bedfile = datafile("inputs/JM-2.bed")
    liftedbedfile = "JM-2.lifted.bed"
    expected = datafile("references/JM-2.lifted.bed")
    liftover(chainfile, bedfile, liftedbedfile, unmapfile="unmapped", cstyle="l")
    compare_line_by_line(liftedbedfile, expected)


def test_path_single_position(tmp_path, monkeypatch):
    """
    Markers that share one physical position do not orient a scaffold, even if
    their genetic positions differ.
    https://github.com/tanghaibao/jcvi/issues/105
    """
    from jcvi.formats.agp import AGP

    # Map "a" has 3 scaffolds with 4 markers, and 2 markers at one site in s4
    markers = [
        (s, 1000 * (i + 1), 10 * k + (3 - i if s == "s2" else i))
        for k, s in enumerate(("s1", "s2", "s3"))
        for i in range(4)
    ]
    markers += [("s4", 2000, 40), ("s4", 2000, 44)]
    monkeypatch.chdir(tmp_path)
    with open("map.bed", "w") as fw:
        for s, pos, cm in markers:
            print(s, pos - 1, pos, f"a-1:{cm}", f"{s}:{pos}", sep="\t", file=fw)
    with open("scaffolds.fasta", "w") as fw:
        for s in ("s1", "s2", "s3", "s4"):
            print(f">{s}\n{'ACGT' * 1500}", file=fw)
    with open("weights.txt", "w") as fw:
        print("a 1", file=fw)

    path(["map.bed", "scaffolds.fasta", "--noplot", "--ngen=50", "--cpus=1"])
    agp = AGP("map.chr.agp")
    oo = {x.component_id: x.orientation for x in agp if not x.is_gap}
    assert oo == {"s1": "+", "s2": "-", "s3": "+", "s4": "?"}


def test_path(tmp_path):
    import shutil

    bedfile = str(tmp_path / "JM-2.bed")
    shutil.copy(datafile("inputs/JM-2.bed"), bedfile)
    fastafile = datafile("inputs/scaffolds.fasta.gz")
    weightsfile = datafile("inputs/weights.txt")
    path(
        [
            bedfile,
            fastafile,
            "-w",
            weightsfile,
        ]
    )
    assert op.exists("chr23.pdf")
