"""Check two 13-site inequalities, both by orbits and by labeled states."""
from fractions import Fraction as Q
from pathlib import Path
import json
import lzma
import sys
from verify import check
import labeled


EXPECTED = {
    "sx400.json.xz": (Q(4556171, 10**7), Q(-1572217837, 2500000000)),
    "orc400.json.xz": (Q(546939, 1250000), Q(-3626987427, 5000000000)),
}


def run(name="sx400.json.xz"):
    if not __debug__ or name not in EXPECTED:
        raise SystemExit("Use assertions and a named diamond table")
    archive = Path(__file__).with_name(name)
    table = json.loads(lzma.decompress(archive.read_bytes()))
    assert table["radius"] == table["observed"] == 3
    assert (Q(table["lo"]), Q(table["hi"])) == (Q(2, 5), Q(1601, 4000))
    assert table["scale"] == 10**10 and table["units"] == 10**7
    b, g = check(table)
    assert (b, g) == labeled.run(archive)
    assert (b, g) == EXPECTED[name]
    return b, g


if __name__ == "__main__":
    run(*sys.argv[1:])
