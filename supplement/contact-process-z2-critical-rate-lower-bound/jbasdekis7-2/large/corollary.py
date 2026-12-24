"""Extract the signed source sums from a verified full-charge witness.

Run through replay.sh. A text log alone is insufficient evidence.
"""
from array import array
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import re
import struct
import sys

if not __debug__ or sys.byteorder != "little" or array("q").itemsize != 8:
    raise SystemExit("Use little-endian Python with assertions and 64-bit long long")

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / "meeting"))
from meeting.verify import check
from meeting.independent import run
from pair375.verify import verify as check_pair


def one(log, pattern):
    values = re.findall(pattern, log, re.MULTILINE)
    assert len(values) == 1, pattern
    return values[0]


def source(log, path):
    assert "Strictly negative upper sum verified" in log
    p, q, mass, charge, eligible, upper = map(int, one(log,
        r"^rate (\d+)/(\d+) mass (\d+) charge (\d+) two singleton hits (\d+) upper (-\d+)$"))
    assert 0 < p < q and upper < 0 and 0 <= eligible <= charge
    assert "raw charge " not in log
    weighted = int(one(log, r"^row mass (\d+) exterior mass \d+$"))
    layers = [(int(k), int(n)) for k, n in re.findall(
        r"^layer (\d+)\s+rows (\d+)\s", log, re.MULTILINE)]
    assert [k for k, _ in layers] == list(range(1, len(layers)+1))
    n = 1 + sum(size for _, size in layers)
    assert n > 2 and n-1 == int(one(log, r"^generated (\d+) nonempty shapes$"))
    shape = one(log, r"^Rate (\d+)/(\d+) maximum size (\d+) span (\d+) cutoff (\d+) scale (\d+) flags (\d+)$")
    rp, rq, maxk, span, cut, scale, flags = map(int, shape)
    assert (p, q) == (rp, rq) and scale == 1 << (scale.bit_length()-1)
    assert flags in (14, 62)
    digest = sha256()
    v = total = abs_total = abs_weighted = 0
    with path.open("rb") as f:
        expected = maxk, span, cut, n, p, q, scale.bit_length()-1, flags
        assert struct.unpack("<8i", f.read(32)) == expected
        empty = f.read(8)
        assert empty == bytes(8)
        digest.update(empty)
        for k, size in layers:
            while size:
                take = min(size, 2**15)
                data = f.read(8*take)
                assert len(data) == 8*take
                digest.update(data)
                values = array("q")
                values.frombytes(data)
                a, b = sum(values), sum(map(abs, values))
                total += a
                v += k*a
                abs_total += b
                abs_weighted += k*b
                size -= take
    assert digest.hexdigest() == one(log, r"^Signed numerators SHA-256 ([0-9a-f]{64})$")
    assert (mass, weighted) == (abs_total, abs_weighted)
    assert v > 0 and total > 0
    print("Signed sums", v, total)
    correction = Q(q*scale*eligible, 4)
    x = (q*scale*v+correction)/(correction-upper)
    assert x >= 1
    print("Susceptibility at", Q(p, q), "at most", x)
    return Q(p, q), x


def main():
    log, archive, table_name = sys.argv[1:]
    assert table_name in ("square.json", "wide.json", "c400.json", "sx400.json.xz", "orc400.json.xz")
    rate, x = source(Path(log).read_text(), Path(archive))
    check_pair()
    if table_name in ("sx400.json.xz", "orc400.json.xz"):
        from diamond import run as compare
        b, g = compare(table_name)
        lo, hi = Q(2, 5), Q(1601, 4000)
    else:
        table = json.loads((BASE/"meeting"/table_name).read_text())
        b, g = check(table)
        assert run(table_name) == (b, g)
        lo, hi = Q(table["lo"]), Q(table["hi"])
    assert max(lo, Q(7979, 20000)) <= rate <= Q(2, 5) and rate < hi
    j = b*x+g
    assert b > 0 and j > 1
    endpoint = min(hi, rate*j/(j-1))
    print("Upper bound on unique-intersection term", j)
    floor = int(endpoint*10**14)
    print("Lower endpoint", endpoint, "rounded down", f"{floor//10**14}.{floor%10**14:014d}")
    if rate == Q(3993, 10000) and table_name == "square.json":
        assert endpoint >= Q("0.39930092684597")
    if rate == Q(2, 5) and table_name == "sx400.json.xz":
        assert endpoint > Q(4001, 10000)
    if rate == Q(2, 5) and table_name == "orc400.json.xz":
        assert endpoint > Q("0.40010572446190")


if __name__ == "__main__":
    main()
