"""Replay two independent sets of pointwise inequalities on the 13-site diamond."""
from fractions import Fraction as Q
from pathlib import Path
import json
import lzma
from verify import check
import labeled

def run():
    archive=Path(__file__).with_name('sx400.json.xz')
    table=json.loads(lzma.decompress(archive.read_bytes()))
    assert table['radius']==table['observed']==3
    assert (Q(table['lo']),Q(table['hi']))==(Q(2,5),Q(1601,4000))
    assert table['scale']==10**10 and table['units']==10**7
    b,g=check(table)
    assert (b,g)==labeled.run(archive)
    assert b==Q(4556171,10**7) and g==Q(-1572217837,2500000000)
    return b,g

if __name__=='__main__':run()
