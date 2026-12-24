"""Direct full integer check at a second rational rate."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

verify = run_path(str(Path(__file__).with_name("shape507_compact.py")))["verify_upper"]
rate = Fraction(216351038881735312844335117785076950463750000000000000,
                426307639092730812274376673148170887020126460000078483)
survival = Fraction(3227221512296853336766224517999,
                    12500000000000000000000000000000)
checked = verify(rate.numerator,rate.denominator)
if not (checked["survival"] == survival and checked["rate"] == rate
        and checked["pairings"] == 82908808 and rate < Fraction("0.50749979367524")):
    raise ValueError("Certificate mismatch")
print(checked)
print("Critical rate at most 0.50749979367524")
