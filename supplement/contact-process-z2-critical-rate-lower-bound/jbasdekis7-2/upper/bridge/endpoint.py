"""Direct full integer check at the rate 2499999/5000000, below one half."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

verify = run_path(str(Path(__file__).with_name("bridge500_compact.py")))["verify_upper"]
rate = Fraction(2499999, 5000000)
survival = Fraction(3105996594721157467156305952809,
                    12500000000000000000000000000000)
checked = verify(rate.numerator, rate.denominator)
if not (checked["survival"] == survival and checked["rate"] == rate
        and checked["pairings"] == 108244735 and rate < Fraction(1, 2)):
    raise ValueError("Certificate mismatch")
print(checked)
print("Critical rate at most 0.4999998")
