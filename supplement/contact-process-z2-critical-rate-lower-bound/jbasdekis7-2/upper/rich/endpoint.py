"""Direct full integer check at a second rational rate."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

verify = run_path(str(Path(__file__).with_name("rich505_compact.py")))["verify_upper"]
rate = Fraction(27082802293063583657626199629121592817886595108986337040449344260289519,
                53629342497206323571766782897155085515946717951885073041195866941064456)
survival = Fraction(2557534105343522558574649445121,
                    10000000000000000000000000000000)
checked = verify(rate.numerator,rate.denominator)
if not (checked["survival"] == survival and checked["rate"] == rate
        and checked["pairings"] == 82908808 and rate < Fraction("0.50499970784603")):
    raise ValueError("Certificate mismatch")
print(checked)
print("Critical rate at most 0.50499970784603")
