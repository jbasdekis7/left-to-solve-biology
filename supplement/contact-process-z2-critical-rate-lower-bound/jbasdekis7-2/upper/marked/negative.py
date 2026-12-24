"""Exercise both pair verifiers on invalid integer certificates."""
import argparse
import copy
import json
from fractions import Fraction
from pathlib import Path

import check as paircheck
import cross as paircross

def illegal_gain(data):
    data["gain"][0]=data["scale"]+1

def marked(data):
    data["R"][0][0][0]=data["scale"]

def vacuum(data):
    data["F"][0][0][0][0]=1

def invalid_basis(data):
    data["basis"][0][1][0]=10**9

def transfer(data):
    data["C"][1][1][0][0]=data["scale"]

def gauge(data):
    data["F"][1][1][0][0]+=data["scale"]

def lower_rate(data):
    data["rate"]=str(Fraction(data["rate"])-Fraction(1,1000))

def fewer_neighbors(data):
    pass

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path)
    parser.add_argument("--depth",type=int,default=2)
    args=parser.parse_args()
    source=json.loads(args.input.read_text())
    controls=[illegal_gain,marked,vacuum,invalid_basis,transfer,gauge,lower_rate]
    if args.depth>1:
        controls.append(fewer_neighbors)
    for change in controls:
        depth=args.depth-int(change is fewer_neighbors)
        for checker in [paircheck,paircross]:
            altered=copy.deepcopy(source)
            change(altered)
            try:
                checker.verify(altered,depth=depth)
            except ValueError as exc:
                print(change.__name__,checker.__name__,"rejected",exc.args[0],flush=True)
            else:
                raise RuntimeError("unexpected acceptance",change.__name__,checker.__name__)

if __name__=="__main__":
    main()
