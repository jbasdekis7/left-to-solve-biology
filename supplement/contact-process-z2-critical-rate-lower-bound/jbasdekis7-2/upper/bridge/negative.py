"""Exercise both pair verifiers on invalid integer certificates."""
import argparse
import copy
import json
from fractions import Fraction
from pathlib import Path

import quickcheck as paircheck
import cross as paircross

def vacuum_six(data):
    data['six'].append([0]*11+[1])

def bad_power(data):
    data['six'][0][2]=2

def amplify_six(data):
    data['six'].append([1,1,0,1,0,1,0,1,0,1,0,data['scale']])

def shift(data):
    data["D"][0][1][1][0][1][0]+=data["scale"]

def vacshift(data):
    data["D"][0][0][0][0][0][0]=1

def reflected(data):
    data["D"][1][1][1][0][1][0]+=data["scale"]

def reflected_vacuum(data):
    data["D"][1][0][0][0][0][0]=1

def first_lag(data):
    data["U"][0][1][1][0][1][0][1][0]+=data["scale"]

def backward_lag(data):
    data["U"][1][1][1][0][1][0][1][0]+=data["scale"]

def vacuum_lag(data):
    data["U"][0][0][0][0][0][0][0][0]=1

def marked(data):
    data["R"][0][0][0][0]=data["scale"]

def vacuum(data):
    data["F"][0][0][0][0]=1

def invalid_basis(data):
    data["basis"][0][1][0]=10**9

def transfer(data):
    data["C"][1][1][0][0]=data["scale"]

def gauge(data):
    data["F"][1][1][0][0]+=data["scale"]

def lower_rate(data):
    data["rate"]=str(Fraction(data["rate"])-Fraction(1,100))

def fewer_neighbors(data):
    pass

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path)
    parser.add_argument("--depth",type=int,default=2)
    args=parser.parse_args()
    source=json.loads(args.input.read_text())
    controls=[vacuum_six,bad_power,amplify_six,first_lag,backward_lag,vacuum_lag,shift,vacshift,reflected,reflected_vacuum,marked,vacuum,invalid_basis,transfer,gauge,lower_rate]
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
