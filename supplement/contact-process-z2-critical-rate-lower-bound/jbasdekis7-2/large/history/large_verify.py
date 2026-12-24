"""Replay a large square-lattice witness with independent edge enumeration.

The input file contains only a small dimensional header, signed integer
multipliers, and group masks. Rational coefficients are computed here.
"""
import argparse
from array import array
from fractions import Fraction
import hashlib
from math import ceil, lcm
from pathlib import Path
import resource
import struct
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent / 'verification'))
from blocksolve import block_solve
from verify import check_tail, kinetic_beta, nonnegative_increasing_convex, recovery_gain, tridiagonal


def parameters(rate, d, m, flags):
    """Return e, b, c for ordinary groups and beta,c' for singleton groups."""
    coupled = bool(flags & 3)
    tail = (flags & 3) == 2
    kinetic = bool(flags & 4)
    fan = 3 if coupled else 4
    theta = 1/(4+rate*(d+10)) if tail else 0
    p,q = rate.as_integer_ratio()
    u,v,C,T = block_solve(rate,2,d,m,fan=fan,feedback=coupled,theta=2*theta)
    g,Z = tridiagonal(p,q,3,d+4,m,fan,theta=theta)
    assert all(nonnegative_increasing_convex(z) for z in (u,v,g))
    if coupled:
        assert all(x >= y for x,y in zip(u,v))
    if tail:
        check_tail(rate,2,d,m,v,2*theta,2)
        check_tail(rate,2,d,m,g,theta,1)
    e,b,c = Fraction(u[0],T), Fraction(g[0],Z), Fraction(C,T)
    assert 0 < e <= c and 0 < b <= 1
    beta = kinetic_beta(rate,d,m,u,T) if kinetic else Fraction(1)
    correction = recovery_gain(rate,d,m,u,T) if kinetic and coupled else 0
    return e,b,c,beta,c+correction


def alternatives(rate, values, singletons, multiplicity, improvement):
    """The only dependence on v is the branch and a linear denominator term."""
    e,b,c,beta,cs = values
    if singletons:
        c = cs
    else:
        beta = Fraction(1)
    if improvement:
        b0 = b/(1-improvement*rate*b)
    else:
        b0 = b/(1+multiplicity*rate*b)
    assert 0 < b0 <= 1
    threshold = ceil((beta/c-2)/rate)
    z = rate*b0 if multiplicity else Fraction(0)

    def branch(use):
        x = (1-use)*beta/c+2*use
        y = rate*((1-use)*e/c+use)
        slope = rate*use
        assert x > 0 and y > 0 and z >= 0
        parts = (x,slope,y,z)
        unit = lcm(*(v.denominator for v in parts))
        return (unit,)+tuple(v.numerator*(unit//v.denominator) for v in parts)

    low,high = branch(b0),branch(0)
    def selected(valid):
        unit,base,slope,y,z = low if valid<threshold else high
        return unit,base+valid*slope,y,z
    return selected


def pack_row(params, n, scale):
    """Return ordinary [2][2], then singleton [3][9][3] rounded weights."""
    out = []
    for i,(unit,x,y,z) in enumerate(params):
        bottom = n*unit+x
        top = scale*unit
        indirect = scale*z
        if i<2:
            out.extend((top//bottom,indirect//bottom))
        else:
            direct = scale*y
            for t in range(9):
                out.extend((top//bottom,direct//bottom if t else 0,indirect//bottom))
                bottom += y
    return out


def send_table(pipe,rate,k,flags,scale):
    digest = hashlib.sha256()
    for d in range(4,4*k+1,2):
        for m in range(d+1):
            values = parameters(rate,d,m,flags)
            data = array('i')
            eta = 1/(4+rate*(d+10)) if (flags&3)==2 else 0
            improvement = 1-2*eta if flags&8 else 0
            choices = [alternatives(rate,values,singletons,s,improvement)
                       for singletons in (False,True)
                       for s in range(2+singletons)]
            for valid in range(d+1):
                param = [select(valid) for select in choices]
                for n in range((valid+3)//4,k+1):
                    data.extend(pack_row(param,n,scale))
            digest.update(data)
            pipe.write(data)
    print('Independent coefficient table SHA-256',digest.hexdigest(),flush=True)


def check(args):
    assert sys.byteorder == 'little' and array('i').itemsize == 4
    with args.snapshot.open('rb') as f:
        raw = f.read(32)
        K,span,cut,n,p,q,shift,flags = struct.unpack('<8i',raw)
        assert 3 <= K <= 16 and 2 <= span <= 12 and 0 < cut < 100000000
        if cut > 100:
            site, rest = divmod(cut, 10**6)
            diameter, maximum = divmod(rest, 10**4)
            assert site > 0 and diameter > 0 and maximum >= site*K
            print('Site and diameter weights',site,diameter,'budget',maximum,flush=True)
        else:
            assert cut >= 4*K
        assert 3 <= n <= 40000000 and 0 < p < q < 10000000
        assert 8 <= shift <= 20 and (flags in (30,62,126) or (0 <= flags < 16 and (flags&3) != 3))
        rate = Fraction(p,q)
        assert rate == args.rate
        print('Rate',rate,'maximum size',K,'span',span,'cutoff',cut,
              'scale',1<<shift,'flags',flags,flush=True)
        with subprocess.Popen([str(args.checker.resolve())],stdin=subprocess.PIPE) as proc:
            with proc.stdin as pipe:
                pipe.write(raw)
                if flags in (30,62,126):
                    from large_entry import send_entries
                    send_entries(pipe,rate,K,1<<shift,flow=(flags&32),memory=(flags&64))
                else:
                    send_table(pipe,rate,K,flags,1<<shift)
                digest = hashlib.sha256()
                remaining = 8*n
                while remaining:
                    part = f.read(min(remaining,1<<20))
                    assert part
                    digest.update(part)
                    pipe.write(part)
                    remaining -= len(part)
                print('Signed numerators SHA-256',digest.hexdigest(),flush=True)
                while part := f.read(1<<20):
                    pipe.write(part)
            status = proc.wait()
    print('Peak checker RSS in KiB',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    if status != 0:
        raise SystemExit(f'Verification failed with status {status}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot',type=Path,required=True)
    parser.add_argument('--rate',type=Fraction,required=True)
    parser.add_argument('--checker',type=Path,default=Path(__file__).with_name('large_audit'))
    check(parser.parse_args())
