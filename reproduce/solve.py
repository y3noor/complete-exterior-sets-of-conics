#!/usr/bin/env python3
"""Exact exhaustive verification of finite cases of the BSW conjecture.

Python 3.10+; standard library only. No random sampling, symmetry assumption,
external solver, floating-point field arithmetic, or conjecture-based pruning.

Examples:
  python3 solve.py --q 43 47 243 343 --output results.json
  python3 solve.py --bound 343 --controls --output verification_results.json

Extension-field labels are base-p encodings of polynomial coefficients,
not residue classes modulo q. Every leaf is rechecked against the original
condition for every ordered pair (x,y).
"""
import argparse
import hashlib
import itertools
import json
from math import isqrt
from pathlib import Path
import platform
import time


def prime_power(q):
    """Return (p,h) for q=p**h, p prime; reject other integers."""
    if q < 3 or q % 2 == 0:
        raise ValueError('q must be an odd prime power')
    p = next((d for d in range(3, isqrt(q)+1, 2) if q % d == 0), q)
    h, remaining = 0, q
    while remaining % p == 0:
        h += 1
        remaining //= p
    if remaining != 1:
        raise ValueError(f'{q} is not a prime power')
    return p,h


def digits(value, p, length):
    result = []
    for _ in range(length):
        result.append(value % p)
        value //= p
    return result


def polynomial_remainder(f, g, p):
    """Coefficients are low-degree first; g is monic."""
    r = list(f)
    while r and r[-1] == 0:
        r.pop()
    while len(r) >= len(g):
        shift, coefficient = len(r)-len(g), r[-1]
        for j,value in enumerate(g):
            r[shift+j] = (r[shift+j]-coefficient*value) % p
        while r and r[-1] == 0:
            r.pop()
    return r


def irreducible(f, p):
    """A reducible degree-h polynomial has a monic factor of degree <=h/2."""
    h = len(f)-1
    for degree in range(1, h//2+1):
        for lower in itertools.product(range(p), repeat=degree):
            if not polynomial_remainder(f, [*lower,1], p):
                return False
    return True


class FiniteField:
    def __init__(self, q):
        self.q = q
        self.p,self.h = prime_power(q)
        p,h = self.p,self.h
        if h == 1:
            self.modulus = None
            self.sub = [[(a-b) % p for b in range(q)] for a in range(q)]
            self.mul = [[a*b % p for b in range(q)] for a in range(q)]
        else:
            self.modulus = next(
                digits(label,p,h)+[1] for label in range(1,q)
                if label % p and irreducible(digits(label,p,h)+[1],p)
            )
            coefficients = [digits(a,p,h) for a in range(q)]
            powers = [p**i for i in range(h)]
            self.sub = [[sum(((coefficients[a][i]-coefficients[b][i]) % p)
                                 * powers[i] for i in range(h))
                         for b in range(q)] for a in range(q)]
            self.mul = [[0]*q for _ in range(q)]
            for a in range(q):
                for b in range(a,q):
                    product = [0]*(2*h-1)
                    for i,av in enumerate(coefficients[a]):
                        for j,bv in enumerate(coefficients[b]):
                            product[i+j] = (product[i+j]+av*bv) % p
                    r = polynomial_remainder(product,self.modulus,p)
                    value = sum(v*powers[i] for i,v in enumerate(r))
                    self.mul[a][b] = self.mul[b][a] = value
        squares = {self.mul[x][x] for x in range(1,q)}
        self.chi = [0]+[1 if x in squares else -1 for x in range(1,q)]
        if len(squares) != (q-1)//2:
            raise RuntimeError('Incorrect square-class cardinality')
        self.inverse = [0]+[self.mul[a].index(1) for a in range(1,q)]
        for a in range(1,q):
            if self.power(a,q-1) != 1:
                raise RuntimeError('Field Fermat check failed')
            expected = 1 if self.power(a,(q-1)//2) == 1 else -1
            if self.chi[a] != expected:
                raise RuntimeError('Euler criterion disagrees with square enumeration')
        self.A = [x for x in range(1,q) if self.chi[x] == 1]
        self.B = [x for x in range(1,q) if self.chi[x] == -1]

    def power(self, a, exponent):
        result = 1
        while exponent:
            if exponent & 1:
                result = self.mul[result][a]
            a = self.mul[a][a]
            exponent >>= 1
        return result


def check_original(field, mapping):
    """Direct original-hypothesis check, independent of search masks."""
    q,chi,sub,mul = field.q,field.chi,field.sub,field.mul
    if set(mapping) != set(range(1,q)):
        raise RuntimeError('Incomplete mapping')
    for x in range(1,q):
        if mapping.get(mapping[x]) != x or chi[mapping[x]] != -chi[x]:
            raise RuntimeError('Invalid involution or square-class pairing')
        for y in range(1,q):
            if y == x or y == mapping[x]:
                continue
            factors = (sub[x][y],sub[x][mapping[y]],
                       sub[mapping[x]][y],sub[mapping[x]][mapping[y]])
            product = 1
            for factor in factors:
                product = mul[product][factor]
            if chi[product] != -1:
                raise RuntimeError('Original four-factor condition failed')


def enumerate_maps(q):
    start = time.perf_counter()
    field = FiniteField(q)
    A,B,chi,sub,mul = field.A,field.B,field.chi,field.sub,field.mul
    m = len(A)
    # Exact multiplicativity reduces each compatibility row to two bitsets.
    compatibility = []
    for a in A:
        for b in B:
            plus,minus = 0,0
            for j,d in enumerate(B):
                sign = chi[sub[a][d]]*chi[sub[b][d]]
                if sign == 1:
                    plus |= 1 << j
                elif sign == -1:
                    minus |= 1 << j
            row = []
            for c in A:
                sign = chi[sub[a][c]]*chi[sub[b][c]]
                row.append(minus if sign == 1 else plus if sign == -1 else 0)
            compatibility.append(row)
    built = time.perf_counter()
    nodes = [0]*(m+1)
    prunes = {'empty_domain':0,'insufficient_union':0}
    chosen = [-1]*m
    solutions,standard_parameters,nonstandard = [],[],[]

    def search(domains, depth):
        nodes[depth] += 1
        if not domains:
            assignment = [B[j] for j in chosen]
            mapping = {}
            for a,b in zip(A,assignment):
                mapping[a],mapping[b] = b,a
            check_original(field,mapping)
            products = {mul[a][b] for a,b in zip(A,assignment)}
            solutions.append(assignment)
            if len(products) == 1:
                standard_parameters.append(next(iter(products)))
            else:
                nonstandard.append(assignment)
            return
        # Deterministic minimum remaining values; ties use A's order.
        i,bits = min(domains,key=lambda pair:pair[1].bit_count())
        rest = [(r,s) for r,s in domains if r != i]
        while bits:
            bit = bits & -bits
            bits ^= bit
            j = bit.bit_length()-1
            masks = compatibility[i*m+j]
            new_domains,union = [],0
            for r,s in rest:
                new = s & masks[r]
                if not new:
                    prunes['empty_domain'] += 1
                    break
                new_domains.append((r,new))
                union |= new
            else:
                # Necessary injectivity condition, not an assumption of BSW.
                if union.bit_count() < len(rest):
                    prunes['insufficient_union'] += 1
                    continue
                chosen[i] = j
                search(new_domains,depth+1)

    search([(i,(1<<m)-1) for i in range(m)],0)
    if sorted(standard_parameters) != B:
        raise RuntimeError('Inversion family was not enumerated exactly once')
    canonical = json.dumps(sorted(solutions),separators=(',',':')).encode()
    return {
        'q':q,'p':field.p,'h':field.h,'modulus_low_to_high':field.modulus,
        'square_labels':A,'nonsquare_labels':B,
        'admissible_maps':len(solutions),'standard_maps':len(standard_parameters),
        'nonstandard_maps':len(nonstandard),
        'standard_parameters':sorted(standard_parameters),
        'nodes':sum(nodes),'nodes_by_depth':nodes,'prunes':prunes,
        'solution_sha256':hashlib.sha256(canonical).hexdigest(),
        'all_solutions_on_squares':sorted(solutions),
        'first_nonstandard_on_squares':nonstandard[0] if nonstandard else None,
        'preprocessing_seconds':round(built-start,6),
        'total_seconds':round(time.perf_counter()-start,6),
        'conjecture_holds_for_this_field':not nonstandard,
    }


def orders_up_to(bound):
    values = []
    for q in range(35,bound+1,4):
        try:
            prime_power(q)
        except ValueError:
            continue
        values.append(q)
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q',nargs='+',type=int)
    parser.add_argument('--bound',type=int,default=343)
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--output',type=Path,default=Path('verification_results.json'))
    args = parser.parse_args()
    orders = args.q if args.q else orders_up_to(args.bound)
    if args.controls:
        orders = sorted(set([7,11,19,23,27,31]+orders))
    report = {
        'method':'exhaustive matching search with exact finite-field arithmetic',
        'python_version':platform.python_version(),
        'solver_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'results':[],
    }
    for q in orders:
        result = enumerate_maps(q)
        report['results'].append(result)
        # Checkpoint only completed fields; an unfinished field is never reported.
        temp = args.output.with_suffix(args.output.suffix+'.tmp')
        temp.write_text(json.dumps(report,indent=2)+'\n')
        temp.replace(args.output)
        print(f"q={q}: maps={result['admissible_maps']}, "
              f"standard={result['standard_maps']}, nonstandard={result['nonstandard_maps']}, "
              f"nodes={result['nodes']}, seconds={result['total_seconds']:.3f}",flush=True)
    failures = [r['q'] for r in report['results'] if r['q'] > 31 and r['nonstandard_maps']]
    if failures:
        raise SystemExit(f'COUNTEREXAMPLES FOUND: {failures}')


if __name__ == '__main__':
    main()
