#!/usr/bin/env python3
"""Independent search cross-check and exhaustive extension-field table audit.

Shares only the finite-field representation with solve.py. Compatibility is
rebuilt using the literal four-factor expression, not the optimized sign
masks. Search branches in a different order and uses Python sets, not bitsets.
Extension tables are exhaustively checked for associativity/distributivity.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time
from solve import FiniteField


def reference_search(field):
    A,B = field.A,field.B
    sub,mul,chi = field.sub,field.mul,field.chi
    m = len(A)
    adjacency = {}
    for i,a in enumerate(A):
        for b in B:
            constraints = {}
            for r,c in enumerate(A):
                if r == i:
                    continue
                allowed = set()
                for d in B:
                    if d == b:
                        continue
                    value = 1
                    for f in (sub[a][c],sub[a][d],sub[b][c],sub[b][d]):
                        value = mul[value][f]
                    if chi[value] == -1:
                        allowed.add(d)
                constraints[r] = allowed
            adjacency[i,b] = constraints
    solutions = []
    chosen = [0]*m
    def recurse(domains):
        if not domains:
            solutions.append(chosen.copy())
            return
        i = min(domains,key=lambda r:(len(domains[r]),-r))
        for b in sorted(domains[i],reverse=True):
            constraints = adjacency[i,b]
            next_domains = {}
            for r in domains:
                if r != i:
                    candidates = domains[r] & constraints[r]
                    if not candidates:
                        break
                    next_domains[r] = candidates
            else:
                if next_domains and len(set().union(*next_domains.values())) < len(next_domains):
                    continue
                chosen[i] = b
                recurse(next_domains)
    recurse({r:set(B) for r in range(m)})
    return sorted(solutions)


def audit_field(field):
    q,sub,mul = field.q,field.sub,field.mul
    add = [[sub[a][sub[0][b]] for b in range(q)] for a in range(q)]
    if field.h > 1:
        for a in range(q):
            ma,aa = mul[a],add[a]
            for b in range(q):
                mb,ab = mul[b],add[b]
                mab,aab = mul[ma[b]],add[aa[b]]
                for c in range(q):
                    if mab[c] != ma[mb[c]]:
                        raise RuntimeError('Multiplication is not associative')
                    if aab[c] != aa[ab[c]]:
                        raise RuntimeError('Addition is not associative')
                    if ma[ab[c]] != add[ma[b]][ma[c]]:
                        raise RuntimeError('Distributive law failed')
    for a in range(q):
        if add[a][0] != a or mul[a][1] != a or add[a][sub[0][a]] != 0:
            raise RuntimeError('Identity or additive inverse failed')
        for b in range(q):
            if add[a][b] != add[b][a] or mul[a][b] != mul[b][a]:
                raise RuntimeError('Commutativity failed')
        if a and mul[a][field.inverse[a]] != 1:
            raise RuntimeError('Multiplicative inverse failed')
    return {'q':q,'all_axioms_passed':True,'triples_checked':q**3 if field.h > 1 else 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=Path('verification_results.json'))
    parser.add_argument('--through',type=int,default=131)
    parser.add_argument('--fields',nargs='*',type=int,default=[27,243,343])
    parser.add_argument('--output',type=Path,default=Path('independent_checks.json'))
    args = parser.parse_args()
    report = {'reference_search':[],'field_axioms':[],
              'results_sha256':hashlib.sha256(args.results.read_bytes()).hexdigest(),
              'field_implementation_sha256':hashlib.sha256(Path('solve.py').read_bytes()).hexdigest(),
              'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    records = json.loads(args.results.read_text())['results']
    for record in records:
        q = record['q']
        if q > args.through:
            continue
        start = time.perf_counter()
        solutions = reference_search(FiniteField(q))
        if solutions != record['all_solutions_on_squares']:
            raise RuntimeError(f'Reference search disagrees at q={q}')
        check = {'q':q,'exact_solution_set_agrees':True,'admissible_maps':len(solutions),
                 'seconds':round(time.perf_counter()-start,6)}
        report['reference_search'].append(check)
        print(f'Reference q={q}: exact solution set agrees ({len(solutions)} maps)',flush=True)
    for q in args.fields:
        start = time.perf_counter()
        check = audit_field(FiniteField(q))
        check['seconds'] = round(time.perf_counter()-start,6)
        report['field_axioms'].append(check)
        print(f'Field q={q}: all axioms verified',flush=True)
    args.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__ == '__main__':
    main()
