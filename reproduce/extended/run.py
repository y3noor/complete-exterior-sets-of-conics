#!/usr/bin/env python3
"""Exhaustive BSW continuation; canonical solutions are expanded by square scaling.
Build: clang++ -O3 -std=c++17 search.cpp -o search
Run: python3 run.py --q 7 11 19 23 27 31 43 343 499 1331 2187
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from solve import FiniteField, orders_up_to, check_original, prime_power


class PrimeField:
    def __init__(self, q):
        self.q = self.p = q
        self.h = 1
        self.modulus = None
        squares = {x*x % q for x in range(1, q)}
        self.A = sorted(squares)
        self.B = [x for x in range(1, q) if x not in squares]
        self.chi = [0] + [1 if x in squares else -1 for x in range(1, q)]
        self.inverse = [0] + [pow(x, -1, q) for x in range(1, q)]


def expand(field,canonical):
    indices={a:i for i,a in enumerate(field.A)}
    if field.h == 1:
        q = field.q
        return sorted(map(list, {
            tuple(field.inverse[s] * assignment[indices[s*a % q]] % q for a in field.A)
            for assignment in canonical for s in field.A
        }))
    all_maps=set()
    for assignment in canonical:
        for s in field.A:
            scaled=tuple(field.mul[field.inverse[s]][assignment[indices[field.mul[s][a]]]]
                         for a in field.A)
            all_maps.add(scaled)
    return sorted(map(list,all_maps))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q',nargs='+',type=int)
    parser.add_argument('--bound',type=int,default=1000)
    parser.add_argument('--lower',type=int,default=31)
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--no-triples',action='store_true')
    parser.add_argument('--output',type=Path,default=ROOT/'extended_results.json')
    parser.add_argument('--include-full-maps',action='store_true')
    args=parser.parse_args()
    orders=args.q if args.q else [q for q in orders_up_to(args.bound) if q>args.lower]
    if args.controls:orders=sorted(set([7,11,19,23,27,31]+orders))
    baseline={r['q']:r for r in json.loads((ROOT.parent/'fast_results.json').read_text())['results']}
    result={
        'method':'exhaustive canonical search with proven pair/triple character-sum identities',
        'source_sha256':{str(path.name):hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in [ROOT/'search.cpp',ROOT/'run.py',ROOT.parent/'solve.py']},
        'results':[],
    }
    for q in orders:
        start = time.perf_counter()
        _, degree = prime_power(q)
        f = PrimeField(q) if degree == 1 else FiniteField(q)
        values = [q, len(f.A), *f.A, *f.B, *f.chi, *f.inverse]
        cmd = [str(ROOT/'search')]
        if args.no_triples:
            cmd.append('--no-triples')
        if degree == 1:
            cmd.append('--prime')

            def multiply(a, b):
                return a*b % q
        else:
            values.extend(v for row in f.sub for v in row)
            values.extend(v for row in f.mul for v in row)

            def multiply(a, b):
                return f.mul[a][b]

        process = subprocess.run(cmd, input=' '.join(map(str, values))+'\n',
                                 text=True, capture_output=True, check=True)
        record = json.loads(process.stdout)
        canonical = record['canonical_solutions_on_squares']
        for assignment in canonical:
            if degree > 1:
                mapping = dict(zip(f.A, assignment)) | dict(zip(assignment, f.A))
                check_original(f, mapping)
            ratios = [multiply(b, f.inverse[a]) for a, b in zip(f.A, assignment)]
            if assignment[0] != min(ratios):
                raise RuntimeError('Canonical condition violated')

        if degree == 1 and len(canonical) == 1 and all(
                a*b % q == canonical[0][0] for a, b in zip(f.A, canonical[0])):
            # Scaling a single inversion yields every nonsquare parameter.
            standard, nonstandard = f.B, []
            inverses = [f.inverse[a] for a in f.A]
            maps = [[n*a % q for a in inverses] for n in standard]
        else:
            maps = expand(f, canonical)
            standard, nonstandard = [], []
            for assignment in maps:
                products = {multiply(a, b) for a, b in zip(f.A, assignment)}
                if len(products) == 1:
                    standard.append(next(iter(products)))
                else:
                    nonstandard.append(assignment)
        if sorted(standard) != f.B:
            raise RuntimeError('Inversion family incomplete')
        digest=hashlib.sha256(json.dumps(maps,separators=(',',':')).encode()).hexdigest()
        if q in baseline and digest!=baseline[q]['solution_sha256']:
            raise RuntimeError(f'Original exhaustive solution set disagrees at q={q}')
        record.update({
            'q':q,'p':f.p,'h':f.h,'modulus_low_to_high':f.modulus,
            'canonical_maps':len(canonical),'admissible_maps':len(maps),
            'standard_maps':len(standard),'nonstandard_maps':len(nonstandard),
            'standard_parameters':sorted(standard),'square_labels':f.A,'nonsquare_labels':f.B,
            'solution_sha256':digest,'nodes':sum(record['nodes_by_depth']),
            'first_nonstandard_on_squares':nonstandard[0] if nonstandard else None,
            'previous_full_search_agrees':q in baseline,
            'total_seconds':round(time.perf_counter()-start,6),
        })
        if args.include_full_maps:record['all_solutions_on_squares']=maps
        result['results'].append(record)
        temp=args.output.with_suffix('.json.tmp')
        temp.write_text(json.dumps(result,indent=2)+'\n');temp.replace(args.output)
        print(f"q={q}: canonical={len(canonical)}, maps={len(maps)}, nonstandard={len(nonstandard)}, "
              f"nodes={record['nodes']}, seconds={record['total_seconds']:.3f}",flush=True)
        if q>31 and nonstandard:raise SystemExit('COUNTEREXAMPLE FOUND')


if __name__=='__main__':main()
