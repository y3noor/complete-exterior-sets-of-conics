#!/usr/bin/env python3
"""C++17 acceleration with exactly the same exhaustive search as solve.py.

Build: clang++ -O3 -std=c++17 solve_fast.cpp -o solve_fast
Run:   python3 run_fast.py --bound 343 --controls

Field construction and result classification use solve.py. The C++ program
checks every original hypothesis at every leaf. Completed Python cases are
cross-checked for identical solution lists, depth counts and prune counts.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import time
from solve import FiniteField,orders_up_to


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound',type=int,default=343)
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--output',type=Path,default=Path('fast_results.json'))
    parser.add_argument('--baseline',type=Path,default=Path('verification_results.json'))
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    orders=orders_up_to(args.bound)
    if args.controls:
        orders=sorted(set([7,11,19,23,27,31]+orders))
    baseline={r['q']:r for r in json.loads(args.baseline.read_text())['results']} if args.baseline.exists() else {}
    report={
        'method':'exhaustive matching search, C++ acceleration of solve.py',
        'python_version':platform.python_version(),
        'source_sha256':{name:hashlib.sha256((root/name).read_bytes()).hexdigest()
                         for name in ['solve.py','solve_fast.cpp','run_fast.py']},
        'results':[],
    }
    for q in orders:
        start=time.perf_counter()
        f=FiniteField(q)
        m=len(f.A)
        values=[q,m,*f.A,*f.B,*f.chi]
        values.extend(v for row in f.sub for v in row)
        values.extend(v for row in f.mul for v in row)
        data=' '.join(map(str,values))+'\n'
        output=subprocess.run([str(root/'solve_fast')],input=data,text=True,
                              capture_output=True,check=True)
        result=json.loads(output.stdout)
        solutions=result['all_solutions_on_squares']
        standard,nonstandard=[],[]
        for assignment in solutions:
            products={f.mul[a][b] for a,b in zip(f.A,assignment)}
            if len(products)==1:
                standard.append(next(iter(products)))
            else:
                nonstandard.append(assignment)
        if sorted(standard)!=f.B:
            raise RuntimeError('Inversion family not enumerated exactly once')
        result.update({
            'q':q,'p':f.p,'h':f.h,'modulus_low_to_high':f.modulus,
            'square_labels':f.A,'nonsquare_labels':f.B,
            'admissible_maps':len(solutions),'standard_maps':len(standard),
            'nonstandard_maps':len(nonstandard),'standard_parameters':sorted(standard),
            'nodes':sum(result['nodes_by_depth']),
            'solution_sha256':hashlib.sha256(json.dumps(solutions,separators=(',',':')).encode()).hexdigest(),
            'first_nonstandard_on_squares':nonstandard[0] if nonstandard else None,
            'total_seconds':round(time.perf_counter()-start,6),
            'conjecture_holds_for_this_field':not nonstandard,
        })
        if q in baseline:
            for key in ['all_solutions_on_squares','nodes_by_depth','prunes']:
                if result[key]!=baseline[q][key]:
                    raise RuntimeError(f'C++/Python disagreement: q={q}, {key}')
            result['python_baseline_agrees']=True
        report['results'].append(result)
        temp=args.output.with_suffix(args.output.suffix+'.tmp')
        temp.write_text(json.dumps(report,indent=2)+'\n'); temp.replace(args.output)
        print(f"q={q}: maps={len(solutions)}, nonstandard={len(nonstandard)}, "
              f"nodes={result['nodes']}, seconds={result['total_seconds']:.3f}",flush=True)
    if any(r['q']>31 and r['nonstandard_maps'] for r in report['results']):
        raise SystemExit('COUNTEREXAMPLE FOUND')


if __name__=='__main__':
    main()
