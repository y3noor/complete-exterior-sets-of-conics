#!/usr/bin/env python3
"""Complete multiplication/distributivity audit in O(q^2 h), without q^3 loops.

The addition group is the coefficient-vector group (F_p)^h. A cyclic log
model checks every multiplication-table entry. Additive-linearity checks on
each generator, for every a and b, imply the full distributive law.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from solve import FiniteField


def audit(q):
    start=time.perf_counter();f=FiniteField(q)
    # Direct coefficient-wise addition, independently of the subtraction table.
    powers=[f.p**i for i in range(f.h)]
    coefficients=[[a//power%f.p for power in powers] for a in range(q)]
    add=[[sum((coefficients[a][i]+coefficients[b][i])%f.p*powers[i]
              for i in range(f.h)) for b in range(q)] for a in range(q)]
    for a in range(q):
        for b in range(q):
            if add[f.sub[a][b]][b]!=a:raise RuntimeError('Subtraction table disagrees')
    generator=None
    for g in range(2,q):
        cycle=[1];seen={1};value=1
        for _ in range(q-2):
            value=f.mul[value][g]
            if value in seen:break
            cycle.append(value);seen.add(value)
        if len(cycle)==q-1 and f.mul[cycle[-1]][g]==1:
            generator=g;break
    if generator is None:raise RuntimeError('No verified cyclic model')
    logarithm={value:i for i,value in enumerate(cycle)}
    for a in range(q):
        for b in range(q):
            expected=0 if not a or not b else cycle[(logarithm[a]+logarithm[b])%(q-1)]
            if f.mul[a][b]!=expected:raise RuntimeError('Multiplication is not cyclic-model consistent')
            for e in powers:
                if f.mul[a][add[b][e]]!=add[f.mul[a][b]][f.mul[a][e]]:
                    raise RuntimeError('Additive-generator distributivity check failed')
    return {'q':q,'p':f.p,'h':f.h,'modulus_low_to_high':f.modulus,
            'primitive_element_label':generator,'multiplication_entries_checked':q*q,
            'generator_distributivity_checks':q*q*f.h,'all_field_axioms_verified':True,
            'seconds':round(time.perf_counter()-start,6)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q',nargs='+',type=int,default=[1331,2187])
    parser.add_argument('--output',type=Path,default=ROOT/'field_audits.json')
    args=parser.parse_args()
    report={'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'results':[]}
    for q in args.q:
        record=audit(q);report['results'].append(record)
        args.output.write_text(json.dumps(report,indent=2)+'\n')
        print(f"Field {q}: every table entry and additive-generator distributivity check passed; "
              f"seconds={record['seconds']:.3f}",flush=True)


if __name__=='__main__':main()
