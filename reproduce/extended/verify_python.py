#!/usr/bin/env python3
"""Separate set-based canonical search using only degree-five trace constraints.

It builds signatures with arbitrary-precision Python integers, uses opposite
branch/tie order to the C++ solver, and omits all degree-six triple pruning.
The original hypotheses are checked by direct multiplication at each leaf.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from solve import FiniteField,check_original
from run import expand


def reference(q):
    # A complete matching has (q-1)/2 levels; large fields exceed Python's default.
    sys.setrecursionlimit(max(sys.getrecursionlimit(),2*q+100))
    f=FiniteField(q);A,B,chi,sub,mul=f.A,f.B,f.chi,f.sub,f.mul
    m=len(A);full=(1<<q)-1
    difference=[sum(1<<t for t in range(q) if chi[sub[t][a]]==-1) for a in range(q)]
    negative=sum(1<<t for t in range(q) if chi[t]==-1)
    def trace(a,b,c,d):
        signature=negative^difference[a]^difference[b]^difference[c]^difference[d]
        removed=(1<<0)|(1<<a)|(1<<b)|(1<<c)|(1<<d)
        return ((full^removed)&signature).bit_count()==(q-5)//2
    def compatible(a,b,c,d):
        return chi[sub[a][c]]*chi[sub[a][d]]*chi[sub[b][c]]*chi[sub[b][d]]==-1
    chosen=[0]*m;canonical=[];nodes=0
    def search(domains):
        nonlocal nodes
        nodes+=1
        if not domains:
            mapping={}
            for a,b in zip(A,chosen):mapping[a]=b;mapping[b]=a
            check_original(f,mapping);canonical.append(chosen.copy());return
        row=min(domains,key=lambda r:(len(domains[r]),-r))
        a=A[row]
        for b in sorted(domains[row],reverse=True):
            next_domains={}
            for r in sorted(domains,reverse=True):
                if r==row:continue
                c=A[r]
                allowed={d for d in domains[r] if compatible(a,b,c,d) and trace(a,b,c,d)}
                if not allowed:break
                next_domains[r]=allowed
            else:
                chosen[row]=b;search(next_domains)
    for b0 in reversed(B):
        domains={}
        for i in range(m-1,0,-1):
            a=A[i]
            values={b for b in B if b!=b0 and mul[b][f.inverse[a]]>=b0
                    and compatible(1,b0,a,b) and trace(1,b0,a,b)}
            if not values:break
            domains[i]=values
        else:
            chosen[0]=b0;search(domains)
    maps=expand(f,canonical)
    digest=hashlib.sha256(json.dumps(maps,separators=(',',':')).encode()).hexdigest()
    return {'q':q,'canonical_maps':len(canonical),'admissible_maps':len(maps),
            'solution_sha256':digest,'reference_nodes':nodes}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q',type=int,nargs='+',default=[347,499,1019,1331,2187])
    parser.add_argument('--output',type=Path,default=ROOT/'python_crosschecks.json')
    args=parser.parse_args()
    records={}
    path = ROOT/'interval.json'
    if path.exists():
        records.update({row['q']: row for row in json.loads(path.read_text())['results']})
    report={'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'results':[]}
    for q in args.q:
        start=time.perf_counter();record=reference(q)
        if q in records:
            if record['solution_sha256']!=records[q]['solution_sha256']:
                raise RuntimeError(f'Independent search disagreement at q={q}')
            record['cpp_solution_set_agrees']=True
        else:raise RuntimeError(f'No completed C++ record to compare at q={q}')
        record['seconds']=round(time.perf_counter()-start,6)
        report['results'].append(record)
        temp=args.output.with_suffix('.json.tmp')
        temp.write_text(json.dumps(report,indent=2)+'\n');temp.replace(args.output)
        print(f"Independent q={q}: {record['admissible_maps']} maps; exact digest agrees; "
              f"seconds={record['seconds']:.3f}",flush=True)


if __name__=='__main__':main()
