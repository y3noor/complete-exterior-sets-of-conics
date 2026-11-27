#!/usr/bin/env python3
"""Exact checks of the quotient graph and moment proof, including all exceptions.
Bounds use integer square roots and exact rational arithmetic.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import sys
import time
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from solve import FiniteField


def certified_bound(q):
    h=4*(isqrt(q)//2);m=(q-1)//2
    b=(q-7+h)//4
    history=[]
    while True:
        k=(m-b+1)//2
        assert k>=1
        v=h-1+Fraction(q-1-h,k)
        u=(q*v-1)/(q+2+v)
        new=min(b,u.numerator//u.denominator)
        history.append({'prior_bound':b,'minimum_edges':k,'next_bound':new})
        if new==b:break
        b=new
    return {'q':q,'hasse_trace_cap':h,'old_bound':history[0]['prior_bound'],'new_bound':b,
            'hamming_distance_lower_bound':q-1-2*b,
            'distinct_products_lower_bound':(m+b-1)//b,
            'iterations':history}


def audit_record(record):
    q=record['q'];f=FiniteField(q);m=len(f.A)
    add=lambda a,b:f.sub[a][f.sub[0][b]]
    stats={'q':q,'maps':len(record['all_solutions_on_squares']),
           'nonstandard_maps':0,'map_parameter_cases':0,'edge_pair_checks':0,
           'shared_endpoint_checks':0,'disjoint_endpoint_checks':0,
           'maximum_nonstandard_overlap':0}
    bound=certified_bound(q)
    for values in record['all_solutions_on_squares']:
        assignment=dict(zip(f.A,values))
        nonstandard=len({f.mul[a][b] for a,b in assignment.items()})>1
        stats['nonstandard_maps']+=nonstandard
        for n in f.B:
            pi={a:f.mul[n][f.inverse[b]] for a,b in assignment.items()}
            assert sorted(pi.values())==f.A
            fixed=[a for a in f.A if pi[a]==a];r=len(fixed)
            if nonstandard:
                assert r<=bound['new_bound']
                stats['maximum_nonstandard_overlap']=max(stats['maximum_nonstandard_overlap'],r)
            if r==m:continue
            u={a:add(a,f.mul[n][f.inverse[a]]) for a in f.A}
            assert len(set(u.values()))==m
            edges=sorted({tuple(sorted((u[a],u[pi[a]]))) for a in f.A if pi[a]!=a})
            k=len(edges)
            assert 2*k>=m-r
            zs=[[f.chi[f.sub[t][x]]*f.chi[f.sub[t][y]] for t in range(q)] for x,y in edges]
            for z in zs:
                assert sum(z)==-1 and sum(v*v for v in z)==q-2
                assert all(z[u[t]]==1 for t in fixed)
            shared=0;disjoint=0
            for i,j in combinations(range(k),2):
                corr=sum(x*y for x,y in zip(zs[i],zs[j]))
                common=set(edges[i])&set(edges[j])
                if common:
                    b=next(iter(common));a,c=sorted(set(edges[i])^set(edges[j]))
                    eps=f.chi[f.sub[b][a]]*f.chi[f.sub[b][c]]
                    assert corr==-1-eps
                    shared+=1
                else:
                    assert (corr+1)**2<=4*q
                    assert (q+2+corr)%4==0
                    assert corr<=4*(isqrt(q)//2)-1
                    disjoint+=1
            total=[sum(z[t] for z in zs) for t in range(q)]
            assert sum(total)==-k
            moment=sum(v*v for v in total)
            assert all(total[u[t]]==k for t in fixed)
            # Exact optimal moment inequality before substituting any Hasse bound.
            assert r*(moment+(q+2)*k*k)<=q*moment-k*k
            h=4*(isqrt(q)//2)
            C=k*(q-2)+k*(k-1)*(h-1)
            assert moment<=C
            assert r*(C+(q+2)*k*k)<=q*C-k*k
            stats['map_parameter_cases']+=1
            stats['edge_pair_checks']+=shared+disjoint
            stats['shared_endpoint_checks']+=shared
            stats['disjoint_endpoint_checks']+=disjoint
    stats['all_checks_passed']=True
    return stats


def audit_endpoint_algebra():
    # Both asserted identities are polynomials in s of degree at most six.
    # Seven distinct exact evaluations prove the polynomial identities.
    for s in range(7,14):
        q=s*s;h=s-7
        def F(r):
            return (r*(s+1)**2-q*(2*s-1)+1)*(q-1-2*r)-4*(q-1-2*s)*(q-r)
        assert F(2*s)==h**4+26*h**3+228*h*h+728*h+440
        beta=Fraction(q-7+2*s,4)
        assert 8*F(beta)==h**6+36*h**5+516*h**4+3696*h**3+13344*h*h+20160*h+3520
    return True


def main():
    started=time.perf_counter()
    records=json.loads((ROOT.parent/'fast_results.json').read_text())['results']
    report={'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'method':'exact field arithmetic; every saved map and every nonsquare parameter',
            'endpoint_polynomial_identities_verified':audit_endpoint_algebra(),
            'results':[]}
    for record in records:
        if record['q'] not in [7,11,19,23,27,31,43]:continue
        result=audit_record(record);report['results'].append(result)
        print(result,flush=True)
    report['bound_examples']=[certified_bound(q) for q in [43,103,343,1019,2003,2187,2503,4003,4091,1000003]]
    report['seconds']=round(time.perf_counter()-started,6)
    (ROOT/'structural_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print('ALL STRUCTURAL CHECKS PASSED',flush=True)

if __name__=='__main__':main()
