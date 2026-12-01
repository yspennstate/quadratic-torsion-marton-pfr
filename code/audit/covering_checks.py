#!/usr/bin/env python3
"""Exhaustive small-set checks of the entropic-to-covering reduction."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,time
import mpmath as mp
from entropy_core import H,dist
mp.mp.dps=65

def all_subgroups(els,add,zero):
    known={frozenset([zero])};todo=list(known)
    while todo:
        Hh=todo.pop()
        for x in els:
            if x in Hh:continue
            S=set(Hh);S.add(x)
            while True:
                SS={add(a,b) for a in S for b in S}
                if SS<=S:break
                S|=SS
            ss=frozenset(S)
            if ss not in known:known.add(ss);todo.append(ss)
    return known

def run(m,n):
    els=list(product(range(m),repeat=n));zero=(0,)*n
    add=lambda x,y:tuple((a+b)%m for a,b in zip(x,y));neg=lambda x:tuple(-a%m for a in x)
    subgroups=all_subgroups(els,add,zero);checks=0;fail=[];K1=0
    for mask in range(1,1<<len(els)):
        A={x for i,x in enumerate(els) if mask>>i&1};N=len(A);sumset={add(a,b) for a in A for b in A};K=F(len(sumset),N)
        if K==1:K1+=1
        P={x:F(1,N) for x in A}
        for Hh in subgroups:
            Q={x:F(1,len(Hh)) for x in Hh};dd=dist(P,Q,add,neg).val()
            B=max((A&{add(x,h) for h in Hh} for x in els),key=len)
            T=[];occupied=set()
            for t in sorted(A):
                cos={add(t,b) for b in B}
                if not cos&occupied:T.append(t);occupied|=cos
            assert N<=len(els) and all(a in {add(t,h) for t in T for h in Hh} for a in A)
            assert F(len(T))<=K*F(N,len(B))
            if len(B)+mp.mpf('1e-50')<mp.sqrt(N*len(Hh))*mp.power(2,-dd):fail.append([mask,'heavy coset'])
            if len(Hh)<=N:Hp=Hh;pref=1
            else:
                Hp=max((hh for hh in subgroups if hh<=Hh and len(hh)<=N),key=len)
                primes=[p for p in range(2,m+1) if m%p==0 and all(p%d for d in range(2,p))]
                pref=max(primes)
                assert F(len(Hh),len(Hp))<F(pref*len(Hh),N)
            upper=mp.mpf(pref)*mp.mpf(K.numerator)/K.denominator*mp.power(2,2*dd)
            actual=F(len(T)*len(Hh),len(Hp))
            if mp.mpf(actual.numerator)/actual.denominator>upper+mp.mpf('1e-50'):fail.append([mask,'cover count'])
            checks+=1
    return {'group':'Z_%d^%d'%(m,n),'all_nonempty_sets':(1<<len(els))-1,'subgroups':len(subgroups),'K_equals_1_sets':K1,'set_subgroup_pairs':checks,'failures':fail}

def main():
    start=time.time();rows=[run(m,n) for m,n in [(2,1),(3,1),(4,1),(5,1),(6,1),(8,1),(9,1),(2,2),(3,2)]]
    out={'probabilities':'exact Fractions','counting_checks':'exact integers/Fractions','entropy_bounds':'65-digit evaluation, not a universal proof','results':rows,'elapsed_seconds':time.time()-start}
    Path('audit/covering_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
