"""Exact finite probabilities and symbolic entropy, used by the other check programs.
H(P) is stored as an exact rational linear combination of log_2(integer).
Small integers are prime-factorized to canonicalize equality checks.
Identities are exact dictionary equalities; inequality values use 65 digits.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from functools import lru_cache
import mpmath as mp
mp.mp.dps=65

@lru_cache(None)
def factors(n):
    # Large convolution numerators need no factoring for numeric inequalities.
    # Keeping log(n) as an atom is still an exact entropy expression.
    if n>10**8:return ((n,1),)
    r=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            r.append((p,e))
        p+=1
    if n>1:r.append((n,1))
    return tuple(r)

class E(dict):
    def __add__(self,o):
        r=E(self)
        for p,c in o.items():
            r[p]=r.get(p,F(0))+c
            if not r[p]:del r[p]
        return r
    def __sub__(self,o):return self+o.scale(-1)
    def scale(self,a):return E({p:c*a for p,c in self.items() if c*a})
    def val(self):return mp.fsum(mp.mpf(c.numerator)/c.denominator*mp.log(p,2) for p,c in self.items())

def H(P):
    e=defaultdict(F)
    for w in P.values():
        if not w:continue
        for p,k in factors(w.numerator):e[p]-=w*k
        for p,k in factors(w.denominator):e[p]+=w*k
    return E({p:c for p,c in e.items() if c})

def push(P,fn):
    r=defaultdict(F)
    for x,w in P.items():
        if w:r[fn(x)]+=w
    return dict(r)

def law(weights):
    tot=sum(weights)
    return {i:F(w,tot) for i,w in enumerate(weights) if w}

def joint(*Ps):
    out={}
    for choices in product(*(list(p.items()) for p in Ps)):
        xs,ws=zip(*choices);w=F(1)
        for v in ws:w*=v
        if w:out[xs]=w
    return out

def conv(P,Q,op):return push(joint(P,Q),lambda xy:op(*xy))
def conditional(P,fn):
    bins=defaultdict(dict);mass=defaultdict(F)
    for x,w in P.items():
        z=fn(x);bins[z][x]=w;mass[z]+=w
    return [(mass[z],{x:w/mass[z] for x,w in pp.items()}) for z,pp in bins.items()]
def HC(P,x,z):return H(push(P,lambda v:(x(v),z(v))))-H(push(P,z))
def MI(P,x,y):return H(push(P,x))+H(push(P,y))-H(push(P,lambda v:(x(v),y(v))))
def CMI(P,x,y,z):return HC(P,x,z)+HC(P,y,z)-HC(P,lambda v:(x(v),y(v)),z)

def dist(P,Q,add,neg):return H(conv(P,Q,lambda x,y:add(x,neg(y))))-(H(P)+H(Q)).scale(F(1,2))
def sigma(P,add):return H(conv(P,P,add))-H(P)
def multi(Ps,add,zero):
    total={zero:F(1)}
    for p in Ps:total=conv(total,p,add)
    return H(total)-sum_e([H(p) for p in Ps]).scale(F(1,len(Ps)))
def sum_e(es):
    e=E()
    for v in es:e=e+v
    return e

class Checks:
    def __init__(self):self.data={}
    def ge(self,name,e,context=None):
        v=e.val();r=self.data.setdefault(name,{'checks':0,'failures':0,'minimum_slack_bits':None})
        r['checks']+=1
        if r['minimum_slack_bits'] is None or v<mp.mpf(r['minimum_slack_bits']):r['minimum_slack_bits']=mp.nstr(v,20)
        if v<mp.mpf('-1e-55'):
            r['failures']+=1;r['counterexample']=str(context)
    def eq(self,name,e):
        r=self.data.setdefault(name,{'checks':0,'failures':0,'exact_symbolic':True});r['checks']+=1
        if e:r['failures']+=1;r['residual']={str(k):str(v) for k,v in e.items()}
