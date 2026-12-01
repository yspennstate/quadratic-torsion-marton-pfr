#!/usr/bin/env python3
"""Independent constructive orbit trees, exact cost and exponent bookkeeping.
No numerical minimization is used to justify an analytic constant.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from math import gcd
import json,re,time
from pathlib import Path

def ceil_log2(n):return (n-1).bit_length()
def prime_power(n):
    p=2
    while p*p<=n:
        if n%p==0:
            a=0;t=n
            while t%p==0:t//=p;a+=1
            return (p,a) if t==1 else None
        p+=1
    return n,1

def costs(N):
    cm=[0]+[2*r-1 for r in range(1,N+1)];cp=[0]+[2*r for r in range(1,N+1)]
    for rounds in range(100):
        changed=False
        def lower(arr,i,v):
            nonlocal changed
            if v<arr[i]:arr[i]=v;changed=True
        for s in range(1,N+1):
            lower(cp,s,cm[s]+2);lower(cm,s,cp[s]+2)
            if s<N:
                lower(cm,s+1,cp[s]+2);lower(cp,s+1,cp[s]+3)
                lower(cp,s,cm[s+1]+2);lower(cm,s,cm[s+1]+3)
            for k in range(2,N//s+1):
                lower(cm,k*s,cm[k]+cm[s]);lower(cp,k*s,cm[k]+cp[s]);lower(cp,k*s,cm[s]+cp[k])
        if not changed:return cm,cp,rounds+1
    raise RuntimeError('cost relaxation did not terminate')

class DSU:
    def __init__(self,n):self.p=list(range(n))
    def find(self,a):
        while self.p[a]!=a:self.p[a]=self.p[self.p[a]];a=self.p[a]
        return a
    def join(self,a,b):
        a=self.find(a);b=self.find(b)
        if a==b:return False
        self.p[a]=b;return True

def odd_tree(q,p,cm,cp,use_mst):
    edges=[];intra_total=0;layers=[];scale=1;M=q
    while M>1:
        units=[u for u in range(1,M) if gcd(u,p)==1]
        # Independent Kruskal construction inside signed-doubling components.
        dsu=DSU(M)
        for wgt,c in ((1,-1),(3,-2)):
            for u in units:
                v=c*u%M
                if dsu.join(u,v):edges.append((scale*u,scale*v,wgt,'unit'));intra_total+=wgt
        orbits={}
        for u in units:orbits.setdefault(dsu.find(u),[]).append(u)
        oo=list(orbits.values());index={u:i for i,o in enumerate(oo) for u in o}
        reps=[min(o) for o in oo];d=len(oo[0])//2;r=len(oo)
        assert all(len(o)==2*d for o in oo)
        assert 2**d>=M-1
        assert sum(w for u,v,w,kind in edges if u%scale==0 and v%scale==0 and gcd(u//scale,p)==1 and u//scale<M)==2*len(units)-3*r
        layer_before=sum(w for *_,w,k in edges)
        if use_mst:
            best=[min(o,key=lambda c:min(cm[c],cp[c])) for o in oo]
            bridge=[]
            for i,u in enumerate(reps):
                for c in best:
                    j=index[u*c%M]
                    if i!=j:
                        sign=-1 if cm[c]<=cp[c] else 1
                        bridge.append((min(cm[c],cp[c]),i,j,scale*u,scale*(sign*c*u%M)))
            tree=DSU(r)
            for cost,i,j,u,v in sorted(bridge):
                if tree.join(i,j):edges.append((u,v,cost,'unit'))
            assert len({tree.find(i) for i in range(r)})==1
        else:
            root=index[1]
            for i,c in enumerate(reps):
                if i==root:continue
                sign=-1 if cm[c]<=cp[c] else 1
                bound=F(9,2)*ceil_log2(c)+1
                assert ceil_log2(c)<=d-1
                assert min(cm[c],cp[c])<=bound
                edges.append((scale,scale*(sign*c%M),bound,'unit'))
        layers.append({'M':M,'unit_count':len(units),'orbits':r,'signed_order_two':d})
        scale*=p;M//=p
    scale=1
    while scale*p<q:
        sign=-1 if cm[p]<=cp[p] else 1
        edges.append((scale,(sign*scale*p)%q,min(cm[p],cp[p]) if use_mst else F(9,2)*ceil_log2(p)+1,'nonunit'))
        scale*=p
    # A tree on q-1 nonzero residues, with all nonunit edges pointing down.
    ds=DSU(q)
    assert len(edges)==q-2
    for u,v,c,kind in edges:
        assert 1<=u<q and 1<=v<q and ds.join(u,v)
        if kind=='nonunit':assert gcd(v,q)==gcd(u,q)*p
    assert len({ds.find(u) for u in range(1,q)})==1
    return sum(c for u,v,c,k in edges),layers

def even_tree(a):
    q=2**a
    if a==1:return F(0)
    edges=[]
    for b in range(a-1):
        scale=2**b;M=q//scale;ds=DSU(M);units=list(range(1,M,2))
        for c,cost in ((-1,1),(-3,5)):
            for u in units:
                v=c*u%M
                if ds.join(u,v):edges.append((u*scale,v*scale,cost))
        assert len({ds.find(u) for u in units})==1
    for b in range(1,a):edges.append((2**(b-1),(-2**b)%q,3))
    ds=DSU(q);assert len(edges)==q-2
    for u,v,c in edges:assert ds.join(u,v)
    assert len({ds.find(u) for u in range(1,q)})==1
    w=sum(c for u,v,c in edges);assert w==3*q-2*a-4
    return F(w)

def coeffs(q,L):
    if q%2:A=3*q*(q-1)+q+F(q*q,2*(q-1))*L;B=F(3*q*q,4)+F(q**3,4*(q-1))*L
    else:A=5*q*(q-1)+q+F(q*q,2*(q-1))*L;B=F(11*q*q,12)+F(q**3,4*(q-1))*L
    return F(A),F(B)
def const(q,L):
    A,B=coeffs(q,L)
    with localcontext() as ctx:
        ctx.prec=70
        aa=Decimal(A.numerator)/Decimal(A.denominator);bb=Decimal(B.numerator)/Decimal(B.denominator)
        inv=(aa+(aa*aa+4*bb).sqrt())/2
        cs=Decimal(q-1)/Decimal(q)*inv+1;cd=inv+1
        return {'lambda':str(L),'inverse_eta':str(inv),'C_sigma':str(cs),'C_d':str(cd),'cover_exponent':str(2*cs+1)}

def main():
    start=time.time();cm,cp,rounds=costs(4096)
    naf_fail=[]
    for r in range(1,4097):
        if min(cm[r],cp[r])>F(9,2)*ceil_log2(r)+1 or max(cm[r],cp[r])>F(9,2)*ceil_log2(r)+2:naf_fail.append(r)
    rows={};treecount=0;maxratio=F(0);genericfail=[];mstfail=[]
    for q in range(2,2001):
        pa=prime_power(q)
        if pa is None:continue
        p,a=pa;treecount+=1
        if p==2:L=even_tree(a);generic=L
        else:
            generic,layers=odd_tree(q,p,cm,cp,False);L,_=odd_tree(q,p,cm,cp,True)
            if generic>F(17,4)*(q-1)-F(15,2):genericfail.append(q)
            if L>F(17,8)*(q-1):mstfail.append(q)
            maxratio=max(maxratio,L/(q-1))
        rows[str(q)]=const(q,L)
        # Exact rational check of the displayed universal root comparison.
        if p!=2:LL=F(17,4)*(q-1)-F(15,2);eta=F(8,41*q*q)
        elif a>=2:LL=F(3*q-2*a-4);eta=F(2,13*q*q)
        else:continue
        A,B=coeffs(q,LL)
        if not A*eta+B*eta*eta<1:genericfail.append(q)
    text=Path('data/constants_table.md').read_text(encoding='utf-8');mismatches=[]
    for line in text.splitlines():
        match=re.match(r'\| (\d+) \|.*?\| ([\d,]+) \| ([\d,]+\.\d+) \| \*\*([\d,]+\.\d+)\*\* \| ([\d,]+\.\d+) \| \*\*([\d,]+\.\d+)\*\*',line)
        if not match:continue
        q=int(match[1]);row=rows.get(str(q))
        if not row:continue
        wanted={'lambda':match[2],'inverse_eta':match[3],'C_sigma':match[4],'C_d':match[5],'cover_exponent':match[6]}
        for key,v in wanted.items():
            vv=Decimal(v.replace(',',''));actual=Decimal(row[key])
            if abs(actual-vv)>Decimal('.00051'):mismatches.append({'q':q,'key':key,'printed':v,'computed':row[key]})
    # Primary splitting using constructive costs, including all m <=2000.
    comps={};splitfail=[]
    for m in list(range(2,2001))+[2310]:
        t=m;pp=[];p=2
        while p*p<=t:
            if t%p==0:
                q=1
                while t%p==0:t//=p;q*=p
                pp.append(q)
            p+=1
        if t>1:pp.append(t)
        pp.sort()
        with localcontext() as ctx:
            ctx.prec=60
            cs=sum(Decimal(rows[str(q)]['C_sigma']) for q in pp);cd=sum(Decimal(rows[str(q)]['C_d']) for q in pp)
            for q in pp[:-1]:
                cc=min(cm[q],cp[q]);cs+=min(Decimal(cc),Decimal(3*q-2)/2);cd+=Decimal(cc)/2
            if cs>=Decimal('6.5')*m*m or (m%2 and cs>=Decimal('5.125')*m*m):splitfail.append(m)
            if m in (6,10,12,15,30,42,60,210,420,1001,2000,2310):comps[str(m)]={'factors':pp,'C_sigma':str(cs),'C_d':str(cd),'cover_exponent':str(2*cs+1)}
    benchmark_mismatches=[];composite_table_mismatches=[]
    for line in text.splitlines():
        if not line.startswith('|'):continue
        cells=[v.strip().replace('**','') for v in line.strip('|').split('|')]
        if not cells or not cells[0].isdigit():continue
        m=int(cells[0])
        if len(cells)==9:
            rr=rows[str(m)];old=cells[7];ratio=cells[8]
        elif len(cells)==7 and str(m) in comps:
            rr=comps[str(m)];old=cells[5];ratio=cells[6]
            for key,shown in zip(('C_sigma','C_d','cover_exponent'),cells[2:5]):
                if abs(Decimal(rr[key])-Decimal(shown.replace(',','')))>Decimal('.00051'):composite_table_mismatches.append({'m':m,'field':key,'printed':shown,'computed':rr[key]})
        else:continue
        if int(old.replace(',',''))!=256*m**3+1:benchmark_mismatches.append({'m':m,'field':'old_exponent'})
        shown=Decimal(ratio.replace(',','').replace('×',''))
        value=Decimal(256*m**3+1)/Decimal(rr['cover_exponent'])
        if abs(shown-value)>Decimal('.05001'):benchmark_mismatches.append({'m':m,'field':'reduction','printed':str(shown),'computed':str(value)})
    rounding_findings=[]
    for q,L,label,threshold in ((3,F(1),'C_d(3) <= 24.6776',F('24.6776')-1),(4,F(4),'C_sigma(4) <= 57.3593',(F('57.3593')-1)*F(4,3))):
        A,B=coeffs(q,L);poly=threshold**2-A*threshold-B
        assert threshold>0 and poly<0
        rounding_findings.append({'claim':label,'root_test_argument':str(threshold),'exact_root_polynomial_value':str(poly),'conclusion':'displayed rounded upper bound is below the exact defined constant'})
    out={'benchmark_mismatches':benchmark_mismatches,'composite_table_mismatches':composite_table_mismatches,'rounding_findings':rounding_findings,'cost_relaxation_limit':4096,'cost_relaxation_rounds':rounds,'NAF_bound_failures':naf_fail,'prime_powers_checked':treecount,'generic_tree_and_root_failures':genericfail,'MST_2_125_bound_failures':mstfail,'maximum_MST_cost_over_q_minus_one':str(maxratio),'prime_power_rows':rows,'composite_rows':comps,'displayed_prime_power_table_mismatches':mismatches,'universal_composite_bound_failures':splitfail,'elapsed_seconds':time.time()-start}
    Path('audit/torsion_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('prime_power_rows','composite_rows')},indent=2))
if __name__=='__main__':main()
