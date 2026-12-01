#!/usr/bin/env python3
"""Finite tests of the entropy identities and inequalities used in the paper.
Finite probabilities are Fractions; equality checks are symbolic entropies.
Inequality checks are 65-digit numerical evaluations, not universal proofs.
"""
import json,random,time
from itertools import combinations,product
from fractions import Fraction as F
from pathlib import Path
from entropy_core import *
C=Checks();rng=random.Random(69038)

def cyclic(m):return lambda x,y:(x+y)%m,lambda x:(-x)%m,lambda r,x:r*x%m,0

def tests_group(m,dim=1):
    if dim==1:add,neg,mul,zero=cyclic(m);els=list(range(m))
    else:
        els=list(product(range(m),repeat=dim));zero=(0,)*dim
        add=lambda x,y:tuple((a+b)%m for a,b in zip(x,y))
        neg=lambda x:tuple(-a%m for a in x)
        mul=lambda r,x:tuple(r*a%m for a in x)
    pools=[{zero:F(1)},{e:F(1,len(els)) for e in els}]
    for e in els[1:4]:
        pools.extend([{zero:F(1,2),e:F(1,2)},{zero:F(1,7),e:F(6,7)}])
    for _ in range(8):
        pp={}
        for i in range(6):
            x=rng.choice(els);pp[x]=pp.get(x,F(0))+F(1,6)
        pools.append(pp)
    for i,P in enumerate(pools):
        Q=pools[(i+3)%len(pools)];R=pools[(i+5)%len(pools)]
        d=dist(P,P,add,neg);s=sigma(P,add)
        C.ge('P1_triangle',dist(P,Q,add,neg)+dist(Q,R,add,neg)-dist(P,R,add,neg),(m,dim,i))
        pq=conv(P,Q,add);qr=conv(Q,R,add)
        C.ge('P2_submodularity',H(pq)+H(qr)-H(Q)-H(conv(pq,R,add)))
        C.ge('P3_independent_addition',(H(pq)-H(P)).scale(F(1,2))-(dist(pq,R,add,neg)-dist(P,R,add,neg)))
        C.ge('d_le_2_sigma',s.scale(2)-d)
        for r in range(1,33):
            rP=push(P,lambda x:mul(r,x))
            dm=H(conv(rP,P,lambda x,y:add(x,neg(y))))-H(P)
            dp=H(conv(rP,P,add))-H(P)
            C.ge('L4_linear_minus',d.scale(2*r-1)-dm)
            C.ge('L4_linear_plus',d.scale(2*r)-dp)
            C.ge('L4_direct_sigma',s.scale(3*r-2)-dp)
            C.ge('P5_dilation_contraction',d-dist(rP,rP,add,neg))
            rnext=push(P,lambda x:mul(r+1,x))
            C.ge('L4_alternating_plus1',dp+d.scale(2)-(H(conv(rnext,P,lambda x,y:add(x,neg(y))))-H(P)))
            if r>1:
                rprev=push(P,lambda x:mul(r-1,x))
                C.ge('L4_alternating_minus1',dm+d.scale(2)-(H(conv(rprev,P,add))-H(P)))
            if r<=8:
                for k in (2,3):
                    krP=push(P,lambda x:mul(k*r,x));kP=push(P,lambda x:mul(k,x))
                    for sign in (-1,1):
                        lhs=H(conv(krP,P,lambda x,y:add(x,mul(sign,y))))-H(P)
                        rhs=(H(conv(krP,kP,lambda x,y:add(x,mul(sign,y))))-H(kP))+(H(conv(kP,P,lambda x,y:add(x,neg(y)))))-H(P)
                        C.ge('L4_submultiplication',rhs-lhs)
        for arity in range(2,7):
            Ps=[pools[(i+j)%len(pools)] for j in range(arity)]
            full=multi(Ps,add,zero);total=full+sum_e([H(p) for p in Ps]).scale(F(1,arity))
            Y=[H(push(joint(*(Ps[t] for t in range(arity) if t!=j)),lambda xs:sum_group(xs,add,zero))) for j in range(arity)]
            C.ge('L3_leave_one_out',sum_e(Y).scale(arity-1)-total.scale(arity*(arity-2))-sum_e([H(p) for p in Ps]))
            C.ge('L3_diagonal',full.scale(2*arity)-sum_e([multi([p]*arity,add,zero) for p in Ps]))
            C.ge('L3_sharp_self',multi([P]*arity,add,zero).scale(F(arity,arity-1))-d)
            Ts=[sum_e([H(push(joint(*(Ps[j] for j in inds)),lambda xs:sum_group(xs,add,zero))) for inds in combinations(range(arity),t)]).scale(F(1,len(list(combinations(range(arity),t))))) for t in range(1,arity+1)]
            for t in range(1,arity-1):C.ge('L3_subset_concavity',Ts[t].scale(2)-Ts[t-1]-Ts[t+1])
        # General non-injective quotient and conditioning identity on joint(X,W).
        if dim==1:
            for div in range(1,m+1):
                if m%div:continue
                ap,np,_,_=cyclic(div)
                C.ge('P5_quotient_contraction',dist(P,Q,add,neg)-dist(push(P,lambda x:x%div),push(Q,lambda x:x%div),ap,np))
                C.ge('P5_sigma_contraction',s-sigma(push(P,lambda x:x%div),ap))
            XP=joint(P,Q);xf=lambda xy:add(*xy);wf=lambda xy:xy[1]
            X=push(XP,xf);XY=joint(XP,R)
            cond_d=E()
            for mass,sub in conditional(XP,wf):cond_d=cond_d+dist(push(sub,xf),R,add,neg).scale(mass)
            diff=push(XY,lambda z:(add(xf(z[0]),neg(z[1])),wf(z[0])))
            expected=MI(XP,xf,wf).scale(F(1,2))-MI(diff,lambda z:z[0],lambda z:z[1])
            C.eq('P4_conditioning_identity',cond_d-dist(X,R,add,neg)-expected)
    print('group complete',m,dim,flush=True)

def sum_group(xs,add,zero):
    s=zero
    for x in xs:s=add(s,x)
    return s

def arrays(q,Ps):
    add,neg,mul,zero=cyclic(q)
    P=joint(*(Ps[j] for i in range(q) for j in range(q)))
    # key holds original cells, row sums, col sums, anti-diagonal sums, S, A,B,C.
    def forms(xs):
        rows=tuple(sum(xs[i*q+j] for j in range(q))%q for i in range(q))
        cols=tuple(sum(xs[i*q+j] for i in range(q))%q for j in range(q))
        ws=tuple(sum(xs[i*q+((k-i)%q)] for i in range(q))%q for k in range(q))
        S=sum(rows)%q
        if q%2:
            ds=tuple(sum(xs[((k+j)%q)*q+j] for j in range(q))%q for k in range(q))
            A=sum(2*i*rows[i] for i in range(q))%q;B=-sum(i*ds[i] for i in range(q))%q;Cc=-sum(i*ws[i] for i in range(q))%q
        else:A=sum(i*rows[i] for i in range(q))%q;B=sum(j*cols[j] for j in range(q))%q;Cc=-sum(k*ws[k] for k in range(q))%q
        return xs,rows,cols,ws,S,A,B,Cc
    P=push(P,forms)
    assert all((x[5]+x[6]+x[7])%q==0 for x in P)
    def check_fibring(transpose):
        if transpose:
            xs=lambda z,i,j:z[0][j*q+i];rows=lambda z:z[2];cols=lambda z:z[1]
        else:xs=lambda z,i,j:z[0][i*q+j];rows=lambda z:z[1];cols=lambda z:z[2]
        hist=lambda z,j:(rows(z),tuple(xs(z,i,r) for r in range(j+1) for i in range(q)))
        lhs=sum_e([multi([push(P,lambda z,i=i,j=j:xs(z,i,j)) for i in range(q)],add,zero) for j in range(q)])
        rhs=multi([push(P,lambda z,i=i:rows(z)[i]) for i in range(q)],add,zero)+CMI(P,rows,cols,lambda z:z[4])
        residual=E()
        for j in range(q-1):
            # Conditional multidistance obtained from conditional entropies directly.
            term=HC(P,lambda z,j=j:cols(z)[j],lambda z,j=j:hist(z,j-1))-sum_e([HC(P,lambda z,i=i,j=j:xs(z,i,j),lambda z,j=j:hist(z,j-1)) for i in range(q)]).scale(F(1,q))
            rhs=rhs+term
            rr=CMI(P,lambda z,j=j:cols(z)[j+1:],lambda z,j=j:tuple(xs(z,i,j) for i in range(q)),lambda z,j=j:(hist(z,j-1),cols(z)[j]))
            C.ge('L2_residual_nonnegative',rr)
            residual=residual+rr
        C.eq('L2_exact_fibring',lhs-rhs-residual)
    check_fibring(False);check_fibring(True)
    C.eq('endgame_equal_conditional_entropy_A_C',HC(P,lambda z:z[5],lambda z:z[4])-HC(P,lambda z:z[7],lambda z:z[4]))
    if q%2:C.eq('endgame_equal_conditional_entropy_A_B',HC(P,lambda z:z[5],lambda z:z[4])-HC(P,lambda z:z[6],lambda z:z[4]))
    sig=[]
    for t in (7,6):
        v=E();dd=E()
        for mass,sub in conditional(P,lambda z,t=t:(z[t],z[4])):
            aa=push(sub,lambda z:z[5]);v=v+sigma(aa,add).scale(mass);dd=dd+multi([aa]*q,add,zero).scale(mass)
        sig.append(v);C.ge('endgame_D_conditional',v.scale(q-1)-dd)
    iab=CMI(P,lambda z:z[5],lambda z:z[6],lambda z:z[4]);iac=CMI(P,lambda z:z[5],lambda z:z[7],lambda z:z[4])
    if q%2:C.ge('endgame_odd_BSG',iab.scale(3)-sig[0])
    else:C.ge('endgame_even_BSG_cancellation',iab.scale(6)+iac.scale(3)-sig[0].scale(2)-sig[1])
    U=push(P,lambda z:z[1][0]);C.ge('endgame_I_A_S',multi([U]*q,add,zero)-MI(P,lambda z:z[5],lambda z:z[4]))
    print('array complete',q,'exact states',len(P),flush=True)

def bsg():
    for m in (2,3,4,5):
        add,neg,_,_=cyclic(m)
        for _ in range(40):
            pp={}
            for i in range(8):
                xy=(rng.randrange(m),rng.randrange(m));pp[xy]=pp.get(xy,F(0))+F(1,8)
            z=lambda xy:neg(add(*xy));ss=E()
            for w,p in conditional(pp,z):ss=ss+sigma(push(p,lambda xy:xy[0]),add).scale(w)
            rhs=MI(pp,lambda xy:xy[0],lambda xy:xy[1]).scale(3)+H(push(pp,z)).scale(2)-H(push(pp,lambda xy:xy[0]))-H(push(pp,lambda xy:xy[1]))
            C.ge('L6_BSG_general',rhs-ss)

def splitting():
    for a,b in ((2,3),(3,4),(4,5),(5,7),(2,9)):
        add=lambda x,y:((x[0]+y[0])%a,(x[1]+y[1])%b)
        neg=lambda x:(-x[0]%a,-x[1]%b)
        for _ in range(15):
            P={}
            for i in range(8):
                xy=(rng.randrange(a),rng.randrange(b));P[xy]=P.get(xy,F(0))+F(1,8)
            I=MI(P,lambda x:x[0],lambda x:x[1]);aP=push(P,lambda x:(0,a*x[1]%b))
            for sign in (-1,1):C.ge('T3_coprime_MI',H(conv(aP,P,lambda x,y:add(x,y if sign==1 else neg(y))))-H(P)-I)
            for ha,hb in (({0},{0}),(set(range(a)),{0}),({0},set(range(b))),(set(range(a)),set(range(b)))):
                U={x:F(1,len(ha)*len(hb)) for x in product(ha,hb)};noise=conv(P,U,lambda x,y:add(x,neg(y)))
                ap,an,_,_=cyclic(a);bp,bn,_,_=cyclic(b)
                p1=push(P,lambda x:x[0]);p2=push(P,lambda x:x[1])
                rhs=dist(p1,{x:F(1,len(ha)) for x in ha},ap,an)+dist(p2,{x:F(1,len(hb)) for x in hb},bp,bn)+I.scale(F(1,2))-MI(noise,lambda x:x[0],lambda x:x[1])
                C.eq('T3_exact_distance_decomposition',dist(P,U,add,neg)-rhs)

def main():
    start=time.time()
    for m in (2,3,4,5,6,8,9,12):tests_group(m)
    tests_group(2,2);tests_group(3,2)
    bsg();splitting()
    arrays(2,[law([1,2]),law([2,1])])
    arrays(3,[law([1,1,1]),law([1,2,0]),law([2,0,1])])
    arrays(3,[law([1,1,1]),law([1,2,1]),law([2,1,1])])
    arrays(4,[law([1,2,0,0]),law([2,1,0,0]),law([1,0,2,0]),law([0,1,0,2])])
    result={'probabilities':'exact fractions.Fraction','identities':'exact rational coefficients of integer logarithms; small integers prime-factorized','inequalities':'65-digit evaluation; finite tests only','checks':C.data,'elapsed_seconds':time.time()-start}
    Path('audit/pfr_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'checks':sum(r['checks'] for r in C.data.values()),'failures':sum(r['failures'] for r in C.data.values()),'seconds':result['elapsed_seconds']},indent=2))
if __name__=='__main__':main()
