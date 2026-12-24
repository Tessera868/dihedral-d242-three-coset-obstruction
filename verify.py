from itertools import combinations
import numpy as np
from math import prod
P=11
PR=[13,17,19,23,29,31,37,41,43,47,53,59]
assert prod(PR)>14**11
def comp(n,k):
    for cuts in combinations(range(n+k-1),k-1):
        c=(-1,)+cuts+(n+k-1,)
        yield tuple(c[i+1]-c[i]-1 for i in range(k))
def xreps(a):
    rem=set()
    for supp in combinations(range(P),3):
        for cnt in comp(a-3,3):
            x=[0]*P
            for i,v in zip(supp,cnt):x[i]=v+1
            if max(x)<=P:rem.add(tuple(x))
    out=[]
    while rem:
        x=min(rem);out.append(x)
        for u in range(1,P):
            for t in range(P):rem.discard(tuple(x[(u*i+t)%P] for i in range(P)))
    return out
def inv(x,q):
    M=[[x[(i-j)%P]%q for j in range(P)]+[int(i==0)] for i in range(P)]
    for j in range(P):
        i=next((i for i in range(j,P) if M[i][j]),None)
        if i is None:return None
        M[i],M[j]=M[j],M[i]
        z=pow(M[j][j],-1,q);M[j]=[t*z%q for t in M[j]]
        for i in range(P):
            if i!=j:
                z=M[i][j];M[i]=[(u-z*v)%q for u,v in zip(M[i],M[j])]
    return tuple(row[-1] for row in M)
def project(a):
    b=23-a;e=a*b-121
    R=[x for x in comp(e,P) if x==min(x[t:]+x[:t] for t in range(P))]
    RR=np.array(R,dtype=np.int64)+P;out=[]
    for x in xreps(a):
        for q in PR:
            v=inv(x,q)
            if v is not None:break
        else:raise AssertionError('no invertible prime')
        M=np.array([[v[(i-j)%P] for i in range(P)] for j in range(P)])
        yy=(RR@M)%q
        for j in np.where((yy<=P).all(axis=1)&(yy.sum(axis=1)==b))[0]:
            y=tuple(map(int,yy[j]));r=R[j]
            if all(sum(x[i]*y[(k-i)%P] for i in range(P))==P+r[k] for k in range(P)):
                out.append((x,y))
    return out
R={a:project(a) for a in range(9,15)}
assert [len(R[a]) for a in range(9,15)]==[0,0,74,85,0,0]
assert all(y==(1,)*P for x,y in R[12])
near=[x for x,y in R[11] if all(y)]
assert len(near)==70 and len(set(near))==70
assert all(sorted(y)==[1]*10+[2] for x,y in R[11] if all(y))
exceptions=[(x,y) for x,y in R[11] if not all(y)]
assert set(exceptions)=={((0,)*8+s,(2,1,1,1,1,1,1,1,1,2,0)) for s in [(1,5,5),(2,5,4),(3,4,4),(3,5,3)]}
print('PROJECTION', [len(R[a]) for a in range(9,15)])
from itertools import product
FULL=(1<<P)-1;Z=set(range(P*P))
rot=lambda m,d:((m<<(d%P))|(m>>(P-d%P)))&FULL
masks={s:[sum(1<<i for i in q) for q in combinations(range(P),s)] for s in range(1,11)}
reps={s:[m for m in ms if m==min(rot(m,d) for d in range(P))] for s,ms in masks.items()}
cache={}
def parts(sizes):
    if sizes not in cache:
        out=[]
        for a in reps[sizes[0]]:
            av=[i for i in range(P) if not a>>i&1]
            for q in combinations(av,sizes[1]):
                b=sum(1<<i for i in q);c=FULL^a^b
                ds=tuple((u,v) for u in range(P) if not(a&rot(b,u)) for v in range(P) if (a|rot(b,u)|rot(c,v))==FULL)
                assert (0,0) in ds
                out.append((a,b,c,ds))
        cache[sizes]=out
    return cache[sizes]
def solve(x,y):
    inds=tuple(sorted((i for i in range(P) if x[i]),key=lambda i:(-x[i],i)))
    sizes=tuple(x[i] for i in inds)
    ordinary=[j for j in range(P) if all(y[(j-i)%P]==1 for i in inds)]
    anchor=ordinary[0];ak=tuple((anchor-i)%P for i in inds);ac=tuple((i+k)//P for i,k in zip(inds,ak))
    single={k for k in range(P) if y[k]==1};double={k for k in range(P) if y[k]==2};assert all(v in (0,1,2) for v in y)
    assert {(j-i)%P for j in ordinary for i in inds}==single
    constraints=[]
    for j in ordinary[1:]:
        ks=tuple((j-i)%P for i in inds);cs=tuple((i+k)//P for i,k in zip(inds,ks))
        o=tuple((ac[t]-cs[t])-(ac[0]-cs[0]) for t in (1,2));constraints.append((ks,o))
    counts=[0,0,0,0]
    pairlist=list(combinations(range(P),2))
    for p0,p1,p2,RR in parts(sizes):
        for t2 in range(P):
            counts[0]+=1
            AH=tuple(rot(m,-t-ac[i]) for i,(m,t) in enumerate(zip((p0,p1,p2),(0,0,t2))))
            A={i+P*h for i,ah in zip(inds,AH) for h in range(P) if ah>>h&1}
            B=[-1]*P
            for k,t in zip(ak,(0,0,t2)):B[k]=t
            rels=[(ks,tuple(((u+dy)%P,(v+dz+t2)%P) for u,v in RR)) for ks,(dy,dz) in constraints]
            def finish():
                counts[2]+=1
                assert all(B[k]>=0 for k in single)
                BB={k+P*B[k] for k in single}
                clauses=[]
                for j in range(P):
                    if j in ordinary:continue
                    m=0;z={}
                    for i,ah in zip(inds,AH):
                        k=(j-i)%P;c=(i+k)//P
                        if y[k]==1:m|=rot(ah,B[k]+c)
                        elif y[k]==2:z[k]=rot(ah,c)
                    clauses.append((m,z))
                if any(m!=FULL for m,z in clauses if not z):return
                dk=sorted(double);poss=[]
                for k in dk:
                    poss.append([(u,v) for u,v in pairlist if all((m|rot(z[k],u)|rot(z[k],v))==FULL for m,z in clauses if set(z)=={k})])
                for choice in product(*poss):
                    q=dict(zip(dk,choice))
                    for m,z in clauses:
                        for k,mask in z.items():
                            u,v=q[k];m|=rot(mask,u)|rot(mask,v)
                        if m!=FULL:break
                    else:
                        C=BB|{k+P*v for k,t in q.items() for v in t}
                        assert len(A)==11 and len(C)==12 and {(a+b)%(P*P) for a in A for b in C}==Z
                        counts[3]+=1
                        assert {(a-b)%(P*P) for D in (A,C) for a in D for b in D}!=Z,(A,C)
            def dfs(rest):
                counts[1]+=1
                if not rest:finish();return
                i=max(rest,key=lambda j:sum(B[k]>=0 for k in rels[j][0]))
                ks,ds=rels[i];rest2=tuple(j for j in rest if j!=i)
                fixed=[t for t,k in enumerate(ks) if B[k]>=0]
                for d1,d2 in ds:
                    d=(0,d1,d2)
                    t0=((B[ks[fixed[0]]]-d[fixed[0]])%P,) if fixed else range(P)
                    for r0 in t0:
                        vals=tuple((r0+v)%P for v in d)
                        if any(B[ks[t]]!=vals[t] for t in fixed):continue
                        todo=[t for t in range(3) if t not in fixed]
                        for t in todo:B[ks[t]]=vals[t]
                        dfs(rest2)
                        for t in todo:B[ks[t]]=-1
            dfs(tuple(range(len(rels))))
    return counts

tally=[0]*4
for x in near:tally=[a+b for a,b in zip(tally,solve(x,(2,)+(1,)*10))]
assert tally==[269335,596544,8939,2373]
print('NEAR',tally)
for s,expected in zip([(1,5,5),(2,5,4),(3,4,4),(3,5,3)],[[2772,4042,252,1],[6930,10110,630,6],[11550,16850,1050,1],[9240,13510,840,10]]):
    got=solve((0,)*8+s,(2,1,1,1,1,1,1,1,1,2,0))
    assert got==expected
    print('EXCEPTION',s,got)
