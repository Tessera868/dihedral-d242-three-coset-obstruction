"""Independent lift audit via linear sum equations before partition checks.
Reads independent projection profiles rather than the principal solver.
"""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from pathlib import Path

P=11
FULL=(1<<P)-1
Z=set(range(P*P))
ROT=[[((m<<d)|(m>>(P-d)))&FULL for d in range(P)]for m in range(1<<P)]
def rot(m,d):return ROT[m][d%P]
def elems(mask):return [i for i in range(P)if mask>>i&1]
def bits(xs):return sum(1<<i for i in xs)

@lru_cache(None)
def partitions(sizes):
    p=[]
    # Independent translation representative chosen lexicographically in
    # sorted element-list coordinates (not by minimum binary integer).
    for A in combinations(range(P),sizes[0]):
        if A!=min(tuple(sorted((u+t)%P for u in A)) for t in range(P)):continue
        remaining=[i for i in range(P) if i not in A]
        ma=bits(A)
        for B in combinations(remaining,sizes[1]):
            mb=bits(B)
            mc=FULL^ma^mb
            p.append((ma,mb,mc))
    return p

def linear_solve(M,n):
    # RREF modulo 11; enumerate free coordinates when rank-deficient.
    M=[[v%P for v in row] for row in M]
    lead=[]
    for c in range(n):
        i=next((i for i in range(len(lead),len(M)) if M[i][c]),None)
        if i is None:continue
        j=len(lead);M[i],M[j]=M[j],M[i]
        z=pow(M[j][c],-1,P);M[j]=[z*t%P for t in M[j]]
        for i in range(len(M)):
            if i==j:continue
            z=M[i][c]
            if z:M[i]=[(a-z*b)%P for a,b in zip(M[i],M[j])]
        lead.append(c)
    if any(not any(row[:-1]) and row[-1] for row in M):return
    free=[i for i in range(n)if i not in lead]
    for vals in product(range(P),repeat=len(free)):
        sol=[0]*n
        for i,v in zip(free,vals):sol[i]=v
        for j,c in enumerate(lead):
            sol[c]=(M[j][-1]-sum(M[j][i]*sol[i] for i in free))%P
        yield tuple(sol)

@lru_cache(None)
def union_pairs(mask):
    return tuple(((u,v),rot(mask,u)|rot(mask,v)) for u,v in combinations(range(P),2))

def lift(x,y):
    inds=tuple(sorted((i for i in range(P)if x[i]),key=lambda i:(-x[i],i)))
    sizes=[x[i] for i in inds]
    assert sum(sizes)==11 and sum(y)==12
    singles=[k for k in range(P)if y[k]==1]
    doubles=[k for k in range(P)if y[k]==2]
    assert all(v<=2 for v in y)
    ordinary=[j for j in range(P)if all(y[(j-i)%P]==1 for i in inds)]
    nonordinary=[j for j in range(P)if j not in ordinary]
    keys={j:tuple((j-i)%P for i in inds) for j in range(P)}
    carries={j:tuple((i+k)//P for i,k in zip(inds,keys[j]))for j in range(P)}
    j0=ordinary[0]
    ak=keys[j0]; ac=carries[j0]
    unknown=[k for k in singles if k not in ak]
    U={v:k for k,v in enumerate(unknown)}
    count=Counter()
    for t2 in range(P):
        fixed=dict(zip(ak,(0,0,t2)))
        anchor=tuple(fixed[k]+c for k,c in zip(ak,ac))
        expected=sum(s*t for s,t in zip(sizes,anchor))
        M=[]
        for j in ordinary[1:]:
            row=[0]*len(unknown)
            rhs=expected-sum(s*c for s,c in zip(sizes,carries[j]))
            for s,k in zip(sizes,keys[j]):
                if k in fixed:rhs-=s*fixed[k]
                else:row[U[k]]+=s
            M.append(row+[rhs])
        for v in linear_solve(M,len(unknown)):
            B=fixed|dict(zip(unknown,v))
            assert set(B)==set(singles)
            count['linear']+=1
            offsets={j:tuple(B[k]+c-t for k,c,t in zip(keys[j],carries[j],anchor)) for j in ordinary[1:]}
            for u in offsets.values():assert sum(s*t for s,t in zip(sizes,u))%P==0
            for blocks in partitions(tuple(sizes)):
                count['partitions']+=1
                if any((rot(blocks[0],d[0])|rot(blocks[1],d[1])|rot(blocks[2],d[2]))!=FULL for d in offsets.values()):
                    continue
                count['ordinary']+=1
                A_masks=[rot(m,-t)for m,t in zip(blocks,anchor)]
                A={i+P*h for i,m in zip(inds,A_masks)for h in elems(m)}
                B0={k+P*t for k,t in B.items()}
                # For each still-unsettled projected sum, add known
                # singleton contributions and keep the distinct unknown
                # double contributions. This uses actual lifts/carries.
                cells={}
                for j in nonordinary:
                    fixedmask=0;unpinned={}
                    for m,k,c in zip(A_masks,keys[j],carries[j]):
                        if k in B:fixedmask|=rot(m,B[k]+c)
                        elif k in doubles:unpinned[k]=rot(m,c)
                    cells[j]=(fixedmask,unpinned)
                if any(base!=FULL for base,un in cells.values() if not un):continue
                options={}
                for k in doubles:
                    single_clauses=[(base,un[k]) for base,un in cells.values() if set(un)=={k}]
                    opts=[]
                    for u,v in combinations(range(P),2):
                        if all((base|rot(mask,u)|rot(mask,v))==FULL for base,mask in single_clauses):
                            opts.append((u,v))
                    options[k]=opts
                for choices in product(*(options[k] for k in doubles)):
                    lifts=dict(zip(doubles,choices))
                    ok=True
                    for base,un in cells.values():
                        for k,mask in un.items():
                            u,v=lifts[k]
                            base|=rot(mask,u)|rot(mask,v)
                        if base!=FULL:ok=False;break
                    if not ok:continue
                    C=B0|{k+P*t for k,vs in lifts.items() for t in vs}
                    assert len(A)==11 and len(C)==12
                    assert {(u+v)%(P*P) for u,v in product(A,C)}==Z
                    count['mixed']+=1
                    assert {(u-v)%(P*P)for D in (A,C) for u,v in product(D,D)}!=Z
    return count
profiles=[]
for line in Path('PROFILES.tsv').read_text().splitlines():
    data=tuple(map(int,line.split()))
    if data[0]==11:profiles.append((data[1:12],data[12:]))
near=[];exception=[]
for x,y in profiles:
    if min(y)>0:
        assert sorted(y)==[1]*10+[2]
        near.append((x,(2,)+(1,)*10))
    else:exception.append((x,y))
assert len(near)==70 and len(exception)==4
tally=Counter()
for j,(x,y) in enumerate(near):
    cnt=lift(x,y)
    tally.update(cnt)
print("NEAR",dict(tally))
assert tally['ordinary']==8939 and tally['mixed']==2373
final=Counter()
for x,y in sorted(exception):
    cnt=lift(x,y)
    final.update(cnt)
    print("EXCEPTION",x[-3:],dict(cnt))
assert final['ordinary']==2772 and final['mixed']==18
print("EXCEPTIONS TOTAL",dict(final))
print("PASS all independent linear-equation lift profiles and direct mixed/rotation checks")
