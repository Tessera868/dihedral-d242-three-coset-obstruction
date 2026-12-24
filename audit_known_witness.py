"""Check the previously published size-24 witness in actual polygon permutations."""
n=121
U=list(range(0,n,11))
V=[4,22,23,28,31,35,43,57,63,73,79,80,82]
# Follow the cited paper's convention: r^a and s r^b.
def ro(a):return tuple((a+i)%n for i in range(n))
def refl(b):return tuple((-i-b)%n for i in range(n))
def inverse(p):
    q=[0]*n
    for i,j in enumerate(p):q[j]=i
    return tuple(q)
S=[ro(a) for a in U]+[refl(b) for b in V]
G={ro(i)for i in range(n)}|{refl(i)for i in range(n)}
Q={tuple(p[q[i]]for i in range(n))for p in S for q in map(inverse,S)}
assert len(S)==len(set(S))==24 and Q==G
print("PASS 24-element prior witness covers all 242 group elements; no new bound on minimum asserted")
