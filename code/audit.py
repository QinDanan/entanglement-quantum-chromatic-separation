#!/usr/bin/env python3
"""Read G4.json without importing the generator or any external module."""
import json
from pathlib import Path
from fractions import Fraction
from math import lcm
from itertools import product, permutations, combinations

if not __debug__:
    raise SystemExit("Python assertions must be enabled")
d=json.loads((Path(__file__).resolve().parent.parent / 'artifacts' / 'G4.json').read_text())
assert (d["k"],d["dimension"])==(4,4)
R=d["rows"]
edges=set(map(tuple,d['edges']))
assert len(R)==515 and len(edges)==len(d['edges'])==2141
assert all(u<v and u in R and v in R for u,v in edges)
# Scale every effect to one common denominator. All checks below use integers.
table=[tuple(Fraction(x) for r in m for x in r) for m in d["matrices"]]
L=lcm(*(a.denominator for m in table for a in m))
M=[tuple(int(L*a) for a in m) for m in table]
assert len(M)==len(set(M)) and all(len(m)==16 for m in M)
idx=list(product(range(4),repeat=2))
unit=tuple(L*int(i==j) for i,j in idx)
def mult(A,B):
    return tuple(sum(A[4*i+h]*B[4*h+j] for h in range(4)) for i,j in idx)
pvm=set()
for t,A in enumerate(M):
    assert all(A[4*i+j]==A[4*j+i] for i,j in idx)
    sq=mult(A,A)
    if all(x==L*y for x,y in zip(sq,A)):
        pvm.add(t)
    else:
        assert all(3*x==2*L*y for x,y in zip(sq,A))
for u,row in R.items():
    assert len(row)==4 and all(0<=t<len(M) for t in row)
    assert tuple(map(sum,zip(*(M[t] for t in row))))==unit
    assert len([t for t in row if t not in pvm])==(3 if u=='x' else 0)
for u,v in edges:
    for i,j in zip(R[u],R[v]):
        assert not any(mult(M[i],M[j]))
def col(u):
    if u.startswith('a'):
        return int(u[-1])
    if u.startswith('p.'):
        return int(u[-1])
    return 5
assert all(col(u)!=col(v) for u,v in edges)
# Rebuild the graph from the stated constraints, without using the metadata
# on cliques, triples or orthogonality supplied in the file.
V=set()
F=set()
def link(u,v):
    V.update([u,v])
    F.add(tuple(sorted((u,v))))
def all_pairs(it):
    for u,v in combinations(it,2):
        link(u,v)
def port(p,i,j):
    return 'p.'+(p[1:]+'.'+str(j)+str(i) if p[0]=='~' else p+'.'+str(i)+str(j))
def ort(p,q):
    link(port(p,1,2),port(q,1,3))
T=[]
vars=['m'+str(i)+str(j) for i,j in product(range(1,4),repeat=2)]
for axis in ('r','c'):
    for line in '123':
        t=axis+line
        aa,ab,ba,bb=[t+z for z in ('++','+-','-+','--')]
        vars.extend([aa,ab,ba,bb])
        p,q,r=['m'+(line+j if axis=='r' else j+line) for j in '123']
        T.extend([(aa,ab,'~'+p),(ba,bb,p),(aa,ba,'~'+q),
                  (ab,ba,'~'+r) if t=='c3' else (aa,bb,'~'+r)])
vars+=['T','U','R','B','G1','G2','G3']
T+=[('r1++','c3-+','~T'),('U','R','~T'),('U','r1--','~B'),
    ('B','c3--','~G1'),('B','c2+-','~G2'),('B','c1+-','~G3')]
all_pairs(['a1','a2','a3','a4'])
for p in vars:
    for i,j,h,z in permutations(range(1,5)):
        all_pairs([port(p,i,j),port(p,j,h),port(p,h,i),'a'+str(z)])
for n,tr in enumerate(T,1):
    w='t'+str(n)
    link(w,'a4')
    for i,p in enumerate(tr,1):
        link(w,port(p,4,i))
    for p,q in combinations(tr,2):
        ort(p,q)
ort('U','c1+-')
ort('R','r2++')
for i in range(1,4):
    link('x',port('G'+str(i),i,4))
assert V==set(R) and F==edges
assert list(map(list,T))==d['triples'] and vars==d['variables']
listed_cliques = [frozenset(C) for C in d['cliques']]
assert len(listed_cliques)==321 and len(set(listed_cliques))==321
assert all(len(C)==4 and all(tuple(sorted(e)) in F for e in combinations(C,2)) for C in listed_cliques)
# Exhaustively enumerate all 4-cliques and verify no 5-clique exists in G4.
adj = {u: set() for u in V}
for u, v in F:
    adj[u].add(v)
    adj[v].add(u)
all_k4 = set()
for u in sorted(V):
    nu = [v for v in adj[u] if v > u]
    for v in nu:
        common_uv = [w for w in adj[v] if w > v and w in adj[u]]
        for w in common_uv:
            common_uvw = [z for z in adj[w] if z > w and z in adj[u] and z in adj[v]]
            for z in common_uvw:
                all_k4.add(frozenset((u, v, w, z)))
                assert not any(t > z and t in adj[u] and t in adj[v] and t in adj[w] for t in adj[z])
assert all_k4 == set(listed_cliques)
print(f"PASS G4: {len(V)} vertices, {len(F)} edges, {len(M)} effects, denominator {L}")
print(f"PASS {len(edges)*4} zero products, PSD, normalization, classical 5-coloring")
print("PASS independent reconstruction of all vertices, edges, and all 321 4-cliques (no 5-clique)")
