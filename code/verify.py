#!/usr/bin/env python3
"""Construct the finite graphs and check their positive witnesses over Q.

Requires Python 3.10+ and SymPy. No solver and no random choices.
Run python verify.py --emit to export the k=4 witness. Pass --k 5 etc.
The general impossibility and undecidability proofs are separate.
"""
import argparse
from itertools import combinations, permutations, product
import json
from pathlib import Path
from sympy import eye, zeros, diag, Matrix, Rational, kronecker_product as kron

I, O = eye(4), zeros(4)
E = I[:, :3]
a = Matrix([1, 1, 1, 0])
plane = E*E.T - a*a.T/3
frame = [(plane*E[:,i])*(plane*E[:,i]).T for i in range(3)]
assert sum(frame, O) == plane and plane.rank() == 2
assert all(f*f == Rational(2,3)*f for f in frame)

def ray(v):
    v = Matrix(v)
    return v*v.T/(v.T*v)[0]

class Graph:
    def __init__(self, k):
        assert k >= 4
        self.k, self.row, self.edges, self.var = k, {}, set(), {}
        self.cliques, self.triples, self.cross = [], [], []
        self.anchors = [f'a{i}' for i in range(1,k+1)]
        for i, name in enumerate(self.anchors, 1):
            self.add(name, {i:I})
        self.clique(self.anchors)
    def add(self, name, effects):
        assert name not in self.row
        self.row[name] = [effects.get(c,O) for c in range(1,self.k+1)]
        if not name.startswith('a'):
            for t in self.anchors[4:]:
                self.edge(name, t)
    def edge(self, u, v):
        assert u != v and u in self.row and v in self.row
        self.edges.add(tuple(sorted([u,v])))
    def clique(self, names):
        assert len(names) == self.k and len(set(names)) == self.k
        self.cliques.append(list(names))
        for u,v in combinations(names,2):
            self.edge(u,v)
    @staticmethod
    def port(p,i,j):
        if p.startswith('~'):
            return Graph.port(p[1:],j,i)
        return f'p.{p}.{i}{j}'
    def val(self,p):
        return I-self.var[p[1:]] if p.startswith('~') else self.var[p]
    def variable(self, p, M):
        assert p not in self.var and M == M.T and M*M == M
        self.var[p]=M
        for i,j in permutations(range(1,5),2):
            v = self.port(p,i,j)
            self.add(v, {i:M, j:I-M})
            for t in range(1,5):
                if t not in (i,j):
                    self.edge(v,f'a{t}')
        for i,j,h in permutations(range(1,5),3):
            if i == min(i,j,h):
                self.clique([self.port(p,i,j),self.port(p,j,h),self.port(p,h,i)]
                            +[f'a{t}' for t in range(1,self.k+1) if t not in (i,j,h)])
        return p
    def orthogonal(self,p,q):
        assert self.val(p)*self.val(q) == O
        self.cross.append((p,q))
        self.edge(self.port(p,1,2),self.port(q,1,3))
    def triple(self,p,q,r):
        assert self.val(p)+self.val(q)+self.val(r)==I
        w=f't{len(self.triples)+1}'
        self.triples.append((p,q,r))
        self.add(w,{i:self.val(x) for i,x in enumerate((p,q,r),1)})
        for a1,a2 in combinations([p,q,r],2):
            self.orthogonal(a1,a2)
        self.edge(w,'a4')
        for i,x in enumerate([p,q,r],1):
            self.edge(w,self.port(x,4,i))
    def plus(self,p,q,r):
        """Impose p+q=r with p,q orthogonal. r may itself be negated."""
        self.triple(p,q, r[1:] if r.startswith('~') else '~'+r)
    def add_source_graph(self,n,edges,colors):
        # If colors=None the supplied protocol always uses the disabled branch.
        # A given proper classical 3-coloring also lets us test the enabled branch.
        on=colors is not None
        self.variable('D',I if on else O)
        for v in range(n):
            if on:
                assert colors[v] in (0,1,2)
            cells=[self.variable(f'f{v}_{i}', I if on and colors[v]==i else O)
                   for i in range(3)]
            self.variable(f's{v}',self.val(cells[0])+self.val(cells[1]))
            self.plus(cells[0],cells[1],f's{v}')
            self.plus(f's{v}',cells[2],'D')
        for v,w in edges:
            assert 0<=v<w<n
            for i in range(3):
                self.orthogonal(f'f{v}_{i}',f'f{w}_{i}')
    def verify(self, on=False):
        # Exact positivity: every effect is a real symmetric projection or
        # a positive 2/3 multiple of one. Check edge products entry by entry.
        if not __debug__:
            raise RuntimeError("Verifying requires assertions")
        tested=set()
        for u,L in self.row.items():
            assert sum(L,O)==I
            for M in L:
                key=tuple(M)
                if key not in tested:
                    assert M==M.T and (M*M==M or M*M==Rational(2,3)*M)
                    tested.add(key)
                if u!='x' or on:
                    assert M*M==M
        for u,v in self.edges:
            for A,B in zip(self.row[u],self.row[v]):
                assert A*B==O, (u,v)
        assert set().union(*map(set,self.cliques))==set(self.anchors)|{n for n in self.row if n.startswith('p.')}
        classical={v: (int(v[1:]) if v in self.anchors else
                       int(v[-1]) if v.startswith('p.') else self.k+1)
                   for v in self.row}
        assert all(classical[u]!=classical[v] for u,v in self.edges)
        if not on:
            assert sum(M*M!=M for M in self.row['x'])==3
            # A spare symbol assigned solely to x gives a projective coloring.
            extra={u:([O]*self.k+[I] if u=='x' else L+[O]) for u,L in self.row.items()}
            assert all(sum(L,O)==I and all(M*M==M for M in L) for L in extra.values())
            assert all(all(A*B==O for A,B in zip(extra[u],extra[v])) for u,v in self.edges)
        print(f'PASS k={self.k} n={len(self.row)} m={len(self.edges)} '
              f'variables={len(self.var)} triples={len(self.triples)} '
              f'projective_rows={len(self.row)-(not on)}')
    def emit(self, path):
        matrices, code, rows = [], {}, {}
        for v, row in self.row.items():
            rows[v]=[]
            for M in row:
                key=tuple(M)
                if key not in code:
                    code[key]=len(matrices)
                    matrices.append([[str(x) for x in r] for r in M.tolist()])
                rows[v].append(code[key])
        payload=dict(k=self.k,dimension=4,matrices=matrices,rows=rows,
                     edges=sorted(self.edges),anchors=self.anchors,
                     variables=list(self.var),triples=self.triples,
                     orthogonality=self.cross,cliques=self.cliques)
        Path(path).write_text(json.dumps(payload,sort_keys=True,separators=(',',':'))+'\n')

def build(k=4, source=None, colors=None):
    g=Graph(k)
    z,x=diag(1,-1), Matrix([[0,1],[1,0]])
    A,B,C,D=kron(z,eye(2)),kron(eye(2),z),kron(eye(2),x),kron(x,eye(2))
    square=[[A,B,A*B],[C,D,C*D],[A*C,B*D,A*C*B*D]]
    for i,j in product(range(3),repeat=2):
        g.variable(f'm{i+1}{j+1}',(I+square[i][j])/2)
    for axis in 'rc':
        for h in range(3):
            tag=axis+str(h+1)
            names=[f'm{h+1}{j+1}' if axis=='r' else f'm{j+1}{h+1}' for j in range(3)]
            p,q,r=names
            for sign1,sign2 in product('+-',repeat=2):
                P=g.val(('~' if sign1=='-' else '')+p)
                Q=g.val(('~' if sign2=='-' else '')+q)
                g.variable(tag+sign1+sign2,P*Q)
            pp,pm,mp,mm=[tag+s for s in ('++','+-','-+','--')]
            # The four joint atoms partition I. Row products are +I,
            # column products are +I,+I,-I.
            g.plus(pp,pm,p)
            g.plus(mp,mm,'~'+p)
            g.plus(pp,mp,q)
            if tag=='c3':
                g.plus(pm,mp,r)
            else:
                g.plus(pp,mm,r)
    for label,v in [('r1++',[1,0,0,0]),('r1--',[0,0,0,1]),
                    ('r2++',[1,1,1,1]),('c3-+',[0,1,1,0]),
                    ('c3--',[0,1,-1,0]),('c2+-',[1,0,-1,0]),('c1+-',[1,-1,0,0])]:
        assert g.val(label)==ray(v), label
    g.variable('T',g.val('r1++')+g.val('c3-+'))
    g.plus('r1++','c3-+','T')
    g.variable('U',ray(a))
    g.variable('R',ray([-2,1,1,0]))
    g.plus('U','R','T')
    g.orthogonal('U','c1+-')
    g.orthogonal('R','r2++')
    g.variable('B',I-plane)
    g.plus('U','r1--','B')
    if source is not None:
        g.add_source_graph(*source,colors)
    else:
        assert colors is None
    on=colors is not None
    guards=[]
    for i,l in enumerate(['c3--','c2+-','c1+-'],1):
        if source is not None:
            e=g.variable(f'E{i}',g.val(l) if on else O)
            f=g.variable(f'F{i}',O if on else g.val(l))
            g.orthogonal(e,'~D')
            g.plus(e,f,l)
            l=f
        guard=g.variable(f'G{i}',g.val('B')+g.val(l))
        g.plus('B',l,guard)
        guards.append(guard)
    g.add('x', {1:plane,4:I-plane} if on else {1:frame[0],2:frame[1],3:frame[2],4:I-plane})
    for i,guard in enumerate(guards,1):
        g.edge('x',g.port(guard,i,4))
    return g

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use optimized Python. Assertions are required.')
    ap=argparse.ArgumentParser()
    ap.add_argument('--k',type=int,default=4)
    ap.add_argument('--emit',action='store_true')
    ap.add_argument('--switch-test',action='store_true')
    args=ap.parse_args()
    graph=build(args.k)
    graph.verify()
    if args.emit:
        graph.emit(f'G{args.k}.json')
    if args.switch_test:
        k3=(3,list(combinations(range(3),2)))
        k4=(4,list(combinations(range(4),2)))
        disabled=build(args.k,k3)
        enabled=build(args.k,k3,[0,1,2])
        assert disabled.edges==enabled.edges and list(disabled.row)==list(enabled.row)
        disabled.verify()
        enabled.verify(True)
        build(args.k,k4).verify()
