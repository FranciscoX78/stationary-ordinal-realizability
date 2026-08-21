from itertools import permutations, product
from collections import defaultdict, Counter
import networkx as nx


def pat(seq):
    s=sorted(seq)
    r={x:i+1 for i,x in enumerate(s)}
    return tuple(r[x] for x in seq)

def pre(e): return pat(e[:-1])
def suf(e): return pat(e[1:])

def canon_edges(es):
    es=tuple(es); return min(es[i:]+es[:i] for i in range(len(es)))

# Independent m=4 cycle enumeration: enumerate vertex cycles in collapsed DiGraph,
# then take the Cartesian product of all parallel edge labels on the cycle.
m=4
V=list(permutations(range(1,m)))
E=list(permutations(range(1,m+1)))
labels=defaultdict(list)
G=nx.DiGraph()
G.add_nodes_from(V)
for e in E:
    u,v=pre(e),suf(e)
    labels[(u,v)].append(e)
    G.add_edge(u,v)

vertex_cycles=[]
for cyc in nx.simple_cycles(G):
    # networkx returns each directed vertex cycle once up to rotation
    vertex_cycles.append(tuple(cyc))

labeled=set()
for vc in vertex_cycles:
    opts=[]
    L=len(vc)
    for i,u in enumerate(vc):
        v=vc[(i+1)%L]
        opts.append(labels[(u,v)])
    for choice in product(*opts):
        labeled.add(canon_edges(choice))

# phase graph independent via networkx DAG test
def phase_graph(c):
    ell=len(c)
    D=nx.DiGraph(); D.add_nodes_from(range(ell))
    for r,e in enumerate(c):
        for i in range(m):
            for j in range(m):
                if e[i]<e[j]:
                    D.add_edge((r+i)%ell,(r+j)%ell)
    return D
real={c for c in labeled if nx.is_directed_acyclic_graph(phase_graph(c))}

# Independent word enumeration, without fixing 1 in first position; quotient after.
word_cycles=set()
for ell in (4,5,6):
    for w in permutations(range(1,ell+1)):
        es=[]; states=[]; ok=True
        for r in range(ell):
            win=[w[(r+i)%ell] for i in range(4)]
            e=pat(win); es.append(e); states.append(pre(e))
        if len(set(states))==ell:
            word_cycles.add(canon_edges(tuple(es)))

print('collapsed vertex cycles:', len(vertex_cycles), Counter(map(len,vertex_cycles)))
print('labeled cycles:', len(labeled), Counter(map(len,labeled)))
print('acyclic/realizable:', len(real), Counter(map(len,real)))
print('word cycles:', len(word_cycles), Counter(map(len,word_cycles)))
print('sets equal:', real==word_cycles)
assert len(labeled)==160
assert len(real)==30
assert real==word_cycles

# universal family check to 200
def universal(m): return tuple(list(range(1,m-1))+[m,m-1])
for m in range(4,201):
    w=universal(m)
    states=[pat([w[(r+i)%m] for i in range(m-1)]) for r in range(m)]
    edges=[pat([w[(r+i)%m] for i in range(m)]) for r in range(m)]
    assert len(set(states))==m
    assert all(suf(edges[r])==pre(edges[(r+1)%m]) for r in range(m))
print('universal family checked m=4..200')
