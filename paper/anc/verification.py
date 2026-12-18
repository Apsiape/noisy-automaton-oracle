"""Alternative finite calculations. Run python -I -B verification.py after checks.py."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path


def surface():
    # The plus-box weight is 3^(-4*number of minuses + 2*internal minus pairs).
    # Enumerate the four complete checkerboard rows encoded in 12 bits.
    cells = range(6)
    edges = [(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)]
    def gibbs(m):
        pairs = sum(((m >> a) & (m >> b)) & 1 for a,b in edges)
        return Fraction(1, 3**(4*m.bit_count()-2*pairs))
    mass = [gibbs(m) for m in range(64)]
    cond = {}
    for i in (0,1):
        for kept in range(64):
            if kept & (21 << i):
                continue
            weights = [mass[kept | sum(((v>>j)&1) << (i+2*j) for j in range(3))] for v in range(8)]
            cond[i,kept] = [w / sum(weights) for w in weights]
    logged = [Fraction(0)] * 64
    for a,b,c,d in product(range(8),repeat=4):
        def spread(x):
            return (x & 1) | ((x & 2)<<1) | ((x & 4)<<2)
        s0, s1, s2, s3 = spread(a), spread(b)<<1, spread(c), spread(d)<<1
        # First two slices jointly Gibbs. Each later half-row conditional by
        # global summation, without evaluating a heat-bath formula.
        weight = mass[s0|s1] * cond[0,s1][c] * cond[1,s2][d]
        logged[(s0&1)|(s1&10)|(s2&20)|(s3&32)] += weight
    assert logged == mass
    return dict(all_plus=str(mass[0]/sum(mass)),partition=str(sum(mass)),states=len(mass),match=True)


def facets():
    # Enumerate sorted separator locations, then construct a canonical
    # path to one vertex for each point in each smaller face.
    sizes = {str(k):sum(1 for _ in combinations_with_replacement(range(61),5-k))
             for k in range(1,5)}
    graphs = 0
    for k in range(1,5):
        for fixed in combinations(range(6), k):
            free = sorted(set(range(6)) - set(fixed))
            pts = set(combinations_with_replacement(free,6))
            for p in pts:
                while p[-1] != free[0]:
                    q = (free[0],)+p[:-1]
                    assert q in pts and q < p
                    p = q
            graphs += 1
    return dict(intersection_sizes=sizes,scaled_graphs=graphs,match=True)


def widths():
    # Increment is the regular language (10)* (01) (00|11)* or (10)*,
    # with pairs read bottom first. Also allow whole-column holds.
    records = []
    for h in range(1,8):
        N = 1<<h
        edges = []
        for a,b in product(range(N),repeat=2):
            change = a^b
            if not change:
                edges.append((a,b))
                continue
            if change & (change+1):
                continue
            top = 1 << (change.bit_length()-1)
            if (a & (top-1)) == top-1 and ((b & top) or change == N-1):
                edges.append((a,b))
        dist = [1]+[2*N]*(N-1)
        for _ in range(N):
            for a,b in edges:
                dist[b] = min(dist[b],dist[a]+1)
        assert dist == list(range(1,N+1)) and all((b-a)%N in (0,1) for a,b in edges)
        records.append(dict(height=h,pairs=len(edges),min_width=dist[-1]))
    return dict(records=records,match=True)


def gaps():
    cases = 0
    for h in (1,2,3):
        length = 1<<h
        for bits in range(1<<13):
            stream = (bits<<1)|1  # sentinel
            # Suppress all candidates in the reach of any earlier candidate.
            marked = stream
            for i in range(1,length):
                marked &= ~(stream<<i)
            # Independently run the waiting-period automaton.
            forbidden = length-1
            for i in range(1,14):
                symbol = (stream >> i)&1
                assert bool((marked >> i)&1) == (symbol and not forbidden)
                forbidden = length-1 if symbol else max(0,forbidden-1)
            cases += 1
    return dict(candidate_words_with_heights=cases,match=True)

def stream():
    # Pull a conjunction backwards as a set of space-time literals.
    # Stream coordinate is unbounded. No periodic identification.
    cases = wins = 0
    for W,H in ((1,3),(3,1),(2,3),(3,3)):
        depth = 2*(W+H)+4
        def pull(x,y,k,t,b):
            if k == 'V':
                return {(x,y,t+b)}
            assert t > 0, 'initial value reachable'
            def prev(i,j,g):
                return pull(i,j,g,t-1,b+1)
            if k == 'A':
                return prev(x,y,'V') | (prev(x,y-1,'A') if y else set())
            if k == 'D':
                return prev(x,y,'A') if y==H-1 else prev(x,y+1,'D')
            if k == 'R':
                return prev(x,y,'D') | (prev(x-1,y,'R') if x else set())
            assert k == 'F'
            return prev(x,y,'R') if x==W-1 else prev(x+1,y,'F')
        rectangle = set(product(range(W),range(H),[depth]))
        for x,y,_ in rectangle:
            assert pull(x,y,'F',depth,0) == rectangle
            assert pull(x,y,'D',depth,0) == {p for p in rectangle if p[0]==x}
            assert pull(x,y,'A',depth,0) == {(x,j,depth) for j in range(y+1)}
        cases += 2 * (1 << len(rectangle))
        wins += 2
    return dict(initialized_arrays=cases,all_wins=wins,match=True)


def histories():
    # Evaluate all truth tables in parallel. A missing terminal site loses.
    # Work with the dual condition "there is a demand such that every
    # response loses". Count minimal wins via single-deletion sensitivity.
    records = []
    for depth in (1,2,3):
        size = 3*(depth+1)
        total = 1 << size
        leaves = [sum(1<<m for m in range(total) if not (m>>i & 1)) for i in range(size)]
        def loss(x,z,n):
            if n==0:
                return leaves[x*3+z%3]
            def fail(i):
                return loss(i,z,n-1) & loss(i,z+1,n-1)
            return fail(x) | fail(x+1)
        win = ((1<<total)-1) ^ loss(0,0,depth)
        minimal = win
        for i in range(size):
            minimal &= ~( (win & leaves[i]) << (1<<i) )
        records.append(dict(depth=depth,successful_leaves=win.bit_count(),
                            minimal_certificates=minimal.bit_count()))
    return dict(records=records,match=True)


if __name__ == '__main__':
    fresh = dict(ising=surface(),simplex=facets(),counter=widths(),
                 partition=gaps(),alarm=stream(),histories=histories())
    ref = json.loads(Path(__file__).with_name('checks.run.json').read_text(encoding='utf-8'))
    assert set(fresh) == set(ref)
    for name, row in fresh.items():
        assert row == ref[name], (name,row,ref[name])
        print(name, 'matched', row)
