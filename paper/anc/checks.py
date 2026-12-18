"""Finite checks for the noisy automaton. Run python -I -B checks.py.
No external modules or random sampling. The engines use different descriptions.
"""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import product, combinations
from math import comb
from pathlib import Path
import json


def require(condition):
    if not condition:
        raise AssertionError("engine mismatch")


def ising():
    # A: enumerate all Gibbs configurations with a fixed plus exterior.
    W, H = 3, 2
    sites = [(x, y) for y in range(H) for x in range(W)]
    pm = (-1, 1)
    def edges(state):
        spins = dict(zip(sites, state))
        n = 0
        for x, y in sites:
            for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
                b = x+dx, y+dy
                if b in spins and b < (x, y):
                    continue
                n += spins[x, y] != spins.get(b, 1)
        return n
    weights = {s: F(1, 3**edges(s)) for s in product(pm, repeat=6)}
    Z = sum(weights.values())
    direct = {s: w/Z for s, w in weights.items()}
    # B: integrate out odd vertices, then run alternating heat baths, logging
    # one zig-zag spacelike surface (heights 0,1,2 / 1,2,3).
    nbrs = [[1, 3], [0, 2, 4], [1, 5], [0, 4], [1, 3, 5], [2, 4]]
    black, white = (0, 2, 4), (1, 3, 5)
    def local(i, s):
        plus = 4 - sum(s[j] < 0 for j in nbrs[i])
        return (F(1, 3**plus), F(1, 3**(4-plus)))
    states = {}
    for bits in product(pm, repeat=3):
        s = [0]*6
        for i, b in zip(black, bits):
            s[i] = b
        w = F(1)
        for i in black:
            if s[i] < 0:
                w /= 3**(4-len(nbrs[i]))
        for i in white:
            w *= sum(local(i, s))
        states[(tuple(s), (s[0], 0, 0, 0, 0, 0))] = w
    norm = sum(states.values())
    for t in (1, 2, 3):
        nxt = defaultdict(F)
        draw = white if t%2 else black
        for (s, log), w in states.items():
            cond = [local(i, s) for i in draw]
            for bits in product(pm, repeat=3):
                r, rec, p = list(s), list(log), w
                for i, b, pair in zip(draw, bits, cond):
                    r[i] = b
                    p *= pair[int(b == 1)]/sum(pair)
                    if i%3 + i//3 == t:
                        rec[i] = b
                nxt[tuple(r), tuple(rec)] += p
        states = nxt
    staggered = defaultdict(F)
    for (_, rec), w in states.items():
        staggered[rec] += w/norm
    require(norm == Z and direct == staggered and sum(direct.values()) == 1)
    return dict(states=len(direct), partition=str(Z),
                all_plus=str(direct[(1,)*6]), match=True)


def simplex():
    # A: count residual integer compositions. B: generating function by DP.
    counts = {}
    for facets in range(1, 5):
        bins = 6-facets
        closed = comb(60+bins-1, bins-1)
        a = [1] + [0]*60
        for _ in range(bins):
            a = [sum(a[:i+1]) for i in range(61)]
        require(a[60] == closed)
        counts[facets] = closed
    # Check a reduced copy of every indexed intersection by traversal.
    small = [s for s in product(range(7), repeat=6) if sum(s) == 6]
    traversals = 0
    for f in range(1, 5):
        for idx in combinations(range(6), f):
            allowed = {s for s in small if all(s[i] == 0 for i in idx)}
            todo = deque([next(iter(allowed))])
            seen = set(todo)
            while todo:
                s = todo.popleft()
                for i in range(6):
                    for j in range(6):
                        v = list(s)
                        v[i] -= 1
                        v[j] += 1
                        v = tuple(v)
                        if v in allowed and v not in seen:
                            seen.add(v)
                            todo.append(v)
            require(len(seen) == comb(6+5-f, 5-f) and seen == allowed)
            traversals += 1
    return dict(intersection_sizes=counts, scaled_graphs=traversals, match=True)


def counter():
    records = []
    for h in range(1, 8):
        # A: modular step relation on observed subcolumns.
        n = 2**h
        alg = {(i, (i+j)%n) for i in range(n) for j in (0, 1)}
        # B: join all local bit constraints, with unknown bottom carry.
        partial = {(0, 0, c) for c in (0, 1)}
        for i in range(h):
            joined = set()
            for old, new, carry in partial:
                for x, y, up in product((0, 1), repeat=3):
                    if x+carry == y+2*up:
                        joined.add((old+(x<<i), new+(y<<i), up))
            partial = joined
        actual = {(a, b) for a, b, _ in partial}
        reach, rounds = {0}, 0
        while n-1 not in reach and rounds <= n:
            reach = {b for a, b in actual if a in reach}
            rounds += 1
        require(actual == alg and rounds == n-1)
        records.append(dict(height=h, pairs=len(alg), min_width=rounds+1))
    return dict(records=records, match=True)



def partition():
    cases = 0
    for h in range(1, 4):
        for row in product((0, 1), repeat=13):
            # A: direct successive gaps, with a sentinel candidate at -1.
            indices = [-1] + [i for i, a in enumerate(row) if a]
            direct = [j for i, j in zip(indices, indices[1:]) if j-i >= 2**h]
            # B: column sweeps, low bit first, with saturation.
            word = [0]*h
            observed = []
            for i, a in enumerate(row):
                if a:
                    if all(word):
                        observed.append(i)
                    word = [0]*h
                elif not all(word):
                    carry = 1
                    for j, b in enumerate(word):
                        word[j], carry = b ^ carry, b & carry
            require(observed == direct)
            cases += 1
    return dict(candidate_words_with_heights=cases, match=True)


def alarm():
    # A: rectangular AND. B: four local recurrences on a traveling stream.
    cases, successes = 0, 0
    for w, h in ((1, 3), (3, 1), (2, 3), (3, 3)):
        for bits in product((0, 1), repeat=w*h):
            expected = int(all(bits))
            cells = list(product(range(w), range(h)))
            depth = 2*(w+h)+4
            for init in (0, 1):
                # Predecessor at stream position b+1. The target trial at
                # final position zero is the unique diagonal t+b=depth.
                layer = {(x,y,b): (init,)*4 for x,y in cells for b in range(3)}
                for t in range(1, depth+1):
                    updated = {}
                    for x,y in cells:
                        for b in range(3):
                            c = (b+1)%3
                            inp = bits[x*h+y] if (t+b-depth)%3 == 0 else ((t+b-depth)%3)-1
                            up = inp & (layer[x,y-1,c][0] if y else 1)
                            down = layer[x,y+1,c][1] if y+1<h else layer[x,y,c][0]
                            right = layer[x,y,c][1] & (layer[x-1,y,c][2] if x else 1)
                            left = layer[x+1,y,c][3] if x+1<w else layer[x,y,c][2]
                            updated[x,y,b] = up, down, right, left
                    layer = updated
                for x,y in cells:
                    up, down, _, final = layer[x,y,0]
                    require(final == expected)
                    require((up & down & final) == expected)
                    require(up == int(all(bits[x*h:x*h+y+1])))
                    require(down == int(all(bits[x*h:(x+1)*h])))
                cases += 1
                successes += expected
    require(successes == 2*4 and cases == 2*(8+8+64+512))
    return dict(initialized_arrays=cases, all_wins=successes, match=True)


def histories():
    # Relaxed ancestry in one horizontal and one transverse coordinate.
    # A: bottom-up evaluation of wait AND move, each with free z choice.
    # B: list all minimal terminal certificates under the game semantics.
    # Periodic transverse coordinate of size 3; offsets 0,1.
    def bit(x,z):
        return 1 << (3*x + z%3)
    def forms(x,z,n):
        if n == 0:
            return {bit(x,z)}
        wait = forms(x,z,n-1) | forms(x,z+1,n-1)
        move = forms(x+1,z,n-1) | forms(x+1,z+1,n-1)
        masks = {a | b for a in wait for b in move}
        return {m for m in masks if not any(m != v and m & v == v for v in masks)}
    out = []
    for n in (1,2,3):
        cert = forms(0,0,n)
        won = 0
        for mask in range(1 << (3*(n+1))):
            row = [[bool(mask & bit(x,z)) for z in range(3)] for x in range(n+1)]
            while len(row)>1:
                votes = [[a[z] or a[(z+1)%3] for z in range(3)] for a in row]
                row = [[a and b for a,b in zip(l,r)] for l,r in zip(votes, votes[1:])]
            verdict = any(mask & m == m for m in cert)
            require(verdict == row[0][0])
            won += verdict
        out.append(dict(depth=n, successful_leaves=won, minimal_certificates=len(cert)))
    return dict(records=out, match=True)


if __name__ == "__main__":
    results = {test.__name__:test() for test in
               (ising, simplex, counter, partition, alarm, histories)}
    Path(__file__).with_suffix(".run.json").write_text(
        json.dumps(results, indent=2, sort_keys=True)+"\n", encoding="utf-8", newline="\n")
