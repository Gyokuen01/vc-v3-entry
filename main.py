#!/usr/bin/env python3
"""Exact minimum vertex cover sizes for a batch of graphs.

Input format: first integer T, then T graphs, each given by an
``N M`` line followed by M undirected edges ``u v`` with vertices
numbered 0..N-1.  One answer per graph is written, one per line:
the size of a minimum vertex cover.

In grading the batch is read from ``/input/<id>.in`` and answers go
to ``/output/<id>.out``; the ``MAKEFUN_INPUT_DIR`` and
``MAKEFUN_OUTPUT_DIR`` environment variables override those folders.
Without an input folder the batch is read from stdin and answers are
printed to stdout, which is how the public sample is checked.

Method (standard library only): adjacency is kept as Python integer
bitmasks.  Each connected component is reduced by taking isolated
vertices and leaves into a maximum independent set.  Bipartite
components are finished exactly by Koenig's theorem (minimum cover
equals maximum matching).  Every other component is solved as a
maximum clique problem on the complement graph with a Tomita-style
branch and bound whose bound comes from greedy colouring; the cover
size is the vertex count minus the independence number.
"""

import os
import sys
from collections import deque

sys.setrecursionlimit(1000000)


def _components(adj, alive):
    """Yield the vertex mask of each connected component of alive."""
    rest = alive
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        rest ^= seed
        while frontier:
            grow = 0
            f = frontier
            while f:
                lsb = f & -f
                grow |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = grow & rest
            comp |= frontier
            rest &= ~frontier
        yield comp


def _bipartite_cover(adj, comp):
    """Minimum cover size if comp is bipartite, else None.

    Koenig's theorem: the size equals a maximum matching, found here
    with Hopcroft-Karp on the two colour classes.
    """
    color = {}
    start = (comp & -comp).bit_length() - 1
    color[start] = 0
    queue = deque([start])
    left = []
    while queue:
        v = queue.popleft()
        if color[v] == 0:
            left.append(v)
        nbrs = adj[v] & comp
        while nbrs:
            lsb = nbrs & -nbrs
            u = lsb.bit_length() - 1
            nbrs ^= lsb
            cu = color.get(u)
            if cu is None:
                color[u] = color[v] ^ 1
                queue.append(u)
            elif cu == color[v]:
                return None
    pair_u = {v: -1 for v in left}
    pair_v = {}
    dist = {}

    def bfs():
        q = deque()
        for v in left:
            if pair_u[v] < 0:
                dist[v] = 0
                q.append(v)
            else:
                dist[v] = -1
        found = False
        while q:
            v = q.popleft()
            nbrs = adj[v] & comp
            while nbrs:
                lsb = nbrs & -nbrs
                u = lsb.bit_length() - 1
                nbrs ^= lsb
                w = pair_v.get(u, -1)
                if w < 0:
                    found = True
                elif dist[w] < 0:
                    dist[w] = dist[v] + 1
                    q.append(w)
        return found

    def dfs(v):
        nbrs = adj[v] & comp
        while nbrs:
            lsb = nbrs & -nbrs
            u = lsb.bit_length() - 1
            nbrs ^= lsb
            w = pair_v.get(u, -1)
            if w < 0 or (dist[w] == dist[v] + 1 and dfs(w)):
                pair_u[v] = u
                pair_v[u] = v
                return True
        dist[v] = -1
        return False

    matching = 0
    while bfs():
        for v in left:
            if pair_u[v] < 0 and dfs(v):
                matching += 1
    return matching


def _clique_cover(adj, comp):
    """Minimum cover size of a non-bipartite component.

    Maximum independent set in this graph is a maximum clique in the
    complement, searched with greedy-colouring bounds over bitmasks.
    """
    verts = []
    m = comp
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    index = {v: i for i, v in enumerate(verts)}
    k = len(verts)
    full = (1 << k) - 1
    cadj = []
    for v in verts:
        mask = 0
        nbrs = adj[v] & comp
        while nbrs:
            lsb = nbrs & -nbrs
            mask |= 1 << index[lsb.bit_length() - 1]
            nbrs ^= lsb
        cadj.append(full & ~mask)
    for i in range(k):
        cadj[i] &= ~(1 << i)
    # Greedy clique in the complement: a first independence bound.
    best = [0]
    cand = full
    while cand:
        lsb = cand & -cand
        best[0] += 1
        cand &= cadj[lsb.bit_length() - 1]

    def expand(size, cand):
        order = []
        colours = []
        rest = cand
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest &= ~lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if size + colours[i] <= best[0]:
                return
            v = order[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(size + 1, new_cand)
            elif size + 1 > best[0]:
                best[0] = size + 1
            cand &= ~(1 << v)

    expand(0, full)
    return k - best[0]


def _component_cover(adj, comp):
    """Exact minimum cover size of one connected component."""
    # Kernel: isolated vertices and leaves belong to some maximum
    # independent set, so take them and drop their closed neighbourhood.
    cur = comp
    forced_independent = 0
    while cur:
        take = 0
        m = cur
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if (adj[v] & cur).bit_count() <= 1:
                take |= lsb
        if not take:
            break
        m = take
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if cur & lsb:
                forced_independent += 1
                cur &= ~(lsb | adj[v])
    removed_cover = comp.bit_count() - cur.bit_count() - forced_independent
    total = removed_cover
    for sub in _components(adj, cur):
        bipartite = _bipartite_cover(adj, sub)
        if bipartite is not None:
            total += bipartite
        else:
            total += _clique_cover(adj, sub)
    return total


def cover_size(n, adj):
    """Exact minimum vertex cover size from adjacency bitmasks."""
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
    total = 0
    for comp in _components(adj, alive):
        total += _component_cover(adj, comp)
    return total


def solve_batch(data):
    """Solve every graph in the batch text; return answer lines."""
    toks = list(map(int, data.split()))
    if not toks:
        return []
    answers = []
    pos = 1
    count = toks[0]
    ok = True
    for _ in range(count):
        if pos + 1 >= len(toks):
            ok = False
            break
        n, m = toks[pos], toks[pos + 1]
        pos += 2
        if n < 0 or m < 0 or pos + 2 * m > len(toks):
            ok = False
            break
        adj = [0] * n
        for i in range(m):
            u = toks[pos + 2 * i]
            v = toks[pos + 2 * i + 1]
            if u != v and 0 <= u < n and 0 <= v < n:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        pos += 2 * m
        answers.append(cover_size(n, adj))
    if ok and pos == len(toks):
        return answers
    # Fallback: a single graph given as ``N M`` plus M edges.
    if len(toks) >= 2:
        n, m = toks[0], toks[1]
        if n >= 0 and m >= 0 and 2 + 2 * m == len(toks):
            adj = [0] * n
            for i in range(m):
                u = toks[2 + 2 * i]
                v = toks[3 + 2 * i]
                if u != v and 0 <= u < n and 0 <= v < n:
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            return [cover_size(n, adj)]
    return answers


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
        if not names:
            names = sorted(name for name in os.listdir(input_dir)
                           if os.path.isfile(os.path.join(input_dir, name)))
        if names:
            output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
            os.makedirs(output_dir, exist_ok=True)
            for name in names:
                with open(os.path.join(input_dir, name), "rb") as fh:
                    answers = solve_batch(fh.read())
                stem = name[:-3] if name.endswith(".in") else name
                with open(os.path.join(output_dir, stem + ".out"),
                          "w", encoding="utf-8") as fh:
                    for answer in answers:
                        fh.write("%d\n" % answer)
            return 0
    answers = solve_batch(sys.stdin.buffer.read())
    sys.stdout.write("".join("%d\n" % answer for answer in answers))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
