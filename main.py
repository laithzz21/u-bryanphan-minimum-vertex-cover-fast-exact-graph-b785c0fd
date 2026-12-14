#!/usr/bin/env python3
"""Exact minimum vertex cover.

Batch format: T, then per graph "N M" followed by M edges "u v"
(0-based).  One exact minimum-cover size per line.

Method: degree-0/1 kernelisation, connected-component splitting,
then the complement identity  tau(G) = |V| - alpha(G),  where the
maximum independent set is found as a maximum clique of the
complement graph with a bitmask branch-and-bound (greedy-colouring
upper bound, MCS style).  N <= 40, so Python ints are the bitsets.
"""
import os
import sys
from glob import glob


def max_clique_size(adj, n):
    """Maximum clique size; adj[v] is a neighbour bitmask (no self)."""
    if n == 0:
        return 0
    best = 1

    # One greedy clique as the initial incumbent.
    p = (1 << n) - 1
    size = 0
    while p:
        # Pick the vertex of largest degree inside p.
        v_best, d_best, q = -1, -1, p
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            d = (adj[v] & p).bit_count()
            if d > d_best:
                v_best, d_best = v, d
            q ^= lsb
        size += 1
        p &= adj[v_best]
    if size > best:
        best = size
    if best == n:
        return best

    sys.setrecursionlimit(10000)
    adj_local = adj
    bit = [1 << v for v in range(n)]

    def expand(r, p):
        nonlocal best
        # Greedy colouring of p: order[] / colour[] non-decreasing.
        order = []
        colour = []
        uncoloured = p
        c = 0
        while uncoloured:
            c += 1
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colour.append(c)
                uncoloured ^= lsb
                # Same colour class = independent set in this graph:
                # v's neighbours (and v itself) need another colour.
                avail &= ~adj_local[v] & ~lsb
        for i in range(len(order) - 1, -1, -1):
            if r + colour[i] <= best:
                return
            v = order[i]
            new_p = p & adj_local[v]
            if new_p:
                expand(r + 1, new_p)
            elif r + 1 > best:
                best = r + 1
            p &= ~bit[v]

    expand(0, (1 << n) - 1)
    return best


def cover_size(n, adj, forced):
    """Minimum cover of graph (n, adj) plus already-forced vertices."""
    alive = (1 << n) - 1
    total = forced

    # Kernelisation: remove isolated vertices; a leaf's neighbour
    # belongs to some minimum cover, so take it and delete both.
    changed = True
    while changed:
        changed = False
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if not (alive >> v) & 1:
                continue
            nbrs = adj[v] & alive
            if not nbrs:
                alive ^= lsb
                changed = True
            elif nbrs & (nbrs - 1) == 0:  # degree 1
                total += 1
                alive &= ~lsb
                alive &= ~nbrs
                changed = True
    if not alive:
        return total

    # Solve each connected component separately.
    rest = alive
    while rest:
        seed = rest & -rest
        comp = 0
        frontier = seed
        while frontier:
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nxt & alive & ~comp
        rest &= ~comp

        verts = []
        m = comp
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        k = len(verts)
        if k == 1:
            continue  # isolated (cannot occur after kernelisation)
        # Complement adjacency within the component, remapped 0..k-1.
        # Order by complement degree descending (= original degree
        # ascending) so colouring meets promising vertices first.
        verts.sort(key=lambda v: (adj[v] & comp).bit_count())
        pos = {v: i for i, v in enumerate(verts)}
        comp_adj = [0] * k
        full = (1 << k) - 1
        for i, v in enumerate(verts):
            mask = 0
            nbrs = adj[v] & comp
            while nbrs:
                lsb = nbrs & -nbrs
                mask |= 1 << pos[lsb.bit_length() - 1]
                nbrs ^= lsb
            comp_adj[i] = full & ~mask & ~(1 << i)
        total += k - max_clique_size(comp_adj, k)
    return total


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        n, m = nums[idx], nums[idx + 1]
        idx += 2
        edges = []
        max_v = -1
        for _ in range(m):
            if idx + 1 >= len(nums):
                break
            u, v = nums[idx], nums[idx + 1]
            idx += 2
            edges.append((u, v))
            if u > max_v:
                max_v = u
            if v > max_v:
                max_v = v
        # Tolerate 1-based input: only possible if a vertex equals N.
        shift = 1 if max_v == n and n > 0 else 0
        adj = [0] * n
        forced = 0
        forced_mask = 0
        for u, v in edges:
            u -= shift
            v -= shift
            if not (0 <= u < n and 0 <= v < n):
                continue
            if u == v:
                if not (forced_mask >> u) & 1:
                    forced_mask |= 1 << u
                    forced += 1
            else:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        if forced_mask:
            # Forced vertices and their incident edges are settled.
            keep = [v for v in range(n) if not (forced_mask >> v) & 1]
            pos = {v: i for i, v in enumerate(keep)}
            sub = [0] * len(keep)
            for v in keep:
                mask = 0
                nbrs = adj[v] & ~forced_mask
                while nbrs:
                    lsb = nbrs & -nbrs
                    mask |= 1 << pos[lsb.bit_length() - 1]
                    nbrs ^= lsb
                sub[pos[v]] = mask
            out.append(str(cover_size(len(keep), sub, forced)))
        else:
            out.append(str(cover_size(n, adj, 0)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    inputs = sorted(glob("/input/*.in")) if os.path.isdir("/input") else []
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            with open(path, "rb") as fh:
                result = solve_batch(fh.read())
            stem = os.path.splitext(os.path.basename(path))[0]
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
