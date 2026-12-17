#!/usr/bin/env python3
"""Exact minimum vertex cover for graphs up to N=40.

Strategy (all exact, stdlib only, bitmask adjacency in Python ints):
  * split into connected components; isolated vertices cost 0;
  * bipartite component -> Koenig's theorem: min cover = max matching,
    computed with Hopcroft-Karp;
  * dense component -> min cover = N - max independent set, and the
    independent set is found as a maximum clique of the complement graph
    with a bitmask branch-and-bound (greedy colouring bound, Tomita-style);
  * sparse/medium component -> branch-and-reduce on vertex masks with
    memoisation: degree-0/1 kernel rules, degree-2 triangle rule,
    neighbourhood-dominance rule, a bipartite check at every node
    (Koenig again), a greedy maximal-matching lower bound to prune the
    exclude branch, and branching on a maximum-degree vertex
    (take it, or take all of its neighbours).

Input : every ``<id>.in`` file in $MAKEFUN_INPUT_DIR (fallback /input).
        Format: T, then T graphs; each graph is ``N M`` followed by M
        lines ``u v`` (1-indexed; 0-indexed input is detected and handled).
Output: ``<id>.out`` in $MAKEFUN_OUTPUT_DIR (fallback /output), one line
        per graph: the size of a minimum vertex cover.
"""

import os
import sys
from collections import deque

sys.setrecursionlimit(100000)

# Routing between the two exact solvers, tuned on N=40 benchmarks:
# random graphs keep low-degree vertices that the kernel rules strip for
# free, so branch-and-reduce wins there until the graph is quite dense;
# regular-like components (minimum degree >= 4) give the kernel nothing
# to strip and go to the complement-clique solver much earlier.
DENSE_AVG_DEGREE = 9.0
REGULAR_MIN_DEGREE = 4
REGULAR_AVG_DEGREE = 4.0


def _bits(mask):
    """Yield vertex indices set in mask, ascending."""
    while mask:
        lsb = mask & -mask
        yield lsb.bit_length() - 1
        mask ^= lsb


def _component(adj, mask):
    """Bitmask of the connected component containing mask's lowest vertex."""
    seed = mask & -mask
    comp = seed
    frontier = seed
    while frontier:
        neigh = 0
        for v in _bits(frontier):
            neigh |= adj[v]
        frontier = neigh & mask & ~comp
        comp |= frontier
    return comp


def _bipartite(adj, mask):
    """Colour a connected induced subgraph.

    Returns (black_mask, white_mask) if bipartite, else None.
    """
    seed = mask & -mask
    black = seed
    white = 0
    frontier = seed
    parity = 0
    while frontier:
        neigh = 0
        for v in _bits(frontier):
            neigh |= adj[v]
        neigh &= mask
        if parity == 0:
            if neigh & black:
                return None
            frontier = neigh & ~white
            white |= frontier
        else:
            if neigh & white:
                return None
            frontier = neigh & ~black
            black |= frontier
        parity ^= 1
    return black, white


def _hopcroft_karp(adj, left, right_mask):
    """Maximum bipartite matching size; left is a list of vertices."""
    pair_u = {u: -1 for u in left}
    pair_v = {}
    dist = {}
    inf = float("inf")

    def bfs():
        queue = deque()
        for u in left:
            if pair_u[u] == -1:
                dist[u] = 0
                queue.append(u)
            else:
                dist[u] = inf
        found = False
        while queue:
            u = queue.popleft()
            for v in _bits(adj[u] & right_mask):
                pu = pair_v.get(v, -1)
                if pu == -1:
                    found = True
                elif dist[pu] == inf:
                    dist[pu] = dist[u] + 1
                    queue.append(pu)
        return found

    def dfs(u):
        for v in _bits(adj[u] & right_mask):
            pu = pair_v.get(v, -1)
            if pu == -1 or (dist[pu] == dist[u] + 1 and dfs(pu)):
                pair_u[u] = v
                pair_v[v] = u
                return True
        dist[u] = inf
        return False

    matching = 0
    while bfs():
        for u in left:
            if pair_u[u] == -1 and dfs(u):
                matching += 1
    return matching


def _matching_lower_bound(edges, mask):
    """Size of a greedy maximal matching inside mask (a cover lower bound)."""
    used = 0
    count = 0
    for u, v in edges:
        bit_u = 1 << u
        bit_v = 1 << v
        if mask & bit_u and mask & bit_v and not used & bit_u and not used & bit_v:
            used |= bit_u | bit_v
            count += 1
    return count


def _greedy_independent_set(adj, mask, order):
    """Greedy independent set following a vertex order; returns its size."""
    blocked = 0
    size = 0
    for v in order:
        bit = 1 << v
        if mask & bit and not blocked & bit:
            size += 1
            blocked |= bit | adj[v]
    return size


def _max_independent_set(adj, mask):
    """Exact maximum independent set size via max clique on the complement."""
    verts = list(_bits(mask))
    # Complement adjacency inside mask.
    cadj = {}
    for v in verts:
        cadj[v] = mask & ~adj[v] & ~(1 << v)

    def colour_sort(p):
        """Greedy colouring of the complement graph restricted to p.

        Returns (order, colours) with colours non-decreasing; colours[i]
        bounds any clique inside order[:i+1].
        """
        order = []
        colours = []
        colour = 0
        rest = p
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        return order, colours

    # Root colouring doubles as an upper bound: once the greedy lower
    # bound meets it, the search below is skipped entirely.
    root_order, root_colours = colour_sort(mask)
    upper = root_colours[-1] if root_colours else 0

    # Strong initial lower bound: degree-ordered greedy plus deterministic
    # pseudo-random greedy passes, stopping as soon as the bound is met.
    by_degree = sorted(verts, key=lambda v: (adj[v] & mask).bit_count())
    best = _greedy_independent_set(adj, mask, by_degree)
    best = max(best, _greedy_independent_set(adj, mask, by_degree[::-1]))
    state = (mask * 2654435761 + len(verts) * 97 + 12345) & 0xFFFFFFFF
    order = verts[:]
    passes = 0
    while best < upper and passes < 80:
        passes += 1
        for i in range(len(order) - 1, 0, -1):
            state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
            j = state % (i + 1)
            order[i], order[j] = order[j], order[i]
        got = _greedy_independent_set(adj, mask, order)
        if got > best:
            best = got
    if best >= upper:
        return best

    def expand(size, p, order=None, colours=None):
        nonlocal best
        if order is None:
            order, colours = colour_sort(p)
        for i in range(len(order) - 1, -1, -1):
            if size + colours[i] <= best:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best:
                best = size + 1
            p ^= 1 << v

    expand(0, mask, root_order, root_colours)
    return best


class _CoverSolver:
    """Branch-and-reduce exact minimum vertex cover on vertex masks."""

    def __init__(self, adj, edges):
        self.adj = adj
        # Low-degree edges first: greedy maximal matching gets larger,
        # which makes the lower bound stronger.
        degree = [a.bit_count() for a in adj]
        self.edges = sorted(edges, key=lambda e: degree[e[0]] + degree[e[1]])
        self.memo = {}

    def solve(self, mask):
        adj = self.adj
        memo = self.memo
        orig = mask
        cost = 0
        while True:
            # Strip isolated vertices.
            rest = mask
            stripped = mask
            while rest:
                lsb = rest & -rest
                v = lsb.bit_length() - 1
                if not adj[v] & mask:
                    stripped ^= lsb
                rest ^= lsb
            mask = stripped
            if not mask:
                sub = 0
                break
            hit = memo.get(mask)
            if hit is not None:
                sub = hit
                break
            # Split disconnected masks.
            comp = _component(adj, mask)
            if comp != mask:
                sub = self.solve(comp) + self.solve(mask ^ comp)
                break
            # Degrees inside mask; find leaves, degree-2 vertices, max degree.
            degrees = {}
            leaf_neighbour = -1
            triangle_pair = None
            branch_v = -1
            branch_deg = -1
            for v in _bits(mask):
                d = (adj[v] & mask).bit_count()
                degrees[v] = d
                if d == 1 and leaf_neighbour < 0:
                    leaf_neighbour = (adj[v] & mask).bit_length() - 1
                elif d == 2 and triangle_pair is None:
                    nbrs = adj[v] & mask
                    a = (nbrs & -nbrs).bit_length() - 1
                    b = (nbrs ^ (1 << a)).bit_length() - 1
                    if adj[a] >> b & 1:
                        triangle_pair = (a, b)
                if d > branch_deg:
                    branch_deg = d
                    branch_v = v
            # Kernel: a leaf's neighbour belongs to some minimum cover.
            if leaf_neighbour >= 0:
                cost += 1
                mask &= ~(1 << leaf_neighbour)
                continue
            # Degree-2 vertex in a triangle: both neighbours can be taken.
            if triangle_pair is not None:
                cost += 2
                mask &= ~((1 << triangle_pair[0]) | (1 << triangle_pair[1]))
                continue
            # Dominance: if N[u] subset of N[v] for a neighbour u of the
            # max-degree vertex v, some minimum cover contains v.
            closed_v = (adj[branch_v] | (1 << branch_v)) & mask
            dominated = False
            for u in _bits(adj[branch_v] & mask):
                if not ((adj[u] | (1 << u)) & mask) & ~closed_v:
                    dominated = True
                    break
            if dominated:
                cost += 1
                mask &= ~(1 << branch_v)
                continue
            # Bipartite remainder: Koenig finishes it exactly.
            colouring = _bipartite(adj, mask)
            if colouring is not None:
                black, white = colouring
                if black.bit_count() <= white.bit_count():
                    left = sorted(_bits(black), key=lambda v: degrees[v])
                    sub = _hopcroft_karp(adj, left, white)
                else:
                    left = sorted(_bits(white), key=lambda v: degrees[v])
                    sub = _hopcroft_karp(adj, left, black)
                break
            # Branch: take branch_v, or leave it and take all its neighbours.
            take_v = 1 + self.solve(mask & ~(1 << branch_v))
            rest_mask = mask & ~closed_v
            lower = branch_deg + _matching_lower_bound(self.edges, rest_mask)
            if lower >= take_v:
                sub = take_v
            else:
                sub = min(take_v, branch_deg + self.solve(rest_mask))
            break
        memo[mask] = sub
        if orig != mask:
            memo[orig] = cost + sub
        return cost + sub


def min_vertex_cover(n, adj, edges, forced_mask):
    """Exact minimum vertex cover size for one graph."""
    answer = forced_mask.bit_count()
    mask = ((1 << n) - 1) & ~forced_mask
    solver = None
    while mask:
        comp = _component(adj, mask)
        mask ^= comp
        size = comp.bit_count()
        if size == 1:
            continue  # isolated vertex
        colouring = _bipartite(adj, comp)
        if colouring is not None:
            black, white = colouring
            if black.bit_count() <= white.bit_count():
                left = list(_bits(black))
                answer += _hopcroft_karp(adj, left, white)
            else:
                left = list(_bits(white))
                answer += _hopcroft_karp(adj, left, black)
            continue
        degrees = [(adj[v] & comp).bit_count() for v in _bits(comp)]
        avg_degree = sum(degrees) / size
        regular_like = (min(degrees) >= REGULAR_MIN_DEGREE
                        and avg_degree >= REGULAR_AVG_DEGREE)
        if avg_degree >= DENSE_AVG_DEGREE or regular_like:
            answer += size - _max_independent_set(adj, comp)
        else:
            if solver is None:
                solver = _CoverSolver(adj, edges)
            answer += solver.solve(comp)
    return answer


def _build_graph(n, raw_edges):
    """Build adjacency bitmasks; returns (adj, edges, forced_mask)."""
    zero_indexed = any(u == 0 or v == 0 for u, v in raw_edges)
    adj = [0] * n
    edges = []
    forced = 0
    for u, v in raw_edges:
        if not zero_indexed:
            u -= 1
            v -= 1
        if not (0 <= u < n and 0 <= v < n):
            continue
        if u == v:
            forced |= 1 << u
            continue
        if not adj[u] >> v & 1:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
            edges.append((u, v))
    return adj, edges, forced


def _parse_at(nums, pos):
    """Parse one graph at pos; returns (n, raw_edges, next_pos) or None."""
    if pos + 1 >= len(nums):
        return None
    n, m = nums[pos], nums[pos + 1]
    if n < 1 or m < 0 or pos + 2 + 2 * m > len(nums):
        return None
    raw = []
    p = pos + 2
    for _ in range(m):
        raw.append((nums[p], nums[p + 1]))
        p += 2
    return n, raw, p


def parse_graphs(nums):
    """Parse the input integers into a list of (n, raw_edges).

    Accepts the specified ``T``-prefixed format, and defensively also a
    single bare graph or a bare sequence of graphs.
    """
    if not nums:
        return []
    # Specified format: T followed by exactly T graphs.
    t = nums[0]
    if 1 <= t <= 100000:
        graphs = []
        pos = 1
        ok = True
        for _ in range(t):
            parsed = _parse_at(nums, pos)
            if parsed is None:
                ok = False
                break
            n, raw, pos = parsed
            graphs.append((n, raw))
        if ok and pos == len(nums):
            return graphs
        if ok and graphs and t <= 64:
            # Trailing junk after T complete graphs: trust the T format.
            return graphs
    # Bare sequence of graphs (covers the single-graph case too).
    graphs = []
    pos = 0
    while pos < len(nums):
        parsed = _parse_at(nums, pos)
        if parsed is None:
            break
        n, raw, pos = parsed
        graphs.append((n, raw))
    if graphs and pos == len(nums):
        return graphs
    # Last resort: whatever the T-prefixed parse managed to read.
    graphs = []
    pos = 1
    for _ in range(max(t, 0)):
        parsed = _parse_at(nums, pos)
        if parsed is None:
            break
        n, raw, pos = parsed
        graphs.append((n, raw))
    return graphs


def solve_text(data):
    nums = list(map(int, data.split()))
    lines = []
    for n, raw_edges in parse_graphs(nums):
        adj, edges, forced = _build_graph(n, raw_edges)
        lines.append(str(min_vertex_cover(n, adj, edges, forced)))
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
        if not names:
            names = sorted(name for name in os.listdir(input_dir)
                           if os.path.isfile(os.path.join(input_dir, name)))
    if not names:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve_text(data))
        return
    os.makedirs(output_dir, exist_ok=True)
    try:
        os.chmod(output_dir, 0o755)
    except OSError:
        pass
    for name in names:
        with open(os.path.join(input_dir, name), "rb") as handle:
            result = solve_text(handle.read())
        stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
        out_path = os.path.join(output_dir, stem + ".out")
        with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(result)
        try:
            os.chmod(out_path, 0o644)
        except OSError:
            pass


if __name__ == "__main__":
    main()
