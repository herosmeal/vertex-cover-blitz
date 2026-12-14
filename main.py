import os
import sys

# Exact minimum vertex cover: first apply kernelisation reductions
# (self-loops, isolated vertices, leaves) to shrink each graph, then
# split into connected components -- bipartite ones are solved via
# Koenig's theorem (maximum matching), and the rest by a bitmask
# branch-and-bound search for a maximum independent set in the
# complement graph, bounded by a greedy colouring.

BIT = [1 << i for i in range(40)]


def _matching(adj, left, right, n):
    """Maximum bipartite matching size (Kuhn augmenting paths, greedy start).

    ``left`` and ``right`` are vertex bitmasks; left is the smaller side.
    """
    match_r = [-1] * n
    matched_right = 0
    matched_left = 0
    m = left
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        free = adj[v] & right & ~matched_right
        if free:
            u = (free & -free).bit_length() - 1
            match_r[u] = v
            matched_right |= BIT[u]
            matched_left |= b
    size = matched_right.bit_count()
    if size == left.bit_count():
        return size

    def dfs(v, seen):
        nb = adj[v] & right
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if not seen[u]:
                seen[u] = True
                w = match_r[u]
                if w < 0 or dfs(w, seen):
                    match_r[u] = v
                    return True
        return False

    m = left & ~matched_left
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if dfs(v, [False] * n):
            size += 1
    return size


def _clique_cover_mis(adj, comp, n):
    """Maximum independent set size of the induced subgraph on ``comp``.

    Solved as a maximum clique in the complement graph with a bitmask
    branch-and-bound (BBMC style): candidate sets are int bitmasks and a
    greedy colouring of the complement bounds every branch.  A colour
    class of the complement is a clique of the original graph, so while
    building one, the vertices that may still join it are exactly the
    common original neighbours of the vertices already chosen
    (``avail &= adj[v]``).
    """
    cadj = [0] * n
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        cadj[v] = comp & ~adj[v] & ~b

    # Colour the whole component once; a greedy clique read off the
    # colouring (largest colour first) is the initial lower bound, and
    # the same colouring drives the root of the search.
    order = []
    app = order.append
    p = comp
    color = 0
    while p:
        color += 1
        cc = color << 6
        avail = p
        while avail:
            b = avail & -avail
            v = b.bit_length() - 1
            app(v | cc)
            p ^= b
            avail &= adj[v]
    best = 0
    cand = comp
    for code in reversed(order):
        v = code & 63
        if cand >> v & 1:
            best += 1
            cand &= cadj[v]

    def expand(mask, depth, order=None, adj=adj, cadj=cadj, BIT=BIT):
        nonlocal best
        if order is None:
            order = []
            app = order.append
            p = mask
            color = 0
            while p:
                color += 1
                cc = color << 6
                avail = p
                while avail:
                    b = avail & -avail
                    v = b.bit_length() - 1
                    app(v | cc)
                    p ^= b
                    avail &= adj[v]
        cand = mask
        for code in reversed(order):
            if depth + (code >> 6) <= best:
                return
            v = code & 63
            new = cand & cadj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= BIT[v]

    expand(comp, 0, order)
    return best


def solve_graph(n, adj):
    """Exact minimum vertex cover size for one graph (adjacency bitmasks)."""
    if n <= 1:
        # A self-loop on the only vertex still forces it into the cover.
        return 1 if n and adj[0] & 1 else 0
    mask = (1 << n) - 1
    cost = 0

    # Reductions, applied until none fires in a full pass:
    #   self-loop vertex -> forced into the cover;
    #   isolated vertex  -> never needed, drop it;
    #   leaf vertex      -> some optimum contains its only neighbour.
    while mask:
        acted = False
        mm = mask
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            if not mask & b:
                continue
            nb = adj[v] & mask
            if nb & b:
                cost += 1
                mask ^= b
                acted = True
            elif not nb:
                mask ^= b
                acted = True
            elif not nb & (nb - 1):
                cost += 1
                mask &= ~nb
                acted = True
        if not acted:
            break
    if not mask:
        return cost

    # Connected components, 2-coloured during the same BFS.  Bipartite
    # components are settled exactly by Koenig's theorem (cover size =
    # maximum matching size); the rest go to the clique search, whose
    # answer for a component is size - (maximum independent set).
    rest = mask
    while rest:
        start = rest & -rest
        color_a = start
        color_b = 0
        seen = start
        frontier = start
        bip = True
        cur_a = True
        while frontier:
            same = color_a if cur_a else color_b
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                if bip and adj[v] & same:
                    bip = False
                nxt |= adj[v]
            nxt &= rest & ~seen
            if bip:
                if cur_a:
                    color_b |= nxt
                else:
                    color_a |= nxt
            seen |= nxt
            frontier = nxt
            cur_a = not cur_a
        rest &= ~seen
        size = seen.bit_count()
        if size == 1:
            continue
        if bip:
            if color_a.bit_count() <= color_b.bit_count():
                cost += _matching(adj, color_a, color_b, n)
            else:
                cost += _matching(adj, color_b, color_a, n)
        else:
            cost += size - _clique_cover_mis(adj, seen, n)
    return cost


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    bit = BIT
    out = []
    append = out.append
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        append(str(solve_graph(n, adj)))
    return "\n".join(out) + "\n" if out else ""


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [e.name for e in os.scandir(in_dir) if e.name.endswith(".in")]
    except OSError:
        names = []
    if names:
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve_batch(fh.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
