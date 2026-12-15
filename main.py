"""Minimum vertex cover size for a batch of graphs (exact, fast).

Reads the batch from the only .in file in $MAKEFUN_INPUT_DIR (default
/input) and writes one answer per line to the matching .out file in
$MAKEFUN_OUTPUT_DIR (default /output).

Method: answer = N - alpha(G), the size of a maximum independent set.
Degree-0/1 vertices are peeled (a leaf is always in some maximum
independent set), the rest is split into connected components, sparse
bipartite components are solved exactly by Koenig's theorem (maximum
matching), and every other component becomes a maximum-clique search
on the complement graph with bit-parallel greedy colouring bounds
(BBMC style), seeded by a min-degree greedy independent set.
"""
from os import environ, listdir

BIT = [1 << i for i in range(40)]


def max_clique(H, G, k):
    # Greedy min-degree independent set of G = clique of H: incumbent.
    cand = (1 << k) - 1
    best = 0
    while cand:
        bv = -1
        bd = 99
        m = cand
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (G[v] & cand).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        cand &= ~(BIT[bv] | G[bv])
    best = [best]
    # Memo: candidate mask -> largest rsize it was already searched
    # with. A revisit at no larger rsize cannot beat the incumbent:
    # the earlier search ran with a no-larger incumbent, so it pruned
    # no branch that could beat today's.
    memo = {}

    def expand(rsize, P):
        if memo.get(P, -1) >= rsize:
            return
        memo[P] = rsize
        # Bit-parallel greedy colouring of H[P]: verts in colour order,
        # bounds[i] = colour number, an upper bound on any clique
        # using only verts[:i + 1].
        verts = []
        bounds = []
        va = verts.append
        ba = bounds.append
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                va(v)
                ba(color)
                uncolored ^= b
                avail &= ~b
                avail &= ~H[v]
        for i in range(len(verts) - 1, -1, -1):
            if rsize + bounds[i] <= best[0]:
                return
            v = verts[i]
            new_p = P & H[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > best[0]:
                best[0] = rsize + 1
            P &= ~BIT[v]

    expand(0, (1 << k) - 1)
    return best[0]


def component_alpha(ladj, k):
    degs = [ladj[i].bit_count() for i in range(k)]
    if sum(degs) <= 9 * k:
        # Sparse: try bipartite (bit-parallel BFS 2-colouring).
        c0 = 1
        c1 = 0
        seen = 1
        frontier = 1
        bip = True
        while frontier:
            nxt = 0
            m = frontier
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                nxt |= ladj[v]
            new = nxt & ~seen
            if frontier & c0:
                if nxt & c0:
                    bip = False
                    break
                c1 |= new
            else:
                if nxt & c1:
                    bip = False
                    break
                c0 |= new
            seen |= new
            frontier = new
        if bip:
            # Koenig: alpha = k - size of maximum matching (Kuhn).
            match_to = [-1] * k

            def try_k(u, vis):
                mm = ladj[u]
                while mm:
                    b = mm & -mm
                    w = b.bit_length() - 1
                    mm ^= b
                    if vis[w]:
                        continue
                    vis[w] = 1
                    if match_to[w] < 0 or try_k(match_to[w], vis):
                        match_to[w] = u
                        return True
                return False

            matching = 0
            m = c0
            while m:
                b = m & -m
                u = b.bit_length() - 1
                m ^= b
                if try_k(u, bytearray(k)):
                    matching += 1
            return k - matching
    # Relabel by G-degree ascending (= H-degree descending) so the
    # colouring meets high-degree complement vertices first.
    order = sorted(range(k), key=degs.__getitem__)
    remap = [0] * k
    for new, old in enumerate(order):
        remap[old] = new
    full = (1 << k) - 1
    H = [0] * k
    G = [0] * k
    for old in range(k):
        g = 0
        mm = ladj[old]
        while mm:
            b = mm & -mm
            g |= BIT[remap[b.bit_length() - 1]]
            mm ^= b
        G[remap[old]] = g
        H[remap[old]] = full & ~g & ~BIT[remap[old]]
    return max_clique(H, G, k)


def solve(n, adj):
    alpha = 0
    alive = (1 << n) - 1 if n else 0
    # Peel isolated vertices and leaves (with their neighbour).
    changed = True
    while changed:
        changed = False
        m = alive
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if not alive & b:
                continue
            nb = adj[v] & alive
            if nb == 0:
                alpha += 1
                alive ^= b
                changed = True
            elif nb & (nb - 1) == 0:
                alpha += 1
                alive &= ~(b | nb)
                changed = True
    full_mask = (1 << n) - 1
    while alive:
        comp = 0
        stack = alive & -alive
        while stack:
            b = stack & -stack
            v = b.bit_length() - 1
            stack ^= b
            if comp & b:
                continue
            comp |= b
            stack |= adj[v] & alive & ~comp
        alive &= ~comp
        if comp == full_mask:
            alpha += component_alpha(adj, n)
        else:
            verts = []
            m = comp
            while m:
                b = m & -m
                verts.append(b.bit_length() - 1)
                m ^= b
            k = len(verts)
            if k == 1:
                alpha += 1
                continue
            pos = {v: i for i, v in enumerate(verts)}
            ladj = [0] * k
            for i, v in enumerate(verts):
                g = 0
                mm = adj[v] & comp
                while mm:
                    b = mm & -mm
                    g |= BIT[pos[b.bit_length() - 1]]
                    mm ^= b
                ladj[i] = g
            alpha += component_alpha(ladj, k)
    return n - alpha


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = [x for x in listdir(in_dir) if x.endswith(".in")][0]
    with open(in_dir + "/" + name, "rb") as f:
        # Lazy int stream: no materialised list of every number.
        nums = map(int, f.read().split())
    answers = []
    for _ in range(next(nums)):
        n = next(nums)
        m = next(nums)
        adj = [0] * n
        for _, u, v in zip(range(m), nums, nums):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        for v in range(n):
            adj[v] &= ~BIT[v]
        answers.append(str(solve(n, adj)))
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    with open(out_dir + "/" + name[:-3] + ".out", "w") as f:
        f.write("\n".join(answers) + "\n")


main()
