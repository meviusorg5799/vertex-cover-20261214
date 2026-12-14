# SPDX-License-Identifier: MIT
import os

# Minimum vertex cover, N <= 40, exact, size only.
#
# Hybrid solver, routed by average degree:
#  * sparse: branch-and-reduce on the cover itself -- isolated/leaf
#    stripping, degree-2 folding (triangle rule + fold), component
#    split, maximal-matching lower bound, branch on max-degree vertex.
#  * medium sparse: bipartite check first; if bipartite, Koenig's
#    theorem (maximum matching) gives the answer directly.
#  * otherwise: maximum clique on the complement graph with a Tomita
#    MCQ greedy-colouring bound (colour classes are cliques of the
#    original graph, i.e. a clique-cover bound), seeded by a greedy
#    independent set (dynamic min-degree, or static degree order when
#    dense).  Vertex ids are never remapped; adjacency is int bitmasks.

BIT = [1 << i for i in range(40)]


def static_alpha(adj, verts):
    """Greedy independent set, min-degree order and its reverse."""
    order = sorted(verts, key=lambda v: adj[v].bit_count())
    best = 0
    for seq in (order, order[::-1]):
        blocked = 0
        cnt = 0
        for v in seq:
            bit = BIT[v]
            if not blocked & bit:
                cnt += 1
                blocked |= adj[v] | bit
        if cnt > best:
            best = cnt
    return best


def dyn_alpha(adj, verts):
    """Greedy independent set, always take a current min-degree vertex."""
    deg = [0] * 40
    for v in verts:
        deg[v] = adj[v].bit_count()
    rest = list(verts)
    cnt = 0
    get = deg.__getitem__
    while rest:
        v = min(rest, key=get)
        cnt += 1
        av = adj[v]
        rest = [u for u in rest if u != v and not av >> u & 1]
        if rest:
            mask = 0
            for u in rest:
                mask |= BIT[u]
            for u in rest:
                deg[u] = (adj[u] & mask).bit_count()
    return cnt


def colour_mask(comp, p):
    """Greedy colouring of candidate mask p in the complement graph.
    Returns (verts, colours), colours non-decreasing.  Each colour
    class is a maximal clique of the original graph."""
    verts = []
    colours = []
    va = verts.append
    ca = colours.append
    color = 0
    while p:
        color += 1
        q = p
        cmask = 0
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            va(v)
            ca(color)
            cmask |= lsb
            q ^= lsb
            q &= ~comp[v]
        p &= ~cmask
    return verts, colours


def mcq_cover(adj, verts, avg):
    """Cover size = |verts| - alpha, alpha via MCQ on complement."""
    full = 0
    for v in verts:
        full |= BIT[v]
    comp = [0] * 40
    for v in verts:
        comp[v] = full & ~adj[v] & ~BIT[v]
    if avg > 14.0:
        best = [static_alpha(adj, verts)]
    else:
        best = [dyn_alpha(adj, verts)]
    cand, colours = colour_mask(comp, full)
    if colours[-1] <= best[0]:
        return len(verts) - best[0]

    def expand(depth, cand, colours, mask):
        for i in range(len(cand) - 1, -1, -1):
            if depth + colours[i] <= best[0]:
                return
            v = cand[i]
            new = mask & comp[v]
            mask &= ~BIT[v]
            if new:
                if depth + 1 + new.bit_count() > best[0]:
                    nv, nc = colour_mask(comp, new)
                    if nc[-1] == len(nv):
                        # candidate set is a clique in the complement
                        if depth + 1 + len(nv) > best[0]:
                            best[0] = depth + 1 + len(nv)
                    elif depth + 1 + nc[-1] > best[0]:
                        expand(depth + 1, nv, nc, new)
            elif depth + 1 > best[0]:
                best[0] = depth + 1

    expand(0, cand, colours, full)
    return len(verts) - best[0]


def bipartite_cover(adj, verts):
    """MVC size if bipartite (Koenig / max matching), else None."""
    colour = {}
    left = []
    for s in verts:
        if s in colour:
            continue
        colour[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            cv = colour[v]
            if cv == 0:
                left.append(v)
            r = adj[v]
            while r:
                lsb = r & -r
                u = lsb.bit_length() - 1
                r ^= lsb
                c = colour.get(u)
                if c is None:
                    colour[u] = cv ^ 1
                    stack.append(u)
                elif c == cv:
                    return None
    match_r = {}

    def try_k(u, seen):
        r = adj[u]
        while r:
            lsb = r & -r
            w = lsb.bit_length() - 1
            r ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or try_k(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    matching = 0
    for u in left:
        if try_k(u, set()):
            matching += 1
    return matching


def matching_lb(adj, mask):
    """Greedy maximal matching size: a lower bound on the cover."""
    cnt = 0
    rest = mask
    while rest:
        lsb = rest & -rest
        v = lsb.bit_length() - 1
        nb = adj[v] & rest
        if nb:
            cnt += 1
            rest &= ~(lsb | (nb & -nb))
        else:
            rest ^= lsb
    return cnt


def branch_cover(adj, verts):
    """Exact MVC by branch-and-reduce with degree-2 folding."""
    mask0 = 0
    for v in verts:
        mask0 |= BIT[v]
    limit0 = len(verts) - dyn_alpha(adj, verts) + 1

    # rec returns the exact total if it is < limit, else a value >= limit
    def rec(adj, mask, cost, limit):
        while True:
            if not mask:
                return cost
            leaf = -1
            deg2 = -1
            prog = False
            r = mask
            while r:
                lsb = r & -r
                v = lsb.bit_length() - 1
                r ^= lsb
                nb = adj[v] & mask
                if not nb:
                    mask ^= lsb
                    prog = True
                elif nb & (nb - 1) == 0:
                    leaf = nb.bit_length() - 1
                    break
                elif deg2 < 0 and nb & (nb - 1) & ((nb & (nb - 1)) - 1) == 0:
                    deg2 = v
            if leaf >= 0:
                cost += 1
                mask &= ~BIT[leaf]
                if cost >= limit:
                    return cost
                continue
            if prog:
                continue
            if deg2 >= 0:
                v = deg2
                nb = adj[v] & mask
                a = (nb & -nb).bit_length() - 1
                b = (nb & (nb - 1)).bit_length() - 1
                if adj[a] >> b & 1:
                    # triangle: taking both neighbours is never worse
                    cost += 2
                    mask &= ~(BIT[a] | BIT[b] | BIT[v])
                    if cost >= limit:
                        return cost
                    continue
                # fold a and b into v: tau(G) = tau(G') + 1
                adj = list(adj)
                newnb = (adj[a] | adj[b]) & mask & ~(BIT[a] | BIT[b] | BIT[v])
                r = newnb
                while r:
                    lsb = r & -r
                    w = lsb.bit_length() - 1
                    r ^= lsb
                    adj[w] = (adj[w] & ~(BIT[a] | BIT[b])) | BIT[v]
                adj[v] = newnb
                adj[a] = 0
                adj[b] = 0
                mask &= ~(BIT[a] | BIT[b])
                cost += 1
                if cost >= limit:
                    return cost
                continue
            break
        if not mask:
            return cost
        lb = matching_lb(adj, mask)
        if cost + lb >= limit:
            return cost + lb
        # component split
        lsb = mask & -mask
        cm = lsb
        front = lsb
        while front:
            nxt = 0
            f = front
            while f:
                bb = f & -f
                nxt |= adj[bb.bit_length() - 1]
                f ^= bb
            front = nxt & mask & ~cm
            cm |= front
        if cm != mask:
            total = cost
            rest = mask
            while rest:
                lsb = rest & -rest
                cm = lsb
                front = lsb
                while front:
                    nxt = 0
                    f = front
                    while f:
                        bb = f & -f
                        nxt |= adj[bb.bit_length() - 1]
                        f ^= bb
                    front = nxt & rest & ~cm
                    cm |= front
                total += rec(adj, cm, 0, limit - total)
                if total >= limit:
                    return total
                rest &= ~cm
            return total
        # branch on a max-degree vertex: take it, or take all neighbours
        bv = -1
        bd = -1
        r = mask
        while r:
            bb = r & -r
            v = bb.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d > bd:
                bd = d
                bv = v
            r ^= bb
        got = rec(adj, mask & ~BIT[bv], cost + 1, limit)
        if got < limit:
            limit = got
        nb = adj[bv] & mask
        if cost + bd < limit:
            got = rec(adj, mask & ~nb & ~BIT[bv], cost + bd, limit)
            if got < limit:
                limit = got
        return limit

    return rec(adj, mask0, 0, limit0)


def solve_one(adj, n):
    verts = []
    deg_sum = 0
    low = 0
    for v in range(n):
        d = adj[v].bit_count()
        if d:
            verts.append(v)
            deg_sum += d
            if d <= 2:
                low += 1
    if not verts:
        return 0
    avg = deg_sum / len(verts)
    if avg >= 2.2 and avg <= 7.0:
        bip = bipartite_cover(adj, verts)
        if bip is not None:
            return bip
    if avg < 3.6 or (avg < 5.2 and low * 4 >= len(verts)):
        return branch_cover(adj, verts)
    return mcq_cover(adj, verts, avg)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    cache = {}
    bit = BIT
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        key = tuple(adj)
        ans = cache.get(key)
        if ans is None:
            ans = solve_one(adj, n)
            cache[key] = ans
        out.append(str(ans))
    base = name.rsplit(".", 1)[0] if "." in name else name
    with open(os.path.join(out_dir, base + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
