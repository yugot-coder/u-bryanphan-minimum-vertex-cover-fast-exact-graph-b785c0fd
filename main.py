import os
import sys


def mis_branch(adj, mask):
    """Exact maximum independent set size: branch on a max-degree vertex,
    with leaf reduction (a leaf is in some maximum independent set)."""
    bc = int.bit_count

    def f(mask):
        bv = -1
        bd = -1
        leaf = -1
        m = mask
        s = 0
        while m:
            l = m & -m
            v = l.bit_length() - 1
            m ^= l
            d = bc(adj[v] & mask)
            s += d
            if d > bd:
                bd = d
                bv = v
            if d == 1:
                leaf = v
        if bd <= 1:
            return bc(mask) - (s >> 1)
        if leaf >= 0:
            return 1 + f(mask & ~((1 << leaf) | (adj[leaf] & mask)))
        a = 1 + f(mask & ~((1 << bv) | adj[bv]))
        b = f(mask & ~(1 << bv))
        return a if a > b else b
    return f(mask)


def mis_mcs(adj, closed, mask, deg):
    """Exact maximum independent set size: MCS-style branch and bound.

    Vertices are greedily partitioned into cliques of the graph (a colouring
    of the complement); an independent set takes at most one vertex from each
    clique, so the clique index of a vertex bounds what its branch can add.
    Branches are tried from the last clique backwards.
    """
    # Greedy independent set (fewest neighbours first) as the initial bound.
    verts = []
    m = mask
    while m:
        l = m & -m
        verts.append(l.bit_length() - 1)
        m ^= l
    verts.sort(key=deg.__getitem__)
    mm = mask
    best = 0
    for v in verts:
        if mm >> v & 1:
            best += 1
            mm &= ~closed[v]

    def f(mask, cur):
        nonlocal best
        if cur + mask.bit_count() <= best:
            return
        verts = []
        bounds = []
        va = verts.append
        ba = bounds.append
        m = mask
        cnt = 0
        while m:
            cnt += 1
            avail = m
            while avail:
                l = avail & -avail
                v = l.bit_length() - 1
                va(v)
                ba(cnt)
                m &= ~l
                avail &= adj[v]
                avail &= m
        for i in range(len(verts) - 1, -1, -1):
            if cur + bounds[i] <= best:
                return
            v = verts[i]
            child = mask & ~closed[v]
            if child:
                f(child, cur + 1)
            elif cur + 1 > best:
                best = cur + 1
            mask &= ~(1 << v)
            if not mask:
                if cur > best:
                    best = cur
                return

    f(mask, 0)
    return best


def matching_size(adj, left, right_mask):
    """Maximum bipartite matching (Kuhn's algorithm with a greedy start)."""
    match_r = {}
    used = 0
    for u in left:
        nb = adj[u] & right_mask & ~used
        if nb:
            w = (nb & -nb).bit_length() - 1
            match_r[w] = u
            used |= 1 << w
    cnt = len(match_r)
    if cnt == len(left):
        return cnt
    matched = set(match_r.values())

    def try_k(u, seen):
        nb = adj[u] & right_mask
        while nb:
            l = nb & -nb
            w = l.bit_length() - 1
            nb ^= l
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or try_k(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    for u in left:
        if u not in matched and try_k(u, set()):
            cnt += 1
    return cnt


def mis_sparse(adj, closed, mask, deg):
    """MIS for a sparse graph: split into connected components; bipartite
    components are solved by Koenig's theorem (matching), the rest by
    branch-and-bound chosen by density / leaf count."""
    total = 0
    rest = mask
    while rest:
        lsb = rest & -rest
        seen = lsb
        frontier = lsb
        color_a = lsb
        color_b = 0
        bip = True
        layer = 0
        while frontier:
            nb = 0
            m = frontier
            while m:
                l = m & -m
                nb |= adj[l.bit_length() - 1]
                m ^= l
            nb &= rest
            new = nb & ~seen
            if layer & 1:
                if nb & color_b:
                    bip = False
                color_a |= new
            else:
                if nb & color_a:
                    bip = False
                color_b |= new
            seen |= new
            frontier = new
            layer += 1
        comp = seen
        rest &= ~comp
        size = comp.bit_count()
        if size == 1:
            total += 1
            continue
        if bip:
            if color_a.bit_count() <= color_b.bit_count():
                left_mask, right_mask = color_a, color_b
            else:
                left_mask, right_mask = color_b, color_a
            left = []
            m = left_mask
            while m:
                l = m & -m
                left.append(l.bit_length() - 1)
                m ^= l
            total += size - matching_size(adj, left, right_mask)
            continue
        # Non-bipartite component: leaf-rich sparse cores suit the plain
        # branch search; everything else suits the clique-cover bound.
        tot_deg = 0
        leaves = 0
        m = comp
        while m:
            l = m & -m
            d = deg[l.bit_length() - 1]
            tot_deg += d
            if d == 1:
                leaves += 1
            m ^= l
        if tot_deg <= 9 * size and leaves >= 2:
            total += mis_branch(adj, comp)
        else:
            total += mis_mcs(adj, closed, comp, deg)
    return total


def solve_one(n, adj):
    deg = [a.bit_count() for a in adj]
    mask = 0
    active = 0
    tot_deg = 0
    for v in range(n):
        d = deg[v]
        if d:
            mask |= 1 << v
            active += 1
            tot_deg += d
    if not active:
        return 0
    closed = [adj[v] | (1 << v) for v in range(n)]
    if tot_deg <= 12 * active:
        mis = mis_sparse(adj, closed, mask, deg)
    else:
        mis = mis_mcs(adj, closed, mask, deg)
    return active - mis


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(solve_one(n, adj))
    return out


def main():
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    name = None
    for nm in names:
        if nm.endswith('.in'):
            name = nm
            break
    if name is None:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.write('\n'.join(map(str, solve(data))) + '\n')
        return
    with open('/input/' + name, 'rb') as fh:
        data = fh.read()
    text = '\n'.join(map(str, solve(data))) + '\n'
    out_path = '/output/' + name[:-3] + '.out'
    try:
        with open(out_path, 'w') as fh:
            fh.write(text)
    except OSError:
        os.makedirs('/output', exist_ok=True)
        with open(out_path, 'w') as fh:
            fh.write(text)


if __name__ == '__main__':
    main()
