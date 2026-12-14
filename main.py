import os

def mis(R, adj):
    best = 0
    # greedy independent set to seed the bound
    r = R
    c = 0
    while r:
        v = -1
        dmin = 99
        q = r
        while q:
            b = q & -q
            i = b.bit_length() - 1
            d = (adj[i] & r).bit_count()
            if d < dmin:
                dmin = d
                v = i
            q ^= b
        b = 1 << v
        r &= ~(b | (adj[v] & r))
        c += 1
    best = c

    def search(R, cur):
        nonlocal best
        # one scan per round: take a vertex of at most one neighbour,
        # else remember a vertex of most neighbours
        while True:
            vmax = -1
            dmax = -1
            take = -1
            q = R
            while q:
                b = q & -q
                i = b.bit_length() - 1
                d = (adj[i] & R).bit_count()
                if d <= 1:
                    take = i
                    break
                if d > dmax:
                    dmax = d
                    vmax = i
                q ^= b
            if take < 0:
                break
            b = 1 << take
            R &= ~(b | (adj[take] & R))
            cur += 1
        if R == 0:
            if cur > best:
                best = cur
            return
        if cur + R.bit_count() <= best:
            return
        # greedy clique cover bound: an independent set takes at most
        # one vertex from each clique, so cur + cover <= best prunes
        rest = R
        cover = 0
        while rest:
            b = rest & -rest
            clique = b
            cand = adj[b.bit_length() - 1] & rest
            while cand:
                cb = cand & -cand
                clique |= cb
                cand &= adj[cb.bit_length() - 1]
            cover += 1
            rest &= ~clique
            if cur + cover > best:
                break
        if cur + cover <= best:
            return
        b = 1 << vmax
        nb = adj[vmax] & R
        search(R & ~(b | nb), cur + 1)
        search(R & ~b, cur)

    search(R, 0)
    return best


def solve(adj, N):
    full = (1 << N) - 1
    total = 0
    rest = full
    while rest:
        # one connected part, by bitmask flood fill
        b = rest & -rest
        comp = 0
        frontier = b
        while frontier:
            comp |= frontier
            nb = 0
            f = frontier
            while f:
                bb = f & -f
                nb |= adj[bb.bit_length() - 1]
                f ^= bb
            frontier = nb & rest & ~comp
        rest &= ~comp
        total += comp.bit_count() - mis(comp, adj)
    return total


def main():
    g = os.getenv
    I = g('MAKEFUN_INPUT_DIR') or '/input'
    O = g('MAKEFUN_OUTPUT_DIR') or '/output'
    n = os.listdir(I)[0]
    a = list(map(int, open(I + '/' + n).read().split()))
    p = 1
    T = a[0]
    out = []
    for _ in range(T):
        N, M = a[p], a[p + 1]
        p += 2
        adj = [0] * N
        for _ in range(M):
            u, v = a[p], a[p + 1]
            p += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve(adj, N)))
    open(O + '/' + n[:-2] + 'out', 'w').write('\n'.join(out))


main()
