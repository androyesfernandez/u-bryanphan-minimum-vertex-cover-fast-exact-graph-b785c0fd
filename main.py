# Exact minimum vertex cover for batches of small graphs (N <= 40).
# Per component: bipartite -> maximum matching (Koenig); sparse
# non-bipartite -> branch-and-reduce MIS (deg 0/1/2 + folding);
# denser -> Tomita max-clique on the complement.  Cover = n - alpha.
import gc
import os

gc.disable()

try:
    from _json import make_scanner
except ImportError:  # pragma: no cover - CPython always ships _json
    make_scanner = None

BIT = [1 << i for i in range(40)]
TAB = bytes.maketrans(b" \n", b",,")


class _Ctx:
    # Minimal context object the C JSON scanner reads attributes from.
    strict = True
    object_hook = object_pairs_hook = None
    parse_int = int
    parse_float = parse_constant = float
    memo = {}


def kuhn(u, adj, match, seen):
    m = adj[u]
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        if v in seen:
            continue
        seen.add(v)
        w = match[v]
        if w < 0 or kuhn(w, adj, match, seen):
            match[v] = u
            return True
    return False


def matching(adj, left):
    # Maximum matching size; left is a bitmask of one colour class.
    match = [-1] * 40
    used = 0
    size = 0
    free = []
    while left:
        lsb = left & -left
        u = lsb.bit_length() - 1
        left ^= lsb
        avail = adj[u] & ~used
        if avail:
            v = (avail & -avail).bit_length() - 1
            match[v] = u
            used |= BIT[v]
            size += 1
        else:
            free.append(u)
    for u in free:
        if kuhn(u, adj, match, set()):
            size += 1
    return size


def mis_reduce(adj, mask):
    # Maximum independent set size of the subgraph induced by mask.
    acc = 0
    while mask:
        m = mask
        low = -1
        low_nb = 0
        low_deg = 9
        vmax = -1
        nb_max = 0
        d_max = -1
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 2 and d < low_deg:
                low = v
                low_nb = nb
                low_deg = d
                if d <= 1:
                    break
            if d > d_max:
                d_max = d
                vmax = v
                nb_max = nb
        if low_deg == 0:
            acc += 1
            mask ^= BIT[low]
        elif low_deg == 1:
            acc += 1
            mask &= ~(BIT[low] | low_nb)
        elif low_deg == 2:
            a = (low_nb & -low_nb).bit_length() - 1
            b = (low_nb ^ BIT[a]).bit_length() - 1
            acc += 1
            if adj[a] & BIT[b]:  # triangle: take low, drop all three
                mask &= ~(BIT[low] | BIT[a] | BIT[b])
            else:  # folding: merge a and b into one folded vertex at a
                adj = adj[:]
                merged = (adj[a] | adj[b]) & mask
                merged &= ~(BIT[low] | BIT[a] | BIT[b])
                mm = merged
                while mm:
                    lsb = mm & -mm
                    x = lsb.bit_length() - 1
                    mm ^= lsb
                    adj[x] = (adj[x] & ~BIT[b]) | BIT[a]
                adj[a] = merged
                mask &= ~(BIT[low] | BIT[b])
        else:
            take = 1 + mis_reduce(adj, mask & ~(BIT[vmax] | nb_max))
            skip = mis_reduce(adj, mask ^ BIT[vmax])
            return acc + (take if take > skip else skip)
    return acc


def mis_clique(adj, comp_mask, comp):
    # MIS via max clique on the complement (Tomita colouring).  A colour
    # class of the complement is a clique of the original, so colouring
    # runs on adj directly: only original neighbours of v can join v's class.
    cadj = [0] * 40
    for v in comp:
        cadj[v] = comp_mask ^ adj[v] ^ BIT[v]
    best = 0
    picked = 0
    for _, v in sorted((adj[v].bit_count(), v) for v in comp):
        if not adj[v] & picked:
            picked |= BIT[v]
            best += 1

    def expand(cand, depth):
        nonlocal best
        # One packed list: vertex in low 6 bits, colour number above.
        vs = []
        colour = 0
        p = cand
        while p:
            colour += 64
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                vs.append(v | colour)
                p ^= lsb
                avail &= adj[v]
        for x in reversed(vs):
            if depth + (x >> 6) <= best:
                return
            v = x & 63
            new = cand & cadj[v]
            if new:
                if depth + 1 + new.bit_count() > best:
                    expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= BIT[v]

    expand(comp_mask, 0)
    return best


def solve_one(adj, n):
    total = 0
    seen = 0
    for v in range(n):
        if not adj[v] or (seen >> v) & 1:
            continue
        bit = BIT[v]
        comp_mask = bit
        frontier = bit
        cols = [bit, 0]
        parity = 0
        deg_sum = 0
        bip = True
        while frontier:
            nxt = 0
            f = frontier
            same = cols[parity]
            while f:
                lsb = f & -f
                x = lsb.bit_length() - 1
                f ^= lsb
                ax = adj[x]
                deg_sum += ax.bit_count()
                if ax & same:
                    bip = False
                nxt |= ax
            nxt &= ~comp_mask
            comp_mask |= nxt
            parity ^= 1
            cols[parity] |= nxt
            frontier = nxt
        seen |= comp_mask
        size = comp_mask.bit_count()
        if bip:
            total += matching(adj, cols[0])
        elif deg_sum * 4 <= 17 * size:  # average degree <= 4.25
            total += size - mis_reduce(adj, comp_mask)
        else:
            comp = []
            m = comp_mask
            while m:
                lsb = m & -m
                comp.append(lsb.bit_length() - 1)
                m ^= lsb
            total += size - mis_clique(adj, comp_mask, comp)
    return total


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = os.listdir(indir)
    name = names[0]
    for cand in names:
        if cand.endswith(".in"):
            name = cand
            break
    with open(os.path.join(indir, name), "rb") as fh:
        raw = fh.read()
    if make_scanner is not None:
        try:
            text = "[" + raw.translate(TAB).rstrip(b",").decode() + "]"
            data = make_scanner(_Ctx())(text, 0)[0]
        except Exception:
            data = list(map(int, raw.split()))
    else:
        data = list(map(int, raw.split()))
    out = []
    p = 1
    for _ in range(data[0]):
        n = data[p]
        m = data[p + 1]
        p += 2
        if m == 0:
            out.append("0")
        elif m == 1:
            out.append("1")
            p += 2
        else:
            adj = [0] * n
            it = iter(data[p:p + 2 * m])
            p += 2 * m
            for u, v in zip(it, it):
                adj[u] |= BIT[v]
                adj[v] |= BIT[u]
            out.append(str(solve_one(adj, n)))
    os.makedirs(outdir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name.rsplit(".", 1)[0]
    with open(os.path.join(outdir, stem + ".out"), "wb") as fh:
        fh.write(("\n".join(out) + "\n").encode())


if __name__ == "__main__":
    main()
