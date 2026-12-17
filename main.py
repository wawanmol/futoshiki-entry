import os
import sys

_cache = {}
_VS = [str(i.bit_length()) for i in range(256)]


def _tables(n):
    t = _cache.get(n)
    if t is not None:
        return t
    nc = n * n
    peers = []
    for r in range(n):
        for c in range(n):
            ps = []
            base = r * n
            for cc in range(n):
                if cc != c:
                    ps.append(base + cc)
            for rr in range(n):
                if rr != r:
                    ps.append(rr * n + c)
            peers.append(tuple(ps))
    units = []
    for r in range(n):
        units.append(tuple(range(r * n, r * n + n)))
    for c in range(n):
        units.append(tuple(rr * n + c for rr in range(n)))
    cell_units = []
    for r in range(n):
        for c in range(n):
            cell_units.append((r, n + c))
    full = (1 << n) - 1
    pop = [bin(i).count("1") for i in range(256)]
    below = [0] * 256
    above = [0] * 256
    for mm in range(1, 256):
        mx = mm.bit_length()
        mn = (mm & -mm).bit_length()
        below[mm] = (1 << (mx - 1)) - 1
        above[mm] = full & (~((1 << mn) - 1))
    t = (peers, units, cell_units, full, pop, below, above)
    _cache[n] = t
    return t


def solve_one(n, givens, ineqs):
    peers, units, cell_units, full, POP, BELOW, ABOVE = _tables(n)
    nc = n * n
    # inequality adjacency: for cell, list of (other, kind); kind 0: cell < other, 1: other < cell
    adj = [[] for _ in range(nc)]
    deg = [0] * nc
    for a, b in ineqs:
        adj[a].append((b, 0))
        adj[b].append((a, 1))
        deg[a] += 1
        deg[b] += 1
    adj = [tuple(x) for x in adj]
    nunits = 2 * n

    def propagate(dom, stack, ustack):
        inq = bytearray(nc)
        uinq = bytearray(nunits)
        for c in stack:
            inq[c] = 1
        for u in ustack:
            uinq[u] = 1
        while stack or ustack:
            while stack:
                c = stack.pop()
                inq[c] = 0
                m = dom[c]
                if m == 0:
                    return False
                if m & (m - 1) == 0:
                    nm_bit = ~m
                    for p in peers[c]:
                        pm = dom[p]
                        if pm & m:
                            npm = pm & nm_bit
                            if npm == 0:
                                return False
                            dom[p] = npm
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                for other, kind in adj[c]:
                    om = dom[other]
                    if kind == 0:
                        # c < other: other must exceed min(c)
                        nom = om & ABOVE[m]
                        if nom != om:
                            if nom == 0:
                                return False
                            dom[other] = nom
                            om = nom
                            if not inq[other]:
                                inq[other] = 1
                                stack.append(other)
                        # c must stay below max(other)
                        nm2 = m & BELOW[om]
                        if nm2 != m:
                            if nm2 == 0:
                                return False
                            dom[c] = nm2
                            m = nm2
                            if not inq[c]:
                                inq[c] = 1
                                stack.append(c)
                    else:
                        # other < c: c must exceed min(other)
                        nm2 = m & ABOVE[om]
                        if nm2 != m:
                            if nm2 == 0:
                                return False
                            dom[c] = nm2
                            m = nm2
                            if not inq[c]:
                                inq[c] = 1
                                stack.append(c)
                        # other must stay below max(c)
                        nom = om & BELOW[m]
                        if nom != om:
                            if nom == 0:
                                return False
                            dom[other] = nom
                            if not inq[other]:
                                inq[other] = 1
                                stack.append(other)
                cu = cell_units[c]
                u0 = cu[0]
                if not uinq[u0]:
                    uinq[u0] = 1
                    ustack.append(u0)
                u1 = cu[1]
                if not uinq[u1]:
                    uinq[u1] = 1
                    ustack.append(u1)
            while ustack:
                u = ustack.pop()
                uinq[u] = 0
                unit = units[u]
                seen_once = 0
                seen_twice = 0
                pair_cells = []
                for cell in unit:
                    mm = dom[cell]
                    seen_twice |= seen_once & mm
                    seen_once |= mm
                    if POP[mm] == 2:
                        pair_cells.append(cell)
                if seen_once != full:
                    return False
                singles = seen_once & ~seen_twice
                while singles:
                    lb = singles & -singles
                    singles ^= lb
                    for cell in unit:
                        if dom[cell] & lb:
                            if dom[cell] != lb:
                                dom[cell] = lb
                                if not inq[cell]:
                                    inq[cell] = 1
                                    stack.append(cell)
                            break
                # naked pairs
                for ii in range(len(pair_cells)):
                    ci = pair_cells[ii]
                    mi = dom[ci]
                    for jj in range(ii + 1, len(pair_cells)):
                        cj = pair_cells[jj]
                        if dom[cj] == mi:
                            keep = ~mi
                            for cell in unit:
                                if cell != ci and cell != cj:
                                    cm = dom[cell]
                                    if cm & mi:
                                        ncm = cm & keep
                                        if ncm == 0:
                                            return False
                                        dom[cell] = ncm
                                        if not inq[cell]:
                                            inq[cell] = 1
                                            stack.append(cell)
                            break
        return True

    def search(dom):
        # pick MRV cell, tie-break by inequality degree (static), then lowest index
        best = -1
        best_pc = 99
        best_deg = -1
        for i in range(nc):
            m = dom[i]
            pc = POP[m]
            if pc > 1:
                if pc < best_pc:
                    best_pc = pc
                    best = i
                    best_deg = -1
                if pc == best_pc:
                    d = 0
                    for p in peers[i]:
                        if POP[dom[p]] > 1:
                            d += 1
                    d += deg[i] * 2
                    if d > best_deg:
                        best_deg = d
                        best = i
        if best < 0:
            return dom
        m = dom[best]
        cand = []
        mm = m
        while mm:
            lb = mm & -mm
            mm ^= lb
            cnt = 0
            for p in peers[best]:
                if dom[p] & lb:
                    cnt += 1
            cand.append((cnt, lb))
        cand.sort()
        for _, lb in cand:
            nd = dom[:]
            nd[best] = lb
            if propagate(nd, [best], []):
                r = search(nd)
                if r is not None:
                    return r
        return None

    dom = [full] * nc
    for i, g in enumerate(givens):
        if g:
            dom[i] = 1 << (g - 1)
    if not propagate(dom, list(range(nc)), list(range(nunits))):
        return None
    return search(dom)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for f in os.listdir(in_dir):
            if f.endswith(".in"):
                name = f
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    pos = 1
    t = nums[0]
    out_parts = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nc = n * n
        givens = nums[pos:pos + nc]
        pos += nc
        ineqs = []
        for _i in range(k):
            r1 = nums[pos]
            c1 = nums[pos + 1]
            r2 = nums[pos + 2]
            c2 = nums[pos + 3]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        sol = solve_one(n, givens, ineqs)
        # sol is list of singleton masks
        rows = []
        vs = _VS
        for r in range(n):
            base = r * n
            rows.append(" ".join(vs[sol[base + c]] for c in range(n)))
        out_parts.append("\n".join(rows))
    text = "\n".join(out_parts) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


main()
