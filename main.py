import os
from math import ceil


def solve_one(U, masks):
    """Exact minimum set cover for one instance (bitmask representation)."""
    full = (1 << U) - 1
    union = 0
    uniq = set()
    for m in masks:
        if m:
            union |= m
            uniq.add(m)
    if union != full:
        return -1
    if full in uniq:
        return 1

    # Keep only maximal sets: a set contained in another is never needed
    # in a minimum cover (swap it for the larger set).
    sets = sorted(uniq, key=int.bit_count, reverse=True)
    kept = []
    for m in sets:
        for k in kept:
            if m & ~k == 0:
                break
        else:
            kept.append(m)
    sets = kept
    sizes = [m.bit_count() for m in sets]
    prefix = [0]  # prefix[r] = most elements r sets could cover by size
    for s in sizes:
        prefix.append(prefix[-1] + s)

    # Greedy cover: an upper bound.
    covered = 0
    ub = 0
    while covered != full:
        best = 0
        best_gain = -1
        notcov = ~covered
        for m in sets:
            g = (m & notcov).bit_count()
            if g > best_gain:
                best_gain = g
                best = m
        covered |= best
        ub += 1

    # Lower bound from set sizes alone.
    lb = 1
    while prefix[lb] < U:
        lb += 1
    if lb >= ub:
        return ub

    # Per-element candidate set indices and conflict masks (union of the
    # sets containing the element).
    elem_cand = [[] for _ in range(U)]
    conflict = [0] * U
    for i, m in enumerate(sets):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            elem_cand[e].append(i)
            conflict[e] |= m
            mm ^= b
    counts = [len(x) for x in elem_cand]

    # Packing lower bound: elements no two of which share a set each
    # need a distinct set in any cover.
    order = sorted(range(U), key=lambda e: conflict[e].bit_count())
    blocked = 0
    packing = 0
    for e in order:
        if not (blocked >> e) & 1:
            packing += 1
            blocked |= conflict[e]
    if packing > lb:
        lb = packing

    # Fractional packing (dual) lower bound by water-filling: raise a
    # weight on every still-active element at the same rate until some
    # set's total weight reaches 1, then deactivate that set's elements.
    # The weights stay feasible for the dual LP, so their sum bounds
    # any cover from below.
    set_elems = []
    for m in sets:
        els = []
        mm = m
        while mm:
            b = mm & -mm
            els.append(b.bit_length() - 1)
            mm ^= b
        set_elems.append(els)
    active = [True] * U
    set_weight = [0.0] * len(sets)
    act_cnt = [len(els) for els in set_elems]
    total = 0.0
    nact = U
    while nact:
        dt = 1e9
        for i in range(len(sets)):
            a = act_cnt[i]
            if a:
                t = (1.0 - set_weight[i]) / a
                if t < dt:
                    dt = t
        if dt >= 1e9:
            break
        total += dt * nact
        tight = []
        for i in range(len(sets)):
            a = act_cnt[i]
            if a:
                set_weight[i] += dt * a
                if set_weight[i] >= 1.0 - 1e-12:
                    tight.append(i)
        for i in tight:
            for e in set_elems[i]:
                if active[e]:
                    active[e] = False
                    nact -= 1
                    for j in elem_cand[e]:
                        act_cnt[j] -= 1
    water_lb = ceil(total - 1e-9)
    if water_lb > lb:
        lb = water_lb
    if lb >= ub:
        return ub

    pack_bits = [(1 << e, conflict[e]) for e in order]
    elem_order = sorted(range(U), key=lambda e: counts[e])
    elem_order_bits = [1 << e for e in elem_order]
    failed = {}  # uncovered mask -> largest rem already proved infeasible

    def dfs(uncovered, rem, need, sets=sets, prefix=prefix, failed=failed,
            elem_cand=elem_cand, conflict=conflict,
            elem_order=elem_order, elem_order_bits=elem_order_bits,
            pack_bits=pack_bits, U=U):
        # Can `rem` sets cover `uncovered` (which has `need` elements)?
        if not uncovered:
            return True
        if rem == 0 or prefix[rem] < need:
            return False
        prev = failed.get(uncovered)
        if prev is not None and prev >= rem:
            return False
        # Dynamic gain bound: the rem largest gains against the current
        # uncovered set must reach `need`. Any set used next must gain
        # at least `thresh` new elements.
        gains = [(m & uncovered).bit_count() for m in sets]
        top = sorted(gains, reverse=True)
        if sum(top[:rem]) < need:
            failed[uncovered] = rem
            return False
        thresh = need - sum(top[:rem - 1]) if rem > 1 else need
        if prefix[rem] - need <= 6:
            # Tight capacity: static packing bound first, then branch
            # on the uncovered element with the fewest viable
            # candidates (gain >= thresh).
            blocked = 0
            pk = 0
            for bit, conf in pack_bits:
                if uncovered & bit and not blocked & bit:
                    pk += 1
                    if pk > rem:
                        failed[uncovered] = rem
                        return False
                    blocked |= conf
            cnt = [0] * U
            for i, m in enumerate(sets):
                if gains[i] >= thresh:
                    mm = m & uncovered
                    while mm:
                        b = mm & -mm
                        cnt[b.bit_length() - 1] += 1
                        mm ^= b
            be = -1
            bc = 1000
            mm = uncovered
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                if cnt[e] < bc:
                    bc = cnt[e]
                    be = e
                mm ^= b
            if bc == 0:
                failed[uncovered] = rem
                return False
        else:
            # Packing bound on the uncovered elements, greedily picking
            # the element whose conflict set removes the fewest others.
            rest = uncovered
            pk = 0
            while rest:
                mm = rest
                be2 = -1
                bc = 1000
                while mm:
                    b = mm & -mm
                    e = b.bit_length() - 1
                    c = (conflict[e] & rest).bit_count()
                    if c < bc:
                        bc = c
                        be2 = e
                    mm ^= b
                pk += 1
                if pk > rem:
                    failed[uncovered] = rem
                    return False
                rest &= ~conflict[be2]
            # Branch on the uncovered element with fewest covering sets.
            be = -1
            for bit, e in zip(elem_order_bits, elem_order):
                if uncovered & bit:
                    be = e
                    break
        ranked = [(gains[i], sets[i]) for i in elem_cand[be]
                  if gains[i] >= thresh]
        ranked.sort(reverse=True)
        # Drop candidates whose new coverage is contained in another
        # candidate's: the larger one can always replace it.
        cand = []
        cand_new = []
        for g, m in ranked:
            nm = m & uncovered
            for k in cand_new:
                if nm & ~k == 0:
                    break
            else:
                cand.append((g, m))
                cand_new.append(nm)
        for g, m in cand:
            if dfs(uncovered & ~m, rem - 1, need - g):
                return True
        if failed.get(uncovered, -1) < rem:
            failed[uncovered] = rem
        return False

    # Iterative deepening from the lower bound.
    for k in range(lb, ub):
        if dfs(full, k, U):
            return k
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    for _ in range(nums[0]):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        append = masks.append
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[pos]
                pos += 1
            append(m)
        out.append(str(solve_one(U, masks)))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(out) + "\n")


main()
