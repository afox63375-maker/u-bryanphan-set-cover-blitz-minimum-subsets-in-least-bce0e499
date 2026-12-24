"""Exact minimum set cover, tuned for universes of at most 40 elements.

Subsets are Python integer bitmasks.  Each instance is reduced before any
search: empty, duplicated and dominated subsets are dropped (only maximal
subsets can be needed, since replacing a subset by a maximal superset never
hurts a cover), the elements are relabelled rarest-first (so the lowest set
bit of the uncovered mask is always an element contained in the fewest
subsets), disconnected components are solved separately, and subsets forced
by an element contained in only one subset are taken immediately.

A greedy cover, with redundant picks removed, gives an upper bound.  The
largest subset sizes give a counting lower bound: any r subsets cover at
most as many elements as the r largest subsets combined.  When the bounds
do not meet, a decision search tries budgets lower, lower + 1, ...  It
branches on the rarest uncovered element, tries its subsets in order of
decreasing new coverage, skips branches whose new coverage is contained in
an earlier branch, and prunes with the counting bound, with a packing bound
(elements no two of which share a subset each need their own subset), and
with a memo of uncovered masks that already failed at a given budget.
"""

import os


def solve_masks(full, raw_masks):
    """Minimum number of masks from raw_masks covering full, or -1."""
    if not full:
        return 0
    masks = list({mask for mask in raw_masks if mask})
    union = 0
    for mask in masks:
        union |= mask
    if union != full:
        return -1
    universe = full.bit_count()
    masks = sorted(masks, key=int.bit_count, reverse=True)
    sizes_all = [mask.bit_count() for mask in masks]
    if sizes_all[0] == universe:
        return 1

    # Keep maximal subsets only.  A dominator of a subset must contain its
    # lowest element, so only kept subsets containing that element are
    # checked.  Degrees (subsets per element) are counted along the way.
    width = full.bit_length()
    kept = []
    kept_sizes = []
    elem_kept = [[] for _ in range(width)]
    degree = [0] * width
    for mask, size in zip(masks, sizes_all):
        first = (mask & -mask).bit_length() - 1
        for other in elem_kept[first]:
            if mask | other == other:
                break
        else:
            kept.append(mask)
            kept_sizes.append(size)
            rest = mask
            while rest:
                bit = rest & -rest
                elem = bit.bit_length() - 1
                degree[elem] += 1
                elem_kept[elem].append(mask)
                rest ^= bit
    masks = kept
    sizes = kept_sizes

    # Relabel elements rarest-first, rebuilding the per-element subset
    # lists and conflict masks (elements sharing a subset with each one).
    elems = sorted(
        (elem for elem in range(width) if full >> elem & 1),
        key=degree.__getitem__,
    )
    perm = [0] * width
    for new_label, old_label in enumerate(elems):
        perm[old_label] = new_label
    elem_sets = [[] for _ in range(universe)]
    conflict = [0] * universe
    relabeled = []
    for mask in masks:
        new_mask = 0
        new_elems = []
        rest = mask
        while rest:
            bit = rest & -rest
            new_elem = perm[bit.bit_length() - 1]
            new_mask |= 1 << new_elem
            new_elems.append(new_elem)
            rest ^= bit
        relabeled.append(new_mask)
        for new_elem in new_elems:
            elem_sets[new_elem].append(new_mask)
            conflict[new_elem] |= new_mask
    masks = relabeled
    full = (1 << universe) - 1

    # Split into connected components (elements linked by sharing a
    # subset); each component must be covered by its own subsets.
    remaining = full
    components = []
    while remaining:
        seed = remaining & -remaining
        component = seed
        frontier = seed
        while frontier:
            expand = 0
            rest = frontier
            while rest:
                bit = rest & -rest
                expand |= conflict[bit.bit_length() - 1]
                rest ^= bit
            frontier = expand & remaining & ~component
            component |= frontier
        components.append(component)
        remaining &= ~component
    if len(components) > 1:
        return sum(
            solve_masks(component, [mask for mask in masks if mask & component])
            for component in components
        )

    # Elements contained in a single subset force that subset to be taken.
    if degree[elems[0]] == 1:
        forced = set()
        index = 0
        while index < universe and degree[elems[index]] == 1:
            forced.add(elem_sets[index][0])
            index += 1
        covered = 0
        for mask in forced:
            covered |= mask
        rest = full & ~covered
        return len(forced) + solve_masks(rest, [mask & rest for mask in masks])

    # Counting lower bound from the largest subset sizes.
    prefix = [0]
    total = 0
    for size in sizes:
        total += size
        prefix.append(total)
    lower = 1
    while prefix[lower] < universe:
        lower += 1

    # Greedy upper bound: repeatedly take the subset covering the most
    # uncovered elements.  Subsets are size-sorted, so the scan can stop
    # once no later subset is larger than the best coverage found.
    bit_count = int.bit_count
    uncovered = full
    chosen = []
    while uncovered:
        best_mask = 0
        best_cover = -1
        for mask, size in zip(masks, sizes):
            if size <= best_cover:
                break
            cover = bit_count(mask & uncovered)
            if cover > best_cover:
                best_cover = cover
                best_mask = mask
        uncovered &= ~best_mask
        chosen.append(best_mask)
    upper = len(chosen)

    # Remove greedy picks made redundant by later picks.
    if upper > lower:
        counts = [0] * universe
        for mask in chosen:
            rest = mask
            while rest:
                bit = rest & -rest
                counts[bit.bit_length() - 1] += 1
                rest ^= bit
        index = 0
        while index < len(chosen) and upper > lower:
            mask = chosen[index]
            rest = mask
            removable = True
            while rest:
                bit = rest & -rest
                if counts[bit.bit_length() - 1] < 2:
                    removable = False
                    break
                rest ^= bit
            if removable:
                rest = mask
                while rest:
                    bit = rest & -rest
                    counts[bit.bit_length() - 1] -= 1
                    rest ^= bit
                chosen.pop(index)
                upper -= 1
            else:
                index += 1
    if lower >= upper:
        return upper

    failed = {}

    def search(uncovered, budget, prefix=prefix, conflict=conflict,
               failed=failed, failed_get=failed.get, bit_count=int.bit_count,
               elem_sets=elem_sets):
        """True when uncovered can be covered with budget subsets."""
        if not uncovered:
            return True
        # Rarest uncovered element: the lowest set bit after relabelling.
        candidates = elem_sets[(uncovered & -uncovered).bit_length() - 1]
        if budget == 1:
            for mask in candidates:
                if uncovered | mask == mask:
                    return True
            return False
        count = bit_count(uncovered)
        if count > prefix[budget]:
            return False
        # Packing bound, rarest elements first.
        rest = uncovered
        packing = 0
        while rest:
            bit = rest & -rest
            packing += 1
            if packing > budget:
                return False
            rest &= ~conflict[bit.bit_length() - 1]
        if budget <= failed_get(uncovered, 0):
            return False
        # The subset taken now must cover enough new elements for the
        # remaining budget to have any chance under the counting bound.
        need = count - prefix[budget - 1]
        branches = []
        append = branches.append
        for mask in candidates:
            inter = mask & uncovered
            cover = bit_count(inter)
            if cover >= need:
                if inter == uncovered:
                    return True
                append((cover, mask))
        branches = sorted(branches, reverse=True)
        tried = []
        for _cover, mask in branches:
            inter = mask & uncovered
            for seen in tried:
                if inter | seen == seen:
                    break
            else:
                tried.append(inter)
                if search(uncovered & ~mask, budget - 1):
                    return True
        if budget > failed_get(uncovered, 0):
            failed[uncovered] = budget
        return False

    for budget in range(lower, upper):
        if search(full, budget):
            return budget
    return upper


def main():
    """Read the single /input/*.in file and write /output/<id>.out."""
    name = ""
    for entry in os.listdir("/input"):
        if entry.endswith(".in"):
            name = entry
            break
    with open("/input/" + name, "rb") as handle:
        numbers = list(map(int, handle.read().split()))

    pos = 1
    answers = []
    append = answers.append
    for _ in range(numbers[0]):
        universe_size = numbers[pos]
        subset_count = numbers[pos + 1]
        pos += 2
        masks = []
        add_mask = masks.append
        for _ in range(subset_count):
            size = numbers[pos]
            pos += 1
            mask = 0
            for index in range(pos, pos + size):
                mask |= 1 << numbers[index]
            pos += size
            add_mask(mask)
        append(str(solve_masks((1 << universe_size) - 1, masks)))

    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name[:-3] + ".out", "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
