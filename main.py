"""Exact minimum set cover solver.

Reads one batch of instances and writes, for each instance, the exact
minimum number of subsets whose union is the whole universe (or -1 when
some element belongs to no subset).

Method
------
Subsets are bitmasks over the universe.  Empty, duplicate and dominated
subsets are dropped, and elements are relabelled by increasing frequency
so the rarest uncovered element is always the lowest set bit of the
uncovered mask.

An upper bound comes from a greedy cover (with redundant subsets
stripped), improved by a short min-conflicts local search that tries to
cover the universe with one subset fewer.  Exactness comes from a
decision search: for k = lower bound, lower bound + 1, ..., it either
finds a cover with k subsets or proves none exists, stopping at the
upper bound.  The search branches on the rarest uncovered element
(some subset covering it must be chosen), tries subsets in order of
newly covered elements, and prunes with two lower bounds:

* a size bound -- the k largest subsets together hold too few elements;
* a packing bound -- a set of uncovered elements pairwise sharing no
  subset needs a distinct subset for each of its elements.

Failed uncovered masks are memoised with the largest limit for which
they are known to be uncoverable.
"""

import os
import sys


class _Random:
    """Tiny deterministic xorshift generator for the local search.

    The heuristic only needs cheap, reproducible randomness; exactness
    never depends on it.
    """

    def __init__(self, seed):
        self.state = seed & 0xFFFFFFFF or 0x9E3779B9

    def below(self, bound):
        state = self.state
        state ^= (state << 13) & 0xFFFFFFFF
        state ^= state >> 17
        state ^= (state << 5) & 0xFFFFFFFF
        self.state = state
        return state % bound


def _local_search(universe_size, sets, set_elements, covering_indices,
                  target, chosen, rng, step_budget):
    """Try to cover the universe with ``target`` subsets.

    Starts from ``chosen`` (a cover, possibly larger than ``target``),
    drops the subsets with the fewest private elements, then repeatedly
    swaps one chosen subset for an unchosen subset covering a random
    uncovered element, choosing the swap that minimises the number of
    uncovered elements.  Returns the new chosen list on success, else
    ``None``.  This is only a heuristic for improving the upper bound.
    """
    chosen = list(chosen)
    while len(chosen) > target:
        counts = [0] * universe_size
        for index in chosen:
            for element in set_elements[index]:
                counts[element] += 1
        drop = min(
            range(len(chosen)),
            key=lambda pos: sum(
                1 for element in set_elements[chosen[pos]]
                if counts[element] == 1
            ),
        )
        chosen.pop(drop)

    in_chosen = [False] * len(sets)
    counts = [0] * universe_size
    for index in chosen:
        in_chosen[index] = True
        for element in set_elements[index]:
            counts[element] += 1
    uncovered = 0
    for element in range(universe_size):
        if counts[element] == 0:
            uncovered |= 1 << element

    tabu_until = [-1] * len(sets)
    step = 0
    while uncovered and step < step_budget:
        step += 1
        # Pick a random uncovered element.
        pick = rng.below(uncovered.bit_count())
        rest = uncovered
        while pick:
            rest &= rest - 1
            pick -= 1
        element = (rest & -rest).bit_length() - 1

        # Private elements of each chosen subset (covered only by it):
        # removing a subset uncovers exactly those not covered by the
        # subset swapped in.
        private = []
        for index in chosen:
            mask = 0
            for member in set_elements[index]:
                if counts[member] == 1:
                    mask |= 1 << member
            private.append(mask)

        best_delta = None
        best_swaps = []
        for new_index in covering_indices[element]:
            if in_chosen[new_index]:
                continue
            gain = (uncovered & sets[new_index]).bit_count()
            not_new = ~sets[new_index]
            for position, old_index in enumerate(chosen):
                if tabu_until[old_index] > step:
                    continue
                delta = (private[position] & not_new).bit_count() - gain
                if best_delta is None or delta < best_delta:
                    best_delta = delta
                    best_swaps = [(position, old_index, new_index)]
                elif delta == best_delta:
                    best_swaps.append((position, old_index, new_index))
        if not best_swaps:
            tabu_until = [-1] * len(sets)
            continue

        position, old_index, new_index = best_swaps[
            rng.below(len(best_swaps))
        ]
        for member in set_elements[old_index]:
            counts[member] -= 1
            if counts[member] == 0:
                uncovered |= 1 << member
        for member in set_elements[new_index]:
            if counts[member] == 0:
                uncovered &= ~(1 << member)
            counts[member] += 1
        chosen[position] = new_index
        in_chosen[old_index] = False
        in_chosen[new_index] = True
        tabu_until[old_index] = step + 7

    return chosen if not uncovered else None


def solve_one(universe_size, masks):
    """Return the exact minimum cover size, or -1 if impossible."""
    if universe_size == 0:
        return 0
    full = (1 << universe_size) - 1

    # Drop empty and duplicate subsets; check that a cover exists.
    unique = list(dict.fromkeys(mask for mask in masks if mask))
    union = 0
    for mask in unique:
        union |= mask
    if union != full:
        return -1
    if full in unique:
        return 1

    # Frequencies and covering subsets, for dominance removal.  A
    # subset contained in another is never needed; a dominator must
    # contain the subset's rarest element, so only subsets covering
    # that element need checking.
    freq = [0] * universe_size
    covering = [[] for _ in range(universe_size)]
    for mask in unique:
        rest = mask
        while rest:
            bit = rest & -rest
            element = bit.bit_length() - 1
            freq[element] += 1
            covering[element].append(mask)
            rest ^= bit

    sets = []
    for mask in unique:
        rarest = None
        rarest_freq = None
        rest = mask
        while rest:
            bit = rest & -rest
            element = bit.bit_length() - 1
            if rarest_freq is None or freq[element] < rarest_freq:
                rarest = element
                rarest_freq = freq[element]
            rest ^= bit
        size = mask.bit_count()
        if not any(
            other != mask and other.bit_count() > size and mask | other == other
            for other in covering[rarest]
        ):
            sets.append(mask)

    # Relabel elements by increasing frequency (after dominance
    # removal), so the rarest uncovered element is the lowest set bit
    # of the uncovered mask.  Rebuild covering lists and, for the
    # packing bound, each element's conflict mask (the elements that
    # share a subset with it).
    freq = [0] * universe_size
    for mask in sets:
        rest = mask
        while rest:
            bit = rest & -rest
            freq[bit.bit_length() - 1] += 1
            rest ^= bit
    order = sorted(range(universe_size), key=freq.__getitem__)
    new_position = [0] * universe_size
    for position, element in enumerate(order):
        new_position[element] = position
    relabelled = []
    for mask in sets:
        new_mask = 0
        rest = mask
        while rest:
            bit = rest & -rest
            new_mask |= 1 << new_position[bit.bit_length() - 1]
            rest ^= bit
        relabelled.append(new_mask)
    sets = relabelled

    covering = [[] for _ in range(universe_size)]
    conflict = [0] * universe_size
    for mask in sets:
        rest = mask
        while rest:
            bit = rest & -rest
            element = bit.bit_length() - 1
            covering[element].append(mask)
            conflict[element] |= mask
            rest ^= bit

    # Greedy upper bound, with redundant subsets stripped.
    uncovered = full
    chosen = []
    while uncovered:
        gains = [(mask & uncovered).bit_count() for mask in sets]
        index = max(range(len(sets)), key=gains.__getitem__)
        chosen.append(index)
        uncovered &= ~sets[index]
    for index in list(chosen):
        rest_union = 0
        for other in chosen:
            if other != index:
                rest_union |= sets[other]
        if rest_union == full:
            chosen.remove(index)
    best = len(chosen)

    # Size lower bound table: covering n elements needs at least k
    # subsets when the k largest subsets together hold fewer than n.
    sizes = sorted((mask.bit_count() for mask in sets), reverse=True)
    prefix = [0]
    for size in sizes:
        prefix.append(prefix[-1] + size)
    size_bound = [0] * (universe_size + 1)
    k = 0
    for n in range(1, universe_size + 1):
        while prefix[k] < n:
            k += 1
        size_bound[n] = k

    # Packing order: smallest conflict set first.
    pack = [
        (1 << element, conflict[element])
        for element in sorted(
            range(universe_size),
            key=lambda e: conflict[e].bit_count(),
        )
    ]

    def packing_bound(mask):
        count = 0
        rest = mask
        for bit, conflict_mask in pack:
            if rest & bit:
                count += 1
                rest &= ~conflict_mask
                if not rest:
                    break
        return count

    lower = max(size_bound[universe_size], packing_bound(full))
    if best <= lower:
        return best

    # Improve the upper bound with a short local search.  Skipped for
    # small instances, where the exact search is already trivial.
    if universe_size >= 15:
        set_elements = []
        covering_indices = [[] for _ in range(universe_size)]
        for index, mask in enumerate(sets):
            elements = []
            rest = mask
            while rest:
                bit = rest & -rest
                element = bit.bit_length() - 1
                elements.append(element)
                covering_indices[element].append(index)
                rest ^= bit
            set_elements.append(elements)
        rng = _Random(0x2545F491 ^ (universe_size << 8) ^ len(sets)
                      ^ (sets[0] if sets else 0))
        while best > lower:
            improved = _local_search(
                universe_size, sets, set_elements, covering_indices,
                best - 1, chosen, rng, step_budget=20,
            )
            if improved is None:
                break
            chosen = improved
            best -= 1

    # Decision search: can the uncovered mask be covered with at most
    # ``limit`` subsets?  ``failed`` memoises masks known to be
    # uncoverable within a given limit, shared across increasing k.
    failed = {}

    # Default arguments bind the tables above as locals for speed.
    def can_cover(uncovered, limit, size_bound=size_bound, pack=pack,
                  covering=covering, failed=failed):
        if not uncovered:
            return True
        if limit == 0:
            return False
        count = uncovered.bit_count()
        if size_bound[count] > limit:
            return False
        # Packing bound, with early exit once it exceeds the limit.
        packed = 0
        rest = uncovered
        for bit, conflict_mask in pack:
            if rest & bit:
                packed += 1
                if packed > limit:
                    return False
                rest &= ~conflict_mask
                if not rest:
                    break
        previous = failed.get(uncovered)
        if previous is not None and previous >= limit:
            return False

        # Branch on the rarest uncovered element (lowest set bit after
        # relabelling): some subset covering it must be chosen.  Try
        # subsets covering the most new elements first.
        options = [
            ((mask & uncovered).bit_count(), -position, mask)
            for position, mask in enumerate(
                covering[(uncovered & -uncovered).bit_length() - 1]
            )
        ]
        options.sort(reverse=True)

        tried_parts = []
        for gain, _position, mask in options:
            if size_bound[count - gain] > limit - 1:
                break  # later options cover no more new elements
            part = mask & uncovered
            dominated = False
            for other in tried_parts:
                if part | other == other:
                    dominated = True  # earlier option covers a superset
                    break
            if dominated:
                continue
            tried_parts.append(part)
            if can_cover(uncovered & ~mask, limit - 1):
                return True
        if failed.get(uncovered, -1) < limit:
            failed[uncovered] = limit
        return False

    for k in range(lower, best):
        if can_cover(full, k):
            return k
    return best


def solve(data):
    """Solve a whole input file (bytes) and return output text."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        universe_size = numbers[pos]
        subset_count = numbers[pos + 1]
        pos += 2
        masks = []
        for _ in range(subset_count):
            size = numbers[pos]
            pos += 1
            mask = 0
            for _ in range(size):
                mask |= 1 << numbers[pos]
                pos += 1
            masks.append(mask)
        answers.append(str(solve_one(universe_size, masks)))
    return "\n".join(answers) + "\n"


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    input_path = None
    try:
        names = sorted(os.listdir(input_dir))
    except OSError:
        names = []
    for name in names:
        path = os.path.join(input_dir, name)
        if os.path.isfile(path):
            input_path = path
            break

    if input_path is None:
        # Local testing fallback: stdin -> stdout.
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return

    with open(input_path, "rb") as handle:
        result = solve(handle.read())
    os.makedirs(output_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(input_path))[0]
    with open(os.path.join(output_dir, stem + ".out"), "w") as handle:
        handle.write(result)


if __name__ == "__main__":
    main()
