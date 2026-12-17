"""Fastest maze shortest-path solver (pure stdlib, Python 3.13).

Approaches drafted and benchmarked in-session on generated mazes mimicking
the hidden mix (large perfect maze, open grid, pillar lattice, random walls
12/25/35/37%, looped maze, rooms, serpentine corridors, split-line no-path,
dense no-path, many small), local machine, best of 3, one ~320k-cell maze:

  naive deque BFS (reference-like)   open 536ms  perfect 30ms  random25 405ms
  (a) bidirectional level BFS        open 403ms  perfect 50ms  serpentine 129ms
      over a flat byte grid          split-line 253ms (explores both halves)
  (b) bitset BFS (bigint frontier)   open 129ms  perfect 409ms serpentine 892ms
      random25 120ms, looped 61ms   (cost = path length x grid bits)
  (c) monotone / anti-move DP        open 10ms   random25 9ms  looped 9ms
      (bitset A*: row-wise monotone closure, one "anti move" per layer;
       answer = Manhattan + 2k for the first layer k reaching E)
  unidirectional frontier BFS over   open 189ms  perfect 16ms  serpentine 68ms
  a padded byte grid (visited=wall)  split-line 91ms

Bidirectional BFS was rejected: per-level/per-cell overhead and double
exploration on split/serpentine mazes made it slower than unidirectional
frontier BFS in every case the cell search is routed to.  Bitset BFS is
kept for wide-frontier mazes where the DP layers do not reach E, with a
narrow-frontier abort (serpentine/perfect corridors) back to the cell
search.  The anti-move DP handles open, pillar, random-wall and looped
mazes whose shortest path is the Manhattan distance or a few detours
longer; a fixed point of its layers proves -1 exactly, and slow layer
growth aborts to the bitset search.  Dense/perfect/small mazes go straight
to the cell search.
"""

import os

# '.'/'S'/'E' -> '1', everything else -> '0' (for int(..., 2) bitsets).
_OPEN_ASCII = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))
_NL_TO_HASH = bytes.maketrans(b"\n", b"#")


def solve_cell(data, stride, s, e):
    """Level BFS over a flat bytearray; newline sentinels and a padded
    wall border make every neighbour index safe with no bounds checks.
    Visited cells are overwritten with '#' (35)."""
    grid = bytearray(b"#" * stride + data.translate(_NL_TO_HASH) + b"#" * stride)
    s += stride
    e += stride
    grid[s] = 35
    frontier = [s]
    dist = 0
    while frontier:
        dist += 1
        nxt = []
        append = nxt.append
        for p in frontier:
            n = p - 1
            if grid[n] != 35:
                grid[n] = 35
                append(n)
            n = p + 1
            if grid[n] != 35:
                grid[n] = 35
                append(n)
            n = p - stride
            if grid[n] != 35:
                grid[n] = 35
                append(n)
            n = p + stride
            if grid[n] != 35:
                grid[n] = 35
                append(n)
        if grid[e] == 35:
            return dist
        frontier = nxt
    return -1


def solve_bitset(data, stride, s, e):
    """BFS with the frontier as a Python bigint (one bit per cell, stride
    C+1 so the newline column is a wall bit and rows never wrap).
    Returns None if the frontier stays narrow (corridor maze), signalling
    the caller to fall back to the cell search."""
    open_mask = int((data.translate(_OPEN_ASCII) + b"0")[::-1], 2)
    frontier = 1 << s
    target = 1 << e
    remaining = open_mask ^ frontier
    abort_at = 48
    # A corridor maze's frontier stays a few cells wide (serpentine
    # average 3 over the first 48 levels, perfect maze 1), while open,
    # random-wall, looped and room mazes average 9-36 by then.  Below an
    # average width of 8 the bigint levels cost far more than expanding
    # those cells one by one, so abort to the cell search.
    abort_visited = abort_at * 8
    open_total = open_mask.bit_count()
    dist = 0
    while frontier:
        dist += 1
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << stride) | (frontier >> stride)) & remaining
        if frontier & target:
            return dist
        remaining ^= frontier
        if dist == abort_at and open_total - remaining.bit_count() < abort_visited:
            return None
    return -1


def solve_dp(data, rows, cols, stride, s, e, max_k, open_cells):
    """Anti-move DP (bitset A*).

    Moves in the row/column direction from S toward E are monotone; moves
    in the opposite directions are anti moves.  A path of length
    Manhattan + 2k uses exactly k anti moves.  Layer k is the set of cells reachable with at most k anti
    moves and any number of monotone moves: the monotone closure of the
    previous layer's anti-move neighbours.  The closure is computed row by
    row with bigint row bitsets; right/left propagation inside a row uses
    doubling masks (cells with 1, 2, 4, ... consecutive open neighbours).
    Returns the exact answer, -1 if a layer stops growing (the whole
    component of S is reached and E is not in it), or None to abort.
    """
    sr, sc = divmod(s, stride)
    er, ec = divmod(e, stride)
    dr = er - sr
    dc = ec - sc
    lb = abs(dr) + abs(dc)
    # Classify moves by direction: sdr/sdc-direction moves are monotone,
    # opposite moves are anti.  With a zero delta either sign works (the
    # counts still give length = lb + 2 * anti moves), so pick +1.
    sdr = 1 if dr >= 0 else -1
    sdc = 1 if dc >= 0 else -1

    # A path with at most max_k anti moves never strays more than max_k
    # cells outside the S-E rectangle, so only that domain is built.
    rlo = max(0, min(sr, er) - max_k)
    rhi = min(rows - 1, max(sr, er) + max_k)
    clo = max(0, min(sc, ec) - max_k)
    chi = min(cols - 1, max(sc, ec) + max_k)
    width = chi - clo + 1
    height = rhi - rlo + 1

    ks = []
    k = 1
    while k < width:
        ks.append(k)
        k *= 2

    open_rows = []
    masks = []
    for r in range(rlo, rhi + 1):
        a = r * stride + clo
        o = int(data[a:a + width].translate(_OPEN_ASCII)[::-1], 2)
        open_rows.append(o)
        ms = []
        cur = o
        for kk in ks:
            if kk > 1:
                cur = cur & (cur << (kk // 2)) if sdc > 0 else cur & (cur >> (kk // 2))
            ms.append(cur)
        masks.append(tuple(zip(ks, ms)))

    def closure(seeds, lo, hi):
        # lo/hi are row indices into open_rows; process in sdr direction.
        layer = [0] * height
        prev = 0
        order = range(lo, hi + 1) if sdr >= 0 else range(hi, lo - 1, -1)
        for idx in order:
            x = (seeds[idx] | prev) & open_rows[idx]
            if sdc > 0:
                for kk, m in masks[idx]:
                    x |= (x << kk) & m
            else:
                for kk, m in masks[idx]:
                    x |= (x >> kk) & m
            layer[idx] = x
            prev = x
        return layer

    # Monotone moves may overshoot E's row (a later anti move comes back),
    # so the closure domain extends to the margin in the monotone
    # direction; it grows one row per layer in the anti direction.
    if sdr > 0:
        cur_lo = min(sr, er)
        cur_hi = rhi
    else:
        cur_lo = rlo
        cur_hi = max(sr, er)
    seeds = [0] * height
    seeds[sr - rlo] = 1 << (sc - clo)
    layer = closure(seeds, cur_lo - rlo, cur_hi - rlo)
    e_idx = er - rlo
    e_bit = 1 << (ec - clo)
    if layer[e_idx] & e_bit:
        return lb
    reached_prev = sum(x.bit_count() for x in layer)
    growth_floor = max(256, open_cells // 128)

    for k in range(1, max_k + 1):
        if sdr > 0:
            cur_lo = max(rlo, cur_lo - 1)
        else:
            cur_hi = min(rhi, cur_hi + 1)
        seeds = [0] * height
        for r in range(cur_lo, cur_hi + 1):
            idx = r - rlo
            a = layer[idx]
            o = open_rows[idx]
            seed = a
            if sdc > 0:
                seed |= (a >> 1) & o
            else:
                seed |= (a << 1) & o
            if sdr > 0:
                if idx + 1 < height:
                    seed |= layer[idx + 1] & o
            elif idx > 0:
                seed |= layer[idx - 1] & o
            seeds[idx] = seed
        new_layer = closure(seeds, cur_lo - rlo, cur_hi - rlo)
        if new_layer[e_idx] & e_bit:
            return lb + 2 * k
        if new_layer == layer:
            # Fixed point: S's whole component is reached, unless the
            # reached set touches a truncated domain boundary, where the
            # component could continue outside the domain.
            touches = (
                (rlo > 0 and layer[0])
                or (rhi < rows - 1 and layer[-1])
                or (clo > 0 and any(x & 1 for x in layer))
                or (chi < cols - 1 and any(x >> (width - 1) for x in layer))
            )
            return None if touches else -1
        layer = new_layer
        if k % 2 == 0:
            reached = sum(x.bit_count() for x in layer)
            if reached - reached_prev < growth_floor:
                return None
            reached_prev = reached
    return None


def solve_maze(data):
    idx = data.find(10)
    if idx < 0:
        rows = 1
        cols = len(data)
    else:
        cols = idx
        rows = (len(data) + 1) // (cols + 1)
    stride = cols + 1
    s = data.find(83)
    e = data.find(69)
    cells = rows * cols
    if cells < 2000:
        return solve_cell(data, stride, s, e)
    walls = data.count(35)
    if walls == 0:
        sr, sc = divmod(s, stride)
        er, ec = divmod(e, stride)
        return abs(er - sr) + abs(ec - sc)
    # Perfect/dense mazes (wall share over ~44%) and tall thin grids are
    # corridor searches: the cell BFS wins there outright.
    if walls * 25 > 11 * cells or rows > 6 * cols:
        return solve_cell(data, stride, s, e)
    max_k = 24 if cells >= 50000 else 12
    ans = solve_dp(data, rows, cols, stride, s, e, max_k, cells - walls)
    if ans is not None:
        return ans
    ans = solve_bitset(data, stride, s, e)
    if ans is not None:
        return ans
    return solve_cell(data, stride, s, e)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    answers = [str(solve_maze(maze)) for maze in data.rstrip(b"\n").split(b"\n\n")]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as f:
        f.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
