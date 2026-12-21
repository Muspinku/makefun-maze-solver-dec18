"""Fastest maze shortest-path solver (optimized variant).

Hybrid exact BFS, chosen per maze from cheap C-speed statistics:
- shortcuts: adjacency, clear straight line, single row/column, no walls;
- budgeted bidirectional cell BFS before the bitset route, biased toward
  expanding the E side (a trapped exit is the case bitset-from-S handles
  worst): catches a trapped end / close S-E within a small claimed-cell
  budget, else hands over to bitset (budget scales with maze size, so
  overhead stays ~1-10% of the bitset run it protects);
- bitset BFS (one Python int, one bit per cell, level dilation in C) when
  a cost model says it beats cell BFS: per-level cost ~ cells, cell cost
  ~ open cells, so bitset wins while Manhattan distance is below roughly
  1550 * open-fraction (and walls are not dominant). Level cap is the
  same cost model (~1700 * open-fraction levels): past that, cell BFS
  would have been cheaper, so abort and switch. Corridor guard aborts
  early when the frontier stays tiny on a large maze;
- bidirectional cell BFS expanding the smaller frontier over a padded
  bytearray (newline sentinel + wall pad rows, visited marked in place),
  switching to plain unidirectional BFS when both frontiers stay tiny
  (perfect / serpentine corridors), restarting on a fresh padded copy
  (C memcpy) instead of tracking claimed cells.
"""
import os

# '#','\n' -> '0' ; '.','S','E' -> '1'  (for int(..., 2) bitset packing)
_TAB01 = bytes.maketrans(b'#\n.SE', b'00111')


def _padded(chunk, stride):
    pad = b'#' * stride
    body = chunk if chunk.endswith(b'\n') else chunk + b'\n'
    return bytearray(pad + body + pad)


def _cell(chunk, stride, s, e, budget=0):
    """Bidirectional BFS (smaller frontier first) with corridor switch.

    budget > 0: return None once claimed cells exceed budget (caller
    falls back to another engine). budget == 0: run to completion.
    """
    g = _padded(chunk, stride)
    gs = s + stride
    ge = e + stride
    g[gs] = 1
    g[ge] = 2
    fa = [gs]
    fb = [ge]
    da = 0
    db = 0
    claimed = 2
    next_check = 512
    decided = False
    while fa and fb:
        if len(fa) <= len(fb) and not (budget and len(fa) * 2 > len(fb)):
            da += 1
            tot = da + db
            nxt = []
            app = nxt.append
            for p in fa:
                n = p - 1
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                elif c == 2:
                    return tot
                n = p + 1
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                elif c == 2:
                    return tot
                n = p - stride
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                elif c == 2:
                    return tot
                n = p + stride
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                elif c == 2:
                    return tot
            fa = nxt
            claimed += len(fa)
        else:
            db += 1
            tot = da + db
            nxt = []
            app = nxt.append
            for p in fb:
                n = p - 1
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                elif c == 1:
                    return tot
                n = p + 1
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                elif c == 1:
                    return tot
                n = p - stride
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                elif c == 1:
                    return tot
                n = p + stride
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                elif c == 1:
                    return tot
            fb = nxt
            claimed += len(fb)
        if budget and claimed > budget:
            return None
        if fa and fb and not decided and claimed >= next_check:
            if len(fa) <= 24 and len(fb) <= 24 and (
                    claimed >= 8192 or da + db >= 512
                    or (len(fa) <= 8 and len(fb) <= 8 and da + db >= 256)):
                if budget:
                    return None
                # Both sides are corridor-like: restart one-way on a fresh
                # padded copy, whose in-place marking needs no meet check.
                g = _padded(chunk, stride)
                g[gs] = 35
                g[ge] = 46
                frontier = [gs]
                dist = 0
                while frontier:
                    dist += 1
                    nxt = []
                    app = nxt.append
                    for p in frontier:
                        n = p - 1
                        if g[n] == 46:
                            if n == ge:
                                return dist
                            g[n] = 35
                            app(n)
                        n = p + 1
                        if g[n] == 46:
                            if n == ge:
                                return dist
                            g[n] = 35
                            app(n)
                        n = p - stride
                        if g[n] == 46:
                            if n == ge:
                                return dist
                            g[n] = 35
                            app(n)
                        n = p + stride
                        if g[n] == 46:
                            if n == ge:
                                return dist
                            g[n] = 35
                            app(n)
                    frontier = nxt
                return -1
            if claimed >= 8192:
                decided = True
            else:
                while next_check <= claimed:
                    next_check *= 2
    return -1


def _bitset(chunk, stride, s, e, manh, cells, level_cap):
    """Level-by-level bitset BFS from S. None means abort to cell BFS.

    No pad rows needed: newline bits are 0 in the open mask, so horizontal
    shifts wrap into a newline (blocked), and vertical shifts off the top
    or bottom fall outside the mask.
    """
    body = chunk if chunk.endswith(b'\n') else chunk + b'\n'
    bits = body.translate(_TAB01)
    total = len(bits)
    open_mask = int(bits, 2)
    start = 1 << (total - 1 - s)
    target = 1 << (total - 1 - e)
    unvisited = open_mask ^ start
    frontier = start
    dist = 0
    guard = cells > 20000
    while frontier:
        dist += 1
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << stride) | (frontier >> stride)) & unvisited
        if frontier & target:
            return dist
        if not frontier:
            return -1
        unvisited ^= frontier
        if dist > level_cap:
            return None
        # Corridor guard, early only: a frontier still tiny after 64+ levels
        # means a winding corridor where cell BFS is far cheaper. (Late in
        # the search the frontier legitimately shrinks near the target.)
        if guard and dist in (64, 128, 192) and frontier.bit_count() < 16:
            return None
    return -1


def solve_maze(chunk):
    w = chunk.find(10)
    s = chunk.find(83)
    e = chunk.find(69)
    if w < 0:  # single row
        lo, hi = (s, e) if s < e else (e, s)
        return hi - lo if chunk.find(35, lo, hi) < 0 else -1
    stride = w + 1
    rows = (len(chunk) + 1) // stride
    cells = rows * w
    sr, sc = divmod(s, stride)
    er, ec = divmod(e, stride)
    manh = abs(sr - er) + abs(sc - ec)
    if manh == 1:
        return 1
    if w == 1:  # single column
        lo, hi = (s, e) if s < e else (e, s)
        return manh if chunk.find(35, lo, hi) < 0 else -1
    if sr == er:
        lo, hi = (s, e) if s < e else (e, s)
        if chunk.find(35, lo, hi) < 0:
            return manh
    elif sc == ec:
        lo, hi = (s, e) if s < e else (e, s)
        if chunk[lo:hi:stride].find(35) < 0:
            return manh
    # Wall share from three sampled blocks (exact count is slow when walls
    # are many; a mis-estimate only picks the other exact engine).
    # count() with start/end avoids copying the sample blocks.
    if cells <= 16384:
        walls = chunk.count(35)
        denom = len(chunk)
    else:
        mid = len(chunk) // 2
        walls = (chunk.count(35, 0, 4096)
                 + chunk.count(35, mid - 2048, mid + 2048)
                 + chunk.count(35, len(chunk) - 4096, len(chunk)))
        denom = 12288
    if walls == 0 and chunk.find(35) < 0:
        return manh
    # Cost model: bitset ~ setup + dist * cells (C big-int ops);
    # cell BFS ~ open cells (Python loop). Bitset wins while manh is
    # below ~1550 * open-fraction, provided walls are not dominant
    # (perfect-maze-like, where the path winds far beyond manh).
    # walls/denom counts newlines in denom, so open-fraction is slightly
    # overestimated; the constants absorb that.
    if cells >= 200 and walls * 100 <= denom * 42 \
            and manh * denom <= 1550 * (denom - walls):
        # Budgeted bidirectional pre-check: catches trapped ends and
        # close S/E that bitset would waste a full scan on. Budget
        # scales with size so its worst-case waste stays small next
        # to the bitset run (and tiny mazes skip it: bitset is cheap).
        budget = cells // 24
        if budget > 4096:
            budget = 4096
        if budget >= 64:
            ans = _cell(chunk, stride, s, e, budget)
            if ans is not None:
                return ans
        level_cap = 1700 * (denom - walls) // denom
        if level_cap < manh + 256:
            level_cap = manh + 256
        ans = _bitset(chunk, stride, s, e, manh, cells, level_cap)
        if ans is not None:
            return ans
    return _cell(chunk, stride, s, e)


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), 'rb') as f:
        data = f.read()
    answers = [str(solve_maze(chunk)) for chunk in data.split(b'\n\n') if chunk]
    out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
    with open(os.path.join(out_dir, out_name), 'wb') as f:
        f.write(('\n'.join(answers) + '\n').encode())


if __name__ == '__main__':
    main()
