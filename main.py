"""Fastest maze shortest-path solver.

Hybrid exact BFS, chosen per maze from cheap C-speed statistics:
- shortcuts: adjacency, no walls, clear straight line, single row/column;
- bitset BFS (one Python int, one bit per cell, level dilation in C) for
  open / low-wall mazes whose Manhattan distance is modest, guarded by an
  abort that falls back to cell BFS on winding corridors;
- bidirectional cell BFS expanding the smaller frontier over a padded
  bytearray (newline sentinel + wall pad rows, visited marked in place),
  switching to plain unidirectional BFS when both frontiers stay tiny
  (perfect / serpentine corridors, where one-way marking is cheaper).
A short probe from E first catches a trapped exit before the bitset route.
"""
import os

# '#','\n' -> '0' ; '.','S','E' -> '1'  (for int(..., 2) bitset packing)
_TAB01 = bytes.maketrans(b'#\n.SE', b'00111')


def _padded(chunk, stride):
    pad = b'#' * stride
    body = chunk if chunk.endswith(b'\n') else chunk + b'\n'
    return bytearray(pad + body + pad)


def _probe_ends(chunk, stride, s, e):
    """Expand from each end for at most ~1024 claimed cells.

    Returns the answer if an end's region is exhausted (-1) or E's
    expansion reaches S, else None (neither end is trapped tiny).
    """
    g = _padded(chunk, stride)
    gs = s + stride
    ge = e + stride
    g[gs] = 1
    g[ge] = 2
    frontier = [ge]
    claimed = 1
    level = 0
    while frontier and claimed < 1024:
        level += 1
        nxt = []
        app = nxt.append
        for p in frontier:
            n = p - 1
            c = g[n]
            if c == 46:
                g[n] = 2
                app(n)
            elif c == 1:
                return level
            n = p + 1
            c = g[n]
            if c == 46:
                g[n] = 2
                app(n)
            elif c == 1:
                return level
            n = p - stride
            c = g[n]
            if c == 46:
                g[n] = 2
                app(n)
            elif c == 1:
                return level
            n = p + stride
            c = g[n]
            if c == 46:
                g[n] = 2
                app(n)
            elif c == 1:
                return level
        frontier = nxt
        claimed += len(frontier)
    if not frontier:
        return -1
    frontier = [gs]
    claimed = 1
    while frontier and claimed < 1024:
        nxt = []
        app = nxt.append
        for p in frontier:
            n = p - 1
            c = g[n]
            if c == 46:
                g[n] = 1
                app(n)
            elif c == 2:
                return None
            n = p + 1
            c = g[n]
            if c == 46:
                g[n] = 1
                app(n)
            elif c == 2:
                return None
            n = p - stride
            c = g[n]
            if c == 46:
                g[n] = 1
                app(n)
            elif c == 2:
                return None
            n = p + stride
            c = g[n]
            if c == 46:
                g[n] = 1
                app(n)
            elif c == 2:
                return None
        frontier = nxt
        claimed += len(frontier)
    if not frontier:
        return -1
    return None


def _bitset(chunk, stride, s, e, manh, cells):
    """Level-by-level bitset BFS from S. None means abort to cell BFS."""
    body = chunk if chunk.endswith(b'\n') else chunk + b'\n'
    zeros = b'0' * stride
    bits = zeros + body.translate(_TAB01) + zeros
    total = len(bits)
    open_mask = int(bits, 2)
    start = 1 << (total - 1 - stride - s)
    target = 1 << (total - 1 - stride - e)
    unvisited = open_mask ^ start
    frontier = start
    dist = 0
    level_cap = manh * 2 + 256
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
        if cells > 20000 and dist in (64, 128, 192) and frontier.bit_count() < 16:
            return None
    return -1


def _cell(chunk, stride, s, e):
    """Bidirectional BFS (smaller frontier first) with corridor switch."""
    g = _padded(chunk, stride)
    gs = s + stride
    ge = e + stride
    g[gs] = 1
    g[ge] = 2
    fa = [gs]
    fb = [ge]
    da = 0
    db = 0
    claimed_a = [gs]
    claimed_b = [ge]
    ca = 1
    cb = 1
    next_check = 512
    decided = False
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            tot = da + db
            nxt = []
            app = nxt.append
            capp = claimed_a.append if not decided else None
            for p in fa:
                n = p - 1
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                    if capp:
                        capp(n)
                elif c == 2:
                    return tot
                n = p + 1
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                    if capp:
                        capp(n)
                elif c == 2:
                    return tot
                n = p - stride
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                    if capp:
                        capp(n)
                elif c == 2:
                    return tot
                n = p + stride
                c = g[n]
                if c == 46:
                    g[n] = 1
                    app(n)
                    if capp:
                        capp(n)
                elif c == 2:
                    return tot
            fa = nxt
            ca += len(fa)
        else:
            db += 1
            tot = da + db
            nxt = []
            app = nxt.append
            capp = claimed_b.append if not decided else None
            for p in fb:
                n = p - 1
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                    if capp:
                        capp(n)
                elif c == 1:
                    return tot
                n = p + 1
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                    if capp:
                        capp(n)
                elif c == 1:
                    return tot
                n = p - stride
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                    if capp:
                        capp(n)
                elif c == 1:
                    return tot
                n = p + stride
                c = g[n]
                if c == 46:
                    g[n] = 2
                    app(n)
                    if capp:
                        capp(n)
                elif c == 1:
                    return tot
            fb = nxt
            cb += len(fb)
        if fa and fb and not decided and ca + cb >= next_check:
            if len(fa) <= 24 and len(fb) <= 24 and (
                    ca + cb >= 8192 or da + db >= 512
                    or (len(fa) <= 8 and len(fb) <= 8 and da + db >= 256)):
                # Both sides are corridor-like: restart one-way, whose
                # in-place marking needs no meet check per neighbour.
                for p in claimed_a:
                    g[p] = 46
                for p in claimed_b:
                    g[p] = 46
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
            if ca + cb >= 8192:
                decided = True
                claimed_a = claimed_b = None
            else:
                while next_check <= ca + cb:
                    next_check *= 2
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
    if chunk.find(35) < 0:
        return manh
    # Wall share from three sampled blocks (exact count is slow when walls
    # are many; a mis-estimate only picks the other exact engine).
    if cells <= 16384:
        sample = chunk
    else:
        mid = len(chunk) // 2
        sample = chunk[:4096] + chunk[mid - 2048:mid + 2048] + chunk[-4096:]
    walls = sample.count(35)
    denom = len(sample)
    # Bitset route for open-ish mazes; cell route otherwise.
    if cells >= 300 and walls * 10 <= denom * 3:
        if walls * 100 <= denom * 3:
            manh_cap = 1200
        elif walls * 100 <= denom * 15:
            manh_cap = 950
        else:
            manh_cap = 850
        if manh <= manh_cap:
            probed = _probe_ends(chunk, stride, s, e)
            if probed is not None:
                return probed
            ans = _bitset(chunk, stride, s, e, manh, cells)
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
