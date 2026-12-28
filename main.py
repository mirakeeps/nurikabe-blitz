"""Exact Nurikabe solver.

Bitboard constraint propagation plus depth-first search. Cells live in a
Python int bitmask with one guard column, so neighbour expansion is four
shifts and a mask. Islands, orphan white components and black components
are tracked explicitly with an owner array; propagation applies the
standard Nurikabe deductions (2x2 blocks, islands touching, full islands,
single-exit components, island reachability within the cells an island
still needs, and black-wall reachability) until it stalls, then search
guesses a frontier cell of the most constrained island, white first.
A node budget restarts the search with a different island ordering if
the first ordering thrashes, so one unlucky guess order cannot run away.
"""

import os
import sys

sys.setrecursionlimit(10000)


class Fail(Exception):
    pass


class Budget(Exception):
    pass


class Solver:
    def __init__(self, rows, cols, clues, mode, look=False):
        self.R = rows
        self.C = cols
        self.Wd = cols + 1  # guard column keeps shifts from wrapping rows
        self.mode = mode
        self.look = look
        rowmask = (1 << cols) - 1
        self.ALL = 0
        for r in range(rows):
            self.ALL |= rowmask << (r * self.Wd)
        self.neigh = [()] * (rows * self.Wd)
        for r in range(rows):
            base = r * self.Wd
            for c in range(cols):
                p = base + c
                ns = []
                if r:
                    ns.append(p - self.Wd)
                if r + 1 < rows:
                    ns.append(p + self.Wd)
                if c:
                    ns.append(p - 1)
                if c + 1 < cols:
                    ns.append(p + 1)
                self.neigh[p] = ns
        self.sizes = [v for (_, _, v) in clues]
        self.islands0 = [1 << (r * self.Wd + c) for (r, c, v) in clues]
        self.total_white = sum(self.sizes)
        self.total_black = rows * cols - self.total_white
        self.max_clue = max(self.sizes)
        self.tl_mask = 0
        if cols > 1:
            tlrow = (1 << (cols - 1)) - 1
            for r in range(rows - 1):
                self.tl_mask |= tlrow << (r * self.Wd)
        self.nodes = 0
        self.node_cap = 0
        self.last_spare = {}
        self.last_frontier = {}

    def new_state(self):
        owner = [-1] * (self.R * self.Wd)
        for i, m in enumerate(self.islands0):
            owner[m.bit_length() - 1] = i
        return {'isl': list(self.islands0), 'isz': [1] * len(self.islands0),
                'orph': {}, 'osz': {}, 'blkc': {}, 'bsz': {},
                'owner': owner, 'B': 0, 'W': sum(self.islands0),
                'CW': sum(self.islands0), 'nb': 0, 'nw': len(self.islands0),
                'nid': 0, 'touched': []}

    def copy(self, s):
        return {'isl': list(s['isl']), 'isz': list(s['isz']),
                'orph': dict(s['orph']), 'osz': dict(s['osz']),
                'blkc': dict(s['blkc']), 'bsz': dict(s['bsz']),
                'owner': list(s['owner']), 'B': s['B'], 'W': s['W'],
                'CW': s['CW'], 'nb': s['nb'], 'nw': s['nw'],
                'nid': s['nid'], 'touched': []}

    # Owner codes: island index, 10000+orphan id, 20000+black component id.
    def paint_white(self, s, p):
        bit = 1 << p
        if s['W'] & bit:
            return
        if s['B'] & bit:
            raise Fail
        owner = s['owner']
        isl = -1
        orphs = []
        for q in self.neigh[p]:
            o = owner[q]
            if 0 <= o < 10000:
                if isl >= 0 and isl != o:
                    raise Fail
                isl = o
            elif 10000 <= o < 20000:
                oid = o - 10000
                if oid not in orphs:
                    orphs.append(oid)
        s['W'] |= bit
        s['nw'] += 1
        if isl >= 0:
            m = s['isl'][isl] | bit
            sz = s['isz'][isl] + 1
            for oid in orphs:
                om = s['orph'].pop(oid)
                sz += s['osz'].pop(oid)
                m |= om
                s['CW'] |= om
                while om:
                    lsb = om & -om
                    owner[lsb.bit_length() - 1] = isl
                    om ^= lsb
            if sz > self.sizes[isl]:
                raise Fail
            s['isl'][isl] = m
            s['touched'].append(m)
            s['isz'][isl] = sz
            s['CW'] |= bit
            owner[p] = isl
        elif orphs:
            oid = orphs[0]
            m = s['orph'][oid] | bit
            sz = s['osz'][oid] + 1
            for o2 in orphs[1:]:
                om = s['orph'].pop(o2)
                sz += s['osz'].pop(o2)
                m |= om
                while om:
                    lsb = om & -om
                    owner[lsb.bit_length() - 1] = 10000 + oid
                    om ^= lsb
            s['orph'][oid] = m
            s['touched'].append(m)
            s['osz'][oid] = sz
            owner[p] = 10000 + oid
        else:
            oid = s['nid']
            s['nid'] += 1
            s['orph'][oid] = bit
            s['touched'].append(bit)
            s['osz'][oid] = 1
            owner[p] = 10000 + oid

    def paint_black(self, s, p):
        bit = 1 << p
        if s['B'] & bit:
            return
        if s['W'] & bit:
            raise Fail
        owner = s['owner']
        bids = []
        for q in self.neigh[p]:
            o = owner[q]
            if o >= 20000:
                bid = o - 20000
                if bid not in bids:
                    bids.append(bid)
        s['B'] |= bit
        s['nb'] += 1
        if bids:
            bid = bids[0]
            m = s['blkc'][bid] | bit
            sz = s['bsz'][bid] + 1
            for b2 in bids[1:]:
                bm = s['blkc'].pop(b2)
                sz += s['bsz'].pop(b2)
                m |= bm
                while bm:
                    lsb = bm & -bm
                    owner[lsb.bit_length() - 1] = 20000 + bid
                    bm ^= lsb
            s['blkc'][bid] = m
            s['touched'].append(m)
            s['bsz'][bid] = sz
            owner[p] = 20000 + bid
        else:
            bid = s['nid']
            s['nid'] += 1
            s['blkc'][bid] = bit
            s['touched'].append(bit)
            s['bsz'][bid] = 1
            owner[p] = 20000 + bid
        B = s['B']
        Wd = self.Wd
        if B & (B >> 1) & (B >> Wd) & (B >> (Wd + 1)) & self.tl_mask:
            raise Fail

    def paint_mask(self, s, mask, white):
        while mask:
            lsb = mask & -mask
            p = lsb.bit_length() - 1
            if white:
                self.paint_white(s, p)
            else:
                self.paint_black(s, p)
            mask ^= lsb

    def paint_batch(self, s, mask, white):
        """Paint a mask; return the dirty region its effects can reach."""
        s['touched'] = []
        self.paint_mask(s, mask, white)
        u = mask
        for m in s['touched']:
            u |= m
        Wd = self.Wd
        return (((u << 1) | (u >> 1) | (u << Wd) | (u >> Wd)) & self.ALL) | u

    def propagate(self, s):
        ALL = self.ALL
        Wd = self.Wd
        sizes = self.sizes
        dirty = ALL
        while True:
            U = ALL & ~s['W'] & ~s['B']
            if not U:
                break
            if s['nb'] > self.total_black or s['nw'] > self.total_white:
                raise Fail
            if s['nb'] == self.total_black:
                self.paint_mask(s, U, True)
                continue
            if s['nw'] == self.total_white:
                self.paint_mask(s, U, False)
                continue
            changed = False
            # Three black cells of a 2x2 block make the fourth white.
            B = s['B']
            tl = self.tl_mask
            fw = ((B & (B >> 1) & (B >> Wd) & tl) << (Wd + 1)
                  | (B & (B >> 1) & (B >> (Wd + 1)) & tl) << Wd
                  | (B & (B >> Wd) & (B >> (Wd + 1)) & tl) << 1
                  | ((B >> 1) & (B >> Wd) & (B >> (Wd + 1)) & tl)) & U
            if fw:
                dirty |= self.paint_batch(s, fw, True)
                changed = True
                U = ALL & ~s['W'] & ~s['B']
                if not U:
                    break
            owner = s['owner']
            forced_b = 0
            forced_w = 0
            # Unknown cells next to white: beside two islands, beside a
            # full island, or merging components past the clue size.
            adj = (((s['W'] << 1) | (s['W'] >> 1)
                    | (s['W'] << Wd) | (s['W'] >> Wd)) & ALL) & U
            mm = adj & dirty
            while mm:
                lsb = mm & -mm
                p = lsb.bit_length() - 1
                mm ^= lsb
                isl = -1
                two = False
                osz = 0
                seen_o = []
                for q in self.neigh[p]:
                    o = owner[q]
                    if 0 <= o < 10000:
                        if isl >= 0 and isl != o:
                            two = True
                        isl = o
                    elif 10000 <= o < 20000:
                        oid = o - 10000
                        if oid not in seen_o:
                            seen_o.append(oid)
                            osz += s['osz'][oid]
                if two:
                    forced_b |= lsb
                elif isl >= 0:
                    if s['isz'][isl] + osz + 1 > sizes[isl]:
                        forced_b |= lsb
                elif osz + 1 > self.max_clue:
                    forced_b |= lsb
            # Single-exit components take their only way out.
            for i, m in enumerate(s['isl']):
                if not m & dirty:
                    continue
                if sizes[i] - s['isz'][i] <= 0:
                    continue
                fr = (((m << 1) | (m >> 1)
                       | (m << Wd) | (m >> Wd)) & ALL) & U
                if not fr:
                    raise Fail
                if fr & (fr - 1) == 0:
                    forced_w |= fr
            for m in s['orph'].values():
                if not m & dirty:
                    continue
                fr = (((m << 1) | (m >> 1)
                       | (m << Wd) | (m >> Wd)) & ALL) & U
                if not fr:
                    raise Fail
                if fr & (fr - 1) == 0:
                    forced_w |= fr
            if len(s['blkc']) > 1 or (s['blkc'] and s['nb'] < self.total_black):
                for bid, m in s['blkc'].items():
                    if not m & dirty:
                        continue
                    if s['bsz'][bid] >= self.total_black:
                        continue
                    fr = (((m << 1) | (m >> 1)
                           | (m << Wd) | (m >> Wd)) & ALL) & U
                    if not fr:
                        raise Fail
                    if fr & (fr - 1) == 0:
                        forced_b |= fr
            if forced_w & forced_b:
                raise Fail
            dirty_next = 0
            if forced_w:
                dirty_next |= self.paint_batch(s, forced_w & U, True)
                changed = True
            U2 = ALL & ~s['W'] & ~s['B']
            if forced_b & U2:
                dirty_next |= self.paint_batch(s, forced_b & U2, False)
                changed = True
            if changed:
                dirty = dirty_next
                continue
            rd = self.reach_pass(s)
            if rd:
                dirty = rd
                continue
            break
        U = ALL & ~s['W'] & ~s['B']
        if not U:
            if s['orph']:
                raise Fail
            for i in range(len(sizes)):
                if s['isz'][i] != sizes[i]:
                    raise Fail
            if self.total_black and len(s['blkc']) != 1:
                raise Fail
        return U

    def reach_pass(self, s):
        """Island and black-wall reachability deductions.

        An island that still needs k cells can only take cells within
        k steps over cells that are not black and touch no other island
        (orphan white cells count as steps, which only widens the set).
        If that reachable set has exactly k cells the island takes them
        all; a cell no island can reach is black. Symmetrically, a cell
        the black wall cannot reach is white, and if the wall can reach
        exactly the black cells still missing, they are all black.
        Returns the dirty region painted, or 0.
        """
        ALL = self.ALL
        Wd = self.Wd
        U = ALL & ~s['W'] & ~s['B']
        if not U:
            return 0
        adj_clue = (((s['CW'] << 1) | (s['CW'] >> 1)
                     | (s['CW'] << Wd) | (s['CW'] >> Wd)) & ALL) & U
        orphW = s['W'] ^ s['CW']
        traversable = (U & ~adj_clue) | orphW
        union_reached = 0
        forced_w = 0
        self.last_spare = {}
        self.last_frontier = {}
        any_unfinished = False
        for i, m in enumerate(s['isl']):
            need = self.sizes[i] - s['isz'][i]
            if need <= 0:
                continue
            any_unfinished = True
            fr = (((m << 1) | (m >> 1)
                   | (m << Wd) | (m >> Wd)) & ALL) & U
            self.last_frontier[i] = fr
            reached = fr
            frontier = fr
            for _ in range(need - 1):
                frontier = (((frontier << 1) | (frontier >> 1)
                             | (frontier << Wd) | (frontier >> Wd)) & ALL) \
                    & traversable & ~reached
                if not frontier:
                    break
                reached |= frontier
            rc = reached.bit_count()
            self.last_spare[i] = rc - need
            if rc < need:
                raise Fail
            if rc == need:
                forced_w |= reached & U
            union_reached |= reached
        forced_b = 0
        if any_unfinished:
            forced_b |= U & ~union_reached
        if s['B']:
            reached_b = s['B']
            frontier = s['B']
            while True:
                frontier = (((frontier << 1) | (frontier >> 1)
                             | (frontier << Wd) | (frontier >> Wd)) & ALL) \
                    & U & ~reached_b
                if not frontier:
                    break
                reached_b |= frontier
            forced_w |= U & ~reached_b
            rem_black = self.total_black - s['nb']
            rb = (reached_b & U).bit_count()
            if rb < rem_black:
                raise Fail
            if rb == rem_black:
                forced_b |= reached_b & U
        if forced_w & forced_b:
            raise Fail
        dirty = 0
        if forced_w & U:
            dirty |= self.paint_batch(s, forced_w & U, True)
        U2 = ALL & ~s['W'] & ~s['B']
        if forced_b & U2:
            dirty |= self.paint_batch(s, forced_b & U2, False)
        return dirty

    def choose(self, s, U):
        best = None
        for i in range(len(self.sizes)):
            need = self.sizes[i] - s['isz'][i]
            if need <= 0:
                continue
            fr = self.last_frontier.get(i)
            if fr is None:
                m = s['isl'][i]
                Wd = self.Wd
                fr = (((m << 1) | (m >> 1)
                       | (m << Wd) | (m >> Wd)) & self.ALL) & U
            fc = fr.bit_count()
            if fc < 2:
                continue
            spare = self.last_spare.get(i, 999)
            if self.mode == 'spare':
                key = (spare, i)
            else:
                key = (fc, spare, i)
            if best is None or key < best[0]:
                best = (key, fr)
        if best is None:
            return (U & -U).bit_length() - 1
        fr = best[1]
        return (fr & -fr).bit_length() - 1

    def lookahead(self, s, U):
        """Singleton consistency on frontier cells.

        Try each frontier cell white and black with full propagation;
        a colour that contradicts forces the other. Expensive per node,
        so it only runs in the rescue attempt, where it can cut a search
        tree that plain guessing is thrashing in.
        """
        ALL = self.ALL
        Wd = self.Wd
        while U:
            cand = 0
            for fr in self.last_frontier.values():
                cand |= fr
            for m in list(s['orph'].values()) + list(s['blkc'].values()):
                cand |= (((m << 1) | (m >> 1)
                          | (m << Wd) | (m >> Wd)) & ALL)
            cand &= U
            if not cand:
                cand = U
            forced_w = 0
            forced_b = 0
            mm = cand
            while mm:
                lsb = mm & -mm
                p = lsb.bit_length() - 1
                mm ^= lsb
                for white in (True, False):
                    s2 = self.copy(s)
                    self.nodes += 1
                    if self.node_cap and self.nodes > self.node_cap:
                        raise Budget
                    try:
                        if white:
                            self.paint_white(s2, p)
                        else:
                            self.paint_black(s2, p)
                        self.propagate(s2)
                    except Fail:
                        if white:
                            forced_b |= lsb
                        else:
                            forced_w |= lsb
                        break
            if forced_w & forced_b:
                raise Fail
            if not forced_w and not forced_b:
                break
            if forced_w:
                self.paint_mask(s, forced_w & U, True)
            U2 = ALL & ~s['W'] & ~s['B']
            if forced_b & U2:
                self.paint_mask(s, forced_b & U2, False)
            U = self.propagate(s)
        return U

    def solve(self, s=None):
        if s is None:
            s = self.new_state()
        self.nodes += 1
        if self.node_cap and self.nodes > self.node_cap:
            raise Budget
        U = self.propagate(s)
        if U and self.look:
            U = self.lookahead(s, U)
        if not U:
            return s
        p = self.choose(s, U)
        for white in (True, False):
            s2 = self.copy(s)
            try:
                if white:
                    self.paint_white(s2, p)
                else:
                    self.paint_black(s2, p)
                return self.solve(s2)
            except Fail:
                continue
        raise Fail


def solve_puzzle(rows, cols, clues):
    # Fast ordering first with a budget; then the steadier spare
    # ordering, then spare with lookahead, then spare without a budget.
    attempts = [('frontier', 800, False), ('spare', 2200, False),
                ('spare', 2200, True), ('spare', 0, False)]
    for mode, cap, look in attempts:
        sol = Solver(rows, cols, clues, mode, look)
        sol.node_cap = cap
        try:
            s = sol.solve()
            return sol, s
        except Budget:
            continue
    raise Fail


def main():
    argv = sys.argv[1:]
    out_path = None
    if argv:
        with open(argv[0], 'rb') as f:
            data = f.read()
    elif os.path.isdir('/input'):
        names = [n for n in os.listdir('/input') if n.endswith('.in')]
        if names:
            name = sorted(names)[0]
            with open(os.path.join('/input', name), 'rb') as f:
                data = f.read()
            out_path = os.path.join('/output', name[:-3] + '.out')
        else:
            data = sys.stdin.buffer.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    rows, cols = nums[0], nums[1]
    vals = nums[2:]
    clues = [(r, c, vals[r * cols + c])
             for r in range(rows) for c in range(cols)
             if vals[r * cols + c]]
    sol, s = solve_puzzle(rows, cols, clues)
    lines = []
    for r in range(rows):
        base = r * sol.Wd
        lines.append(''.join('#' if (s['B'] >> (base + c)) & 1 else '.'
                             for c in range(cols)))
    text = '\n'.join(lines) + '\n'
    if out_path:
        os.makedirs('/output', exist_ok=True)
        with open(out_path, 'w') as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
