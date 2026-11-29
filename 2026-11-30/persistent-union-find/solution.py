#!/usr/bin/env python3
"""完全持久化並查集 Full Persistent Union-Find。

普通並查集只有「現在」；本題每一次 union 都產生一個新版本，舊版本仍可查詢。
做法是把 parent[] / size[] 這兩個陣列放進持久化線段樹（單點修改、路徑複製），
每個版本只新增 O(log n) 個節點。find 不做路徑壓縮（會破壞舊版本），
改靠 union-by-size 保證樹高 O(log n)，因此單次 find 為 O(log² n)。

stdin 格式：
  n
  q
  op ...
版本編號從 0 開始（初始版本）；U 成功後輸出新版本編號。

  U a b      在當前最新版本合併 a、b，輸出新版本編號（a/b 越界輸出 -1）
  F a t      查詢版本 t 中 a 的代表元
  C a b t    查詢版本 t 中 a、b 是否連通（1/0）
  Z a t      查詢版本 t 中 a 所在集合的大小
  S t        查詢版本 t 的連通分量數

任何查詢的 a/b/t 越界都輸出 -1。stdin 空白時執行內建隨機對拍，
直接與「每版本複製一份陣列」的暴力版比較，輸出 all tests passed。
"""

import re
import sys

MAX_Q = 2000
INT_RE = re.compile(r"^[+-]?[0-9]+$")
LIMIT = 1 << 30


class LCG:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


class PersistentUF:
    def __init__(self, n):
        self.n = n
        self.lc = [0]
        self.rc = [0]
        self.par = [0]
        self.sz = [0]
        self.version_root = []
        self.comp = []
        if n > 0:
            self.version_root.append(self._build(0, n - 1))
        else:
            self.version_root.append(0)
        self.comp.append(n)

    def _new_node(self, src=0):
        self.lc.append(self.lc[src] if src else 0)
        self.rc.append(self.rc[src] if src else 0)
        self.par.append(self.par[src] if src else 0)
        self.sz.append(self.sz[src] if src else 0)
        return len(self.lc) - 1

    def _build(self, l, r):
        node = self._new_node()
        if l == r:
            self.par[node] = l
            self.sz[node] = 1
        else:
            m = (l + r) // 2
            self.lc[node] = self._build(l, m)
            self.rc[node] = self._build(m + 1, r)
        return node

    def _update(self, prev, l, r, pos, new_par, new_sz):
        node = self._new_node(prev)
        if l == r:
            self.par[node] = new_par
            self.sz[node] = new_sz
        else:
            m = (l + r) // 2
            if pos <= m:
                self.lc[node] = self._update(self.lc[prev], l, m, pos, new_par, new_sz)
                self.rc[node] = self.rc[prev]
            else:
                self.lc[node] = self.lc[prev]
                self.rc[node] = self._update(self.rc[prev], m + 1, r, pos, new_par, new_sz)
        return node

    def _get(self, node, l, r, pos):
        if node == 0:
            return None
        if l == r:
            return (self.par[node], self.sz[node])
        m = (l + r) // 2
        if pos <= m:
            return self._get(self.lc[node], l, m, pos)
        return self._get(self.rc[node], m + 1, r, pos)

    def get(self, t, x):
        if t < 0 or t >= len(self.version_root) or x < 0 or x >= self.n:
            return None
        return self._get(self.version_root[t], 0, self.n - 1, x)

    def find(self, t, x):
        if t < 0 or t >= len(self.version_root) or x < 0 or x >= self.n:
            return -1
        cur = x
        steps = 0
        while True:
            v = self.get(t, cur)
            if v is None:
                return -1
            p = v[0]
            if p == cur:
                return cur
            cur = p
            steps += 1
            if steps > self.n + 2:
                return -1

    def union(self, a, b):
        if a < 0 or a >= self.n or b < 0 or b >= self.n:
            return -1
        t = len(self.version_root) - 1
        ra = self.find(t, a)
        rb = self.find(t, b)
        new_root = self.version_root[t]
        new_comp = self.comp[t]
        if ra != rb:
            _, sa = self.get(t, ra)
            _, sb = self.get(t, rb)
            if sa < sb:
                ra, rb = rb, ra
                sa, sb = sb, sa
            new_root = self._update(new_root, 0, self.n - 1, ra, rb, sa + sb)
            new_root = self._update(new_root, 0, self.n - 1, rb, rb, sa + sb)
            new_comp -= 1
        self.version_root.append(new_root)
        self.comp.append(new_comp)
        return len(self.version_root) - 1

    def connected(self, a, b, t):
        ra = self.find(t, a)
        rb = self.find(t, b)
        if ra < 0 or rb < 0:
            return -1
        return 1 if ra == rb else 0

    def size(self, a, t):
        ra = self.find(t, a)
        if ra < 0:
            return -1
        return self.get(t, ra)[1]

    def components(self, t):
        if t < 0 or t >= len(self.comp):
            return -1
        return self.comp[t]

    def version_count(self):
        return len(self.version_root)


class BruteUF:
    """暴力參考：每個版本直接複製整份 parent / size 陣列。"""

    def __init__(self, n):
        self.n = n
        self.par = [list(range(n))]
        self.sz = [[1] * n]
        self.comp = [n]

    @staticmethod
    def _find(par, x):
        while par[x] != x:
            x = par[x]
        return x

    def union(self, a, b):
        if a < 0 or a >= self.n or b < 0 or b >= self.n:
            return -1
        t = len(self.par) - 1
        par = self.par[t][:]
        sz = self.sz[t][:]
        ra = self._find(par, a)
        rb = self._find(par, b)
        comp = self.comp[t]
        if ra != rb:
            if sz[ra] < sz[rb]:
                ra, rb = rb, ra
            par[ra] = rb
            sz[rb] += sz[ra]
            comp -= 1
        self.par.append(par)
        self.sz.append(sz)
        self.comp.append(comp)
        return len(self.par) - 1

    def find(self, t, a):
        if t < 0 or t >= len(self.par) or a < 0 or a >= self.n:
            return -1
        return self._find(self.par[t], a)

    def connected(self, a, b, t):
        if t < 0 or t >= len(self.par):
            return -1
        ra = self.find(t, a)
        rb = self.find(t, b)
        if ra < 0 or rb < 0:
            return -1
        return 1 if ra == rb else 0

    def size(self, a, t):
        ra = self.find(t, a)
        return -1 if ra < 0 else self.sz[t][ra]

    def components(self, t):
        return self.comp[t] if 0 <= t < len(self.comp) else -1


def parse_int(tok):
    if tok is None or not INT_RE.match(tok):
        return None
    v = int(tok)
    return v if -LIMIT <= v <= LIMIT else (LIMIT if v > 0 else -LIMIT)


def run_io(text):
    toks = text.split()
    i = 0

    def take():
        nonlocal i
        if i >= len(toks):
            return None
        v = toks[i]
        i += 1
        return v

    nraw = parse_int(take())
    if nraw is None:
        return ""
    n = max(0, min(nraw, MAX_Q))
    qraw = parse_int(take())
    if qraw is None:
        return ""
    q = max(0, min(qraw, MAX_Q))
    uf = PersistentUF(n)
    out = []
    for _ in range(q):
        op = take()
        if op is None:
            break
        if op == "U":
            a = parse_int(take())
            b = parse_int(take())
            if a is None or b is None:
                break
            out.append(str(uf.union(a, b)))
        elif op == "F":
            a = parse_int(take())
            t = parse_int(take())
            if a is None or t is None:
                break
            out.append(str(uf.find(t, a)))
        elif op == "C":
            a = parse_int(take())
            b = parse_int(take())
            t = parse_int(take())
            if a is None or b is None or t is None:
                break
            out.append(str(uf.connected(a, b, t)))
        elif op == "Z":
            a = parse_int(take())
            t = parse_int(take())
            if a is None or t is None:
                break
            out.append(str(uf.size(a, t)))
        elif op == "S":
            t = parse_int(take())
            if t is None:
                break
            out.append(str(uf.components(t)))
        else:
            break
    return "\n".join(out) + ("\n" if out else "")


def run_tests():
    for n in (0, 1, 2, 7, 25):
        uf = PersistentUF(n)
        bf = BruteUF(n)
        rnd = LCG(20261130 + n)

        def check_all(a=0, t=0):
            assert uf.version_count() == len(bf.par)
            assert uf.components(t) == bf.components(t)
            for x in range(n):
                assert uf.find(t, x) == bf.find(t, x)
                assert uf.size(x, t) == bf.size(x, t)
            for x in range(n):
                for y in range(n):
                    assert uf.connected(x, y, t) == bf.connected(x, y, t)

        check_all()
        ops = "UFCZS"
        for step in range(200):
            op = ops[rnd.next() % len(ops)]
            a = rnd.next() % (n + 3) - 1 if n else (rnd.next() % 3 - 1)
            b = rnd.next() % (n + 3) - 1 if n else (rnd.next() % 3 - 1)
            t = rnd.next() % (uf.version_count() + 2) - 1
            if op == "U":
                assert uf.union(a, b) == bf.union(a, b)
            elif op == "F":
                assert uf.find(t, a) == bf.find(t, a)
            elif op == "C":
                assert uf.connected(a, b, t) == bf.connected(a, b, t)
            elif op == "Z":
                assert uf.size(a, t) == bf.size(a, t)
            else:
                assert uf.components(t) == bf.components(t)
            # 每 20 步完整回掃所有版本、所有點對
            if step % 20 == 0:
                for vt in range(uf.version_count()):
                    check_all(a, vt)

        # 越界查詢必須一致
        assert uf.find(-1, 0) == bf.find(-1, 0)
        assert uf.find(uf.version_count(), 0) == bf.find(len(bf.par), 0)
        assert uf.connected(-1, -1, -1) == bf.connected(-1, -1, -1)
        assert uf.components(-1) == bf.components(-1)

    assert parse_int("+12") == 12
    assert parse_int("abc") is None


def main():
    data = sys.stdin.read()
    if data.strip():
        sys.stdout.buffer.write(run_io(data).encode("latin-1"))
    else:
        run_tests()
        sys.stdout.buffer.write(b"all tests passed\n")


if __name__ == "__main__":
    main()
