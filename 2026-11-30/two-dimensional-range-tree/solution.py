#!/usr/bin/env python3
"""二維區間樹 2D Range Tree（靜態點集的矩形和 / 計數 / 列舉）。

主樹按 x 排序建立（迭代式線段樹），每個節點再存一棵依 y 排序的「副樹」：
節點內的 y 值陣列、依 y 排序的點，以及對應的權值前綴和。
查詢矩形 [x1,x2] × [y1,y2] 時：
  1. 把 x 範圍拆成 O(log n) 個主樹節點（彼此不重疊）；
  2. 在每個節點的 y 陣列上二分，得到 O(log n) 的 y 範圍；
  3. 前綴和做 sum、二分距離做 count、走訪該段做 report。

stdin 格式：
  n
  x y w     （共 n 行；x,y,w 為整數，w 為權值，點編號為 0..n-1）
  q
  op x1 y1 x2 y2   （共 q 行；op ∈ {Q, C, R}）

  Q：輸出矩形內權值和
  C：輸出矩形內點數
  R：輸出「k id1 id2 ...」，id 依 (x, y, id) 排序；k=0 時只印 0

x1>x2 或 y1>y2 會先交換。stdin 空白時執行內建隨機對拍（直接 O(n) 暴力掃描），
輸出 all tests passed。
"""

import bisect
import re
import sys

MAX_N = 2000
MAX_Q = 2000
LIMIT = 1 << 30
INT_RE = re.compile(r"^[+-]?[0-9]+$")


class LCG:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


class RangeTree2D:
    def __init__(self, points):
        # points: [(x, y, w, id), ...]
        self.n = len(points)
        self.pts = sorted(points, key=lambda p: (p[0], p[1], p[3]))
        self.xs = [p[0] for p in self.pts]
        self.size = 1
        while self.size < self.n:
            self.size <<= 1
        total = 2 * self.size
        self.buckets = [[] for _ in range(total)]
        for i, p in enumerate(self.pts):
            self.buckets[self.size + i] = [p]
        for node in range(self.size - 1, 0, -1):
            self.buckets[node] = sorted(
                self.buckets[node << 1] + self.buckets[node << 1 | 1],
                key=lambda p: (p[1], p[0], p[3]),
            )
        self.ys = []
        self.pref = []
        for node in range(total):
            arr = self.buckets[node]
            self.ys.append([p[1] for p in arr])
            pref = [0]
            for p in arr:
                pref.append(pref[-1] + p[2])
            self.pref.append(pref)
        self.x_by_id = [0] * self.n
        self.y_by_id = [0] * self.n
        for x, y, _, i in points:
            self.x_by_id[i] = x
            self.y_by_id[i] = y

    def _nodes(self, l, r):
        l += self.size
        r += self.size
        while l < r:
            if l & 1:
                yield l
                l += 1
            if r & 1:
                r -= 1
                yield r
            l >>= 1
            r >>= 1

    def query(self, x1, y1, x2, y2, want_report=False):
        if x1 > x2:
            x1, x2 = x2, x1
        if y1 > y2:
            y1, y2 = y2, y1
        l = bisect.bisect_left(self.xs, x1)
        r = bisect.bisect_right(self.xs, x2)
        if l >= r:
            return (0, 0, []) if want_report else (0, 0)
        total = 0
        cnt = 0
        ids = []
        for node in self._nodes(l, r):
            ys = self.ys[node]
            lo = bisect.bisect_left(ys, y1)
            hi = bisect.bisect_right(ys, y2)
            cnt += hi - lo
            total += self.pref[node][hi] - self.pref[node][lo]
            if want_report:
                ids.extend(p[3] for p in self.buckets[node][lo:hi])
        if want_report:
            ids.sort(key=lambda i: (self.x_by_id[i], self.y_by_id[i], i))
            return total, cnt, ids
        return total, cnt


def parse_int(tok):
    if tok is None or not INT_RE.match(tok):
        return None
    v = int(tok)
    if v > LIMIT:
        return LIMIT
    if v < -LIMIT:
        return -LIMIT
    return v


def run_io(text):
    toks = text.split()
    pos = 0

    def take():
        nonlocal pos
        if pos >= len(toks):
            return None
        v = toks[pos]
        pos += 1
        return v

    nraw = parse_int(take())
    if nraw is None:
        return ""
    n = max(0, min(nraw, MAX_N))
    points = []
    ok = True
    for i in range(n):
        x = parse_int(take())
        y = parse_int(take())
        w = parse_int(take())
        if x is None or y is None or w is None:
            ok = False
            break
        points.append((x, y, w, i))
    if not ok:
        return ""
    qraw = parse_int(take())
    if qraw is None:
        return ""
    q = max(0, min(qraw, MAX_Q))
    tree = RangeTree2D(points)
    out = []
    for _ in range(q):
        op = take()
        if op is None or op not in ("Q", "C", "R"):
            break
        vals = [parse_int(take()) for _ in range(4)]
        if any(v is None for v in vals):
            break
        x1, y1, x2, y2 = vals
        if op == "R":
            _, _, ids = tree.query(x1, y1, x2, y2, True)
            out.append(" ".join([str(len(ids))] + [str(i) for i in ids]))
        else:
            total, cnt = tree.query(x1, y1, x2, y2)
            out.append(str(total if op == "Q" else cnt))
    return "\n".join(out) + ("\n" if out else "")


def brute(points, x1, y1, x2, y2):
    if x1 > x2:
        x1, x2 = x2, x1
    if y1 > y2:
        y1, y2 = y2, y1
    hit = [p for p in points if x1 <= p[0] <= x2 and y1 <= p[1] <= y2]
    return (sum(p[2] for p in hit), len(hit),
            sorted((p[3] for p in hit), key=lambda i: (points[i][0], points[i][1], i)))


def run_tests():
    rnd = LCG(20261130)
    for trial in range(60):
        n = rnd.next() % 31
        points = []
        for i in range(n):
            x = rnd.next() % 21 - 10
            y = rnd.next() % 21 - 10
            w = rnd.next() % 21 - 10
            points.append((x, y, w, i))
        tree = RangeTree2D(points)
        for _ in range(60):
            x1 = rnd.next() % 27 - 13
            y1 = rnd.next() % 27 - 13
            x2 = rnd.next() % 27 - 13
            y2 = rnd.next() % 27 - 13
            got = tree.query(x1, y1, x2, y2, True)
            want = brute(points, x1, y1, x2, y2)
            assert got == want, (trial, x1, y1, x2, y2, got, want)
            assert tree.query(x1, y1, x2, y2) == want[:2]

    # 固定情形：重複座標、負權、反轉邊界，全部用暴力即時算期望值
    fixed = [(0, 0, 1, 0), (0, 0, -2, 1), (1, 1, 5, 2), (-3, 4, 7, 3), (1, 1, 3, 4)]
    tree = RangeTree2D(fixed)
    for args in [(1, 1, 1, 1), (-10, -10, 10, 10), (5, 5, -5, -5), (0, 0, 1, 4), (2, 2, 2, 2)]:
        assert tree.query(*args, True) == brute(fixed, *args)

    assert parse_int("+7") == 7
    assert parse_int("a") is None


def main():
    data = sys.stdin.read()
    if data.strip():
        sys.stdout.buffer.write(run_io(data).encode("latin-1"))
    else:
        run_tests()
        sys.stdout.buffer.write(b"all tests passed\n")


if __name__ == "__main__":
    main()
