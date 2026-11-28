#!/usr/bin/env python3
"""Delaunay 三角剖分（Bowyer–Watson 增量演算法，全程精確整數）。

對每個新點，找出外接圓嚴格包含它的既有三角形，刪除後把這些三角形的
邊界邊與新點連成新三角形。外接圓判定用 incircle 行列式（無浮點數），
直觀地說：若三角形為逆時針，det > 0 表示該點落在圓內。

內建測試以三套獨立方法互相對拍：
  1. O(n^4) 枚舉「外接圓內無其他點」的全部三角形（一般位置下即 Delaunay）；
  2. 凸包面積與所有三角形面積總和相等；
  3. 每條內部邊恰好被兩個三角形共用、每條凸包邊恰好一次。

若 stdin 有內容：讀 n 與 n 個整數座標點，輸出三角形數與各三角形端點
（1-based、字典序）。若 stdin 為空：執行內建對拍並輸出 all tests passed。
"""

import sys

MAX_N = 200
MAX_COORD = 1000000


def orient(a, b, c):
    """叉積：(b-a) × (c-a)，>0 表示 a,b,c 逆時針。"""
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def incircle(a, b, c, d):
    """a,b,c 需為逆時針；回傳 >0 表示 d 在外接圓內部。"""
    ax, ay = a[0] - d[0], a[1] - d[1]
    bx, by = b[0] - d[0], b[1] - d[1]
    cx, cy = c[0] - d[0], c[1] - d[1]
    return ((ax * ax + ay * ay) * (bx * cy - by * cx)
            - (bx * bx + by * by) * (ax * cy - ay * cx)
            + (cx * cx + cy * cy) * (ax * by - ay * bx))


def ccw(p, a, b, c):
    """回傳逆時針排列的三角形端點；共線回 None。"""
    if orient(p[a], p[b], p[c]) < 0:
        return (a, c, b)
    if orient(p[a], p[b], p[c]) == 0:
        return None
    return (a, b, c)


def all_collinear(pts):
    if len(pts) < 3:
        return True
    a, b = pts[0], pts[1]
    return all(orient(a, b, c) == 0 for c in pts[2:])


def delaunay(pts):
    """回傳排序後的三角形端點三元組（0-based）；重複點回 None。"""
    n = len(pts)
    if len(set(pts)) != n:
        return None
    if n < 3 or all_collinear(pts):
        return []
    m = max(max(abs(x), abs(y)) for x, y in pts)
    # 超三角形必須「足夠大」：不只點要在三角形內，連含有超頂點的
    # 中間三角形的外接圓也要罩住所有點，否則最後會留下未補起來的洞。
    s = 100 * (m + 1)
    p = pts + [(0, 3 * s), (-3 * s, -3 * s), (3 * s, -3 * s)]
    tris = [ccw(p, n, n + 1, n + 2)]
    for i in range(n):
        bad = []
        for k, t in enumerate(tris):
            if t is not None and incircle(p[t[0]], p[t[1]], p[t[2]], p[i]) > 0:
                bad.append(k)
        edges = {}
        for k in bad:
            a, b, c = tris[k]
            for u, v in ((a, b), (b, c), (c, a)):
                key = (u, v) if u < v else (v, u)
                edges[key] = edges.get(key, 0) + 1
        badset = set(bad)
        newtris = [t for k, t in enumerate(tris) if k not in badset]
        for (u, v), cnt in edges.items():
            if cnt == 1:
                t = ccw(p, u, v, i)
                if t is not None:
                    newtris.append(t)
        tris = newtris

    result = set()
    for t in tris:
        if t is not None and max(t) < n:
            result.add(tuple(sorted(t)))
    return sorted(result)


def brute_delaunay(pts):
    """一般位置（無三點共線、無四點共圓）下的 Delaunay 真值。"""
    n = len(pts)
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                a, b, c = pts[i], pts[j], pts[k]
                if orient(a, b, c) == 0:
                    continue
                if orient(a, b, c) < 0:
                    b, c = c, b
                ok = True
                for d in range(n):
                    if d in (i, j, k):
                        continue
                    if incircle(a, b, c, pts[d]) > 0:
                        ok = False
                        break
                if ok:
                    out.append((i, j, k))
    return sorted(out)


def convex_hull(pts):
    """Andrew 單調鏈；回傳逆時針凸包（不含重複尾點）。"""
    p = sorted(set(pts))
    if len(p) < 3:
        return p
    lower = []
    for q in p:
        while len(lower) >= 2 and orient(lower[-2], lower[-1], q) <= 0:
            lower.pop()
        lower.append(q)
    upper = []
    for q in reversed(p):
        while len(upper) >= 2 and orient(upper[-2], upper[-1], q) <= 0:
            upper.pop()
        upper.append(q)
    return lower[:-1] + upper[:-1]


def hull_area2(pts):
    h = convex_hull(pts)
    if len(h) < 3:
        return 0
    return abs(sum(h[i][0] * h[(i + 1) % len(h)][1] - h[i][1] * h[(i + 1) % len(h)][0]
                   for i in range(len(h))))


def general_position(pts):
    n = len(pts)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                if orient(pts[i], pts[j], pts[k]) == 0:
                    return False
                for l in range(k + 1, n):
                    a, b, c = pts[i], pts[j], pts[k]
                    if orient(a, b, c) < 0:
                        b, c = c, b
                    if incircle(a, b, c, pts[l]) == 0:
                        return False
    return True


def verify_structure(pts, tris):
    """驗證邊使用次數與面積守恆。"""
    edges = {}
    area = 0
    for i, j, k in tris:
        a, b, c = pts[i], pts[j], pts[k]
        area += abs(orient(a, b, c))
        for u, v in ((i, j), (j, k), (k, i)):
            key = (u, v) if u < v else (v, u)
            edges[key] = edges.get(key, 0) + 1
    h = convex_hull(pts)
    hull_edges = set()
    for t in range(len(h)):
        u, v = h[t], h[(t + 1) % len(h)]
        hull_edges.add((u, v) if u < v else (v, u))
    for key, cnt in edges.items():
        pa, pb = pts[key[0]], pts[key[1]]
        ek = (pa, pb) if pa < pb else (pb, pa)
        assert cnt == (1 if ek in hull_edges else 2), (key, cnt)
    assert area == hull_area2(pts), (area, hull_area2(pts))


class LCG:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def run_tests():
    rng = LCG(20261127)
    fixed = None
    done = 0
    for attempt in range(4000):
        n = 4 + (rng.next() % 6)
        pts = []
        while len(pts) < n:
            q = ((rng.next() % 201) - 100, (rng.next() % 201) - 100)
            if q not in pts:
                pts.append(q)
        if not general_position(pts):
            continue
        got = delaunay(pts)
        want = brute_delaunay(pts)
        assert got == want, ("delaunay", pts, got, want)
        verify_structure(pts, got)
        for t in got:
            a, b, c = pts[t[0]], pts[t[1]], pts[t[2]]
            if orient(a, b, c) < 0:
                b, c = c, b
            for d in pts:
                if d not in (a, b, c):
                    assert incircle(a, b, c, d) <= 0
        if fixed is None and len(pts) == 6:
            fixed = (pts, got)
        done += 1
        if done >= 60:
            break
    assert done >= 50, done

    # 退化情形：少於三點、全部共線、重複點。
    assert delaunay([]) == []
    assert delaunay([(0, 0)]) == []
    assert delaunay([(0, 0), (1, 0)]) == []
    assert delaunay([(0, 0), (1, 0), (2, 0), (3, 0)]) == []
    assert delaunay([(0, 0), (1, 1), (0, 0)]) is None

    # 固定場景：期望值由暴力枚舉算出，不手算。
    pts, want = fixed
    assert delaunay(pts) == want


def parse_ints(text):
    out = []
    for tok in text.split():
        t = tok
        neg = False
        if t[:1] in ("+", "-"):
            neg = t[0] == "-"
            t = t[1:]
        if not t or not t.isdigit():
            break
        v = int(t)
        limit = (1 << 63) - 1 if not neg else (1 << 63)
        if v > limit:
            break
        out.append(-v if neg else v)
    return out


def run_io(data):
    nums = parse_ints(data)
    if len(nums) < 1:
        return ""
    n = nums[0]
    if not (0 <= n <= MAX_N) or len(nums) < 1 + 2 * n:
        return "invalid\n"
    pts = [(nums[1 + 2 * i], nums[2 + 2 * i]) for i in range(n)]
    if any(abs(x) > MAX_COORD or abs(y) > MAX_COORD for x, y in pts):
        return "invalid\n"
    tris = delaunay(pts)
    if tris is None:
        return "invalid\n"
    lines = [str(len(tris))]
    for i, j, k in tris:
        lines.append(f"{i+1} {j+1} {k+1}")
    return "\n".join(lines) + "\n"


def main():
    data = sys.stdin.read()
    out = run_io(data) if data.strip() else (run_tests() or "all tests passed\n")
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
