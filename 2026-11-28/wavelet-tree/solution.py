#!/usr/bin/env python3
"""小波矩陣 Wavelet Matrix（靜態序列上的range kth / 區間計數）。

對長度 n、值域 [0, 2^bits) 的陣列，按位元由高到低做穩定劃分，
每層記錄前綴零個數 pref 與零總數 zadd；查詢時用這兩個陣列把
[l, r) 映射到下一層的區間，單次 O(bits) = O(log σ)。

stdin 格式：
  n
  a_0 ... a_{n-1}
  q
  op l r x [y]
op=1：kth(l, r, x)，x 為 0-based 次序（越界回 -1）
op=2：count_le(l, r, x)，統計 ≤ x 的元素數
op=3：count_range(l, r, x, y)，統計 [x, y] 的元素數
l, r 為半開區間 [l, r)，會被夾到 [0, n]。

stdin 空白時執行內建隨機對拍（直接排序暴力）並輸出 all tests passed。
"""

import sys

MAX_N = 2000
MAX_Q = 2000
LIMIT = (1 << 63) - 1


class LCG:
    """自製線性同餘亂數，與 C++ 版使用同一組常數。"""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def clamp(v, lo, hi):
    return lo if v < lo else (hi if v > hi else v)


class WaveletMatrix:
    def __init__(self, a):
        self.n = len(a)
        self.bits = max(a).bit_length() if a else 0
        cur = list(a)
        self.pref = []
        self.zadd = []
        for t in range(self.bits):
            b = self.bits - 1 - t
            p = [0] * (self.n + 1)
            for i, v in enumerate(cur):
                p[i + 1] = p[i] + (1 if ((v >> b) & 1) == 0 else 0)
            self.pref.append(p)
            self.zadd.append(p[self.n])
            zeros = [v for v in cur if ((v >> b) & 1) == 0]
            ones = [v for v in cur if ((v >> b) & 1) == 1]
            cur = zeros + ones

    def _seg(self, l, r):
        l = clamp(l, 0, self.n)
        r = clamp(r, 0, self.n)
        return l, (r if r >= l else l)

    def kth(self, l, r, k):
        l, r = self._seg(l, r)
        if k < 0 or k >= r - l:
            return -1
        ans = 0
        for t in range(self.bits):
            p = self.pref[t]
            lz, rz = p[l], p[r]
            if rz - lz > k:
                l, r = lz, rz
            else:
                k -= rz - lz
                z = self.zadd[t]
                l = z + (l - lz)
                r = z + (r - rz)
                ans |= 1 << (self.bits - 1 - t)
        return ans

    def count_less(self, l, r, th):
        l, r = self._seg(l, r)
        if th <= 0:
            return 0
        if th >= (1 << self.bits):
            return r - l
        res = 0
        for t in range(self.bits):
            b = self.bits - 1 - t
            p = self.pref[t]
            if (th >> b) & 1:
                lz, rz = p[l], p[r]
                res += rz - lz
                z = self.zadd[t]
                l = z + (l - lz)
                r = z + (r - rz)
            else:
                l, r = p[l], p[r]
        return res

    def count_le(self, l, r, x):
        return self.count_less(l, r, x + 1)

    def count_range(self, l, r, x, y):
        if x > y:
            return 0
        return self.count_less(l, r, y + 1) - self.count_less(l, r, x)


def brute_kth(a, l, r, k):
    l = clamp(l, 0, len(a))
    r = clamp(r, 0, len(a))
    r = r if r >= l else l
    if k < 0 or k >= r - l:
        return -1
    return sorted(a[l:r])[k]


def brute_count_less(a, l, r, th):
    l = clamp(l, 0, len(a))
    r = clamp(r, 0, len(a))
    r = r if r >= l else l
    return sum(1 for v in a[l:r] if v < th)


def run_tests():
    rnd = LCG(20261128)
    for _ in range(400):
        n = rnd.next() % 41
        a = []
        for _ in range(n):
            if rnd.next() % 17 == 0:
                a.append(1 << 30)
            else:
                a.append(rnd.next() % 16)
        wm = WaveletMatrix(a)
        for _ in range(30):
            l = (rnd.next() % (n + 9)) - 4
            r = (rnd.next() % (n + 9)) - 4
            k = (rnd.next() % (n + 9)) - 4
            x = (rnd.next() % 40) - 8
            y = (rnd.next() % 40) - 8
            assert wm.kth(l, r, k) == brute_kth(a, l, r, k)
            assert wm.count_less(l, r, x) == brute_count_less(a, l, r, x)
            want = 0
            if x <= y:
                want = brute_count_less(a, l, r, y + 1) - brute_count_less(a, l, r, x)
            assert wm.count_range(l, r, x, y) == want

    # 固定邊界：空陣列、全相同、單元素、最大值在邊界上。
    for a in ([], [0], [0] * 9, [1 << 30] * 5, [0, 1, 0, 1, 0]):
        wm = WaveletMatrix(a)
        n = len(a)
        for l in range(-1, n + 2):
            for r in range(-1, n + 2):
                for k in range(-1, n + 1):
                    assert wm.kth(l, r, k) == brute_kth(a, l, r, k)
                for x in (-2, -1, 0, 1, 2, (1 << 30) - 1, 1 << 30, (1 << 30) + 1):
                    assert wm.count_le(l, r, x) == sum(
                        1 for v in a[max(0, min(n, l)):max(max(0, min(n, l)), min(n, r))] if v <= x
                    )


def parse_ints(data):
    """嚴格解析 [+-]?[0-9]+，非數字 token 視為輸入結束。"""
    out = []
    i = 0
    n = len(data)
    while i < n:
        while i < n and data[i].isspace():
            i += 1
        if i >= n:
            break
        neg = False
        if data[i] in "+-":
            neg = data[i] == "-"
            i += 1
        start = i
        while i < n and data[i].isdigit():
            i += 1
        if start == i:
            break
        v = int(data[start:i])
        if v > LIMIT:
            break
        out.append(-v if neg else v)
    return out


def run_io(data):
    nums = parse_ints(data)
    if len(nums) < 2:
        return "invalid\n"
    n = nums[0]
    if n < 0 or n > MAX_N or len(nums) < 2 + n:
        return "invalid\n"
    a = nums[1:1 + n]
    if any(v < 0 or v > (1 << 30) for v in a):
        return "invalid\n"
    p = 1 + n
    q = nums[p]
    p += 1
    if q < 0 or q > MAX_Q:
        return "invalid\n"
    wm = WaveletMatrix(a)
    lines = []
    for _ in range(q):
        need = p + 4
        if len(nums) < need:
            return "invalid\n"
        op, l, r, x = nums[p], nums[p + 1], nums[p + 2], nums[p + 3]
        p += 4
        if op == 1:
            lines.append(str(wm.kth(l, r, x)))
        elif op == 2:
            lines.append(str(wm.count_le(l, r, x)))
        elif op == 3:
            if len(nums) < p + 1:
                return "invalid\n"
            y = nums[p]
            p += 1
            lines.append(str(wm.count_range(l, r, x, y)))
        else:
            lines.append("-1")
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    data = sys.stdin.read()
    out = run_io(data) if data.strip() else (run_tests() or "all tests passed\n")
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
