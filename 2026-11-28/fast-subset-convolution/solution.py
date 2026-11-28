#!/usr/bin/env python3
"""快速子集卷積（Fast Subset Convolution, Björklund–Husfeldt）。

定義 h[S] = Σ_{T⊆S} f[T] · g[S\\T]（mod 1e9+7）。
直接做是 O(3^n)；把 f、g 依集合大小分層後各做 zeta transform，
在同一層上逐點相乘再 mobius 還原，可降到 O(n²·2^n)。

stdin：
  n
  f[0..2^n-1]
  g[0..2^n-1]
  q
  S_1 ... S_q
輸出每個查詢集合的 h[S]，一行一個；非法輸入輸出 invalid。
stdin 空白時執行內建隨機對拍（O(3^n) 暴力）並輸出 all tests passed。
"""

import sys

MOD = 1000000007
MAX_N = 12
MAX_Q = 4000
LIMIT = (1 << 63) - 1


class LCG:
    """自製線性同餘亂數，與 C++ 版同步。"""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def norm(v):
    return v % MOD


def zeta(layers, n):
    """每層獨立做子集 zeta：F_k[S] = Σ_{T⊆S,|T|=k} f[T]。"""
    size = 1 << n
    for k in range(n + 1):
        fk = layers[k]
        for i in range(n):
            bit = 1 << i
            for s in range(size):
                if s & bit:
                    fk[s] = (fk[s] + fk[s ^ bit]) % MOD


def mobius(layers, n):
    """zeta 的逆變換；兩趟都是就地修改。"""
    size = 1 << n
    for k in range(n + 1):
        fk = layers[k]
        for i in range(n):
            bit = 1 << i
            for s in range(size):
                if s & bit:
                    v = fk[s] - fk[s ^ bit]
                    fk[s] = v + MOD if v < 0 else v


def subset_convolution(n, f, g):
    size = 1 << n
    f_layers = [[0] * size for _ in range(n + 1)]
    g_layers = [[0] * size for _ in range(n + 1)]
    for s in range(size):
        rank = s.bit_count()
        f_layers[rank][s] = norm(f[s])
        g_layers[rank][s] = norm(g[s])
    zeta(f_layers, n)
    zeta(g_layers, n)
    h_layers = [[0] * size for _ in range(n + 1)]
    for k in range(n + 1):
        target = h_layers[k]
        for j in range(k + 1):
            a = f_layers[j]
            b = g_layers[k - j]
            for s in range(size):
                target[s] = (target[s] + a[s] * b[s]) % MOD
    mobius(h_layers, n)
    return [h_layers[s.bit_count()][s] for s in range(size)]


def brute_convolution(n, f, g):
    size = 1 << n
    h = [0] * size
    for s in range(size):
        total = 0
        t = s
        while True:
            total = (total + norm(f[t]) * norm(g[s ^ t])) % MOD
            if t == 0:
                break
            t = (t - 1) & s
        h[s] = total
    return h


def run_tests():
    rnd = LCG(20261128)
    for n in range(0, 9):
        size = 1 << n
        for _ in range(18):
            f = [(rnd.next() % 21) - 10 for _ in range(size)]
            g = [(rnd.next() % 21) - 10 for _ in range(size)]
            assert subset_convolution(n, f, g) == brute_convolution(n, f, g)

    # 邊界：n=0、全零、單一元素、最大 mask。
    assert subset_convolution(0, [-5], [7]) == [MOD - 35]
    assert subset_convolution(1, [0, 0], [3, 4]) == [0, 0]
    assert subset_convolution(2, [0, 0, 0, 9], [8, 0, 0, 0]) == [0, 0, 0, 72]


def parse_ints(data):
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
    q = nums[1]
    if n < 0 or n > MAX_N or q < 0 or q > MAX_Q:
        return "invalid\n"
    size = 1 << n
    p = 2
    if len(nums) < p + 2 * size:
        return "invalid\n"
    f = nums[p:p + size]
    g = nums[p + size:p + 2 * size]
    p += 2 * size
    if len(nums) < p + q:
        return "invalid\n"
    h = subset_convolution(n, f, g)
    lines = [str(h[nums[p + i] & (size - 1)]) for i in range(q)]
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    data = sys.stdin.read()
    out = run_io(data) if data.strip() else (run_tests() or "all tests passed\n")
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
