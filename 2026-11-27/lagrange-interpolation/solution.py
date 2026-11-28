#!/usr/bin/env python3
"""拉格朗日插值（模 1000000007 的單項式係數還原 + 多點求值）。

給定 n 個兩兩不同的 x_i 與對應 y_i，求出唯一的 n-1 次多項式 f，
輸出它的單項式係數（常數項在前），再輸出 f 在 m 個查詢點的值。

技巧：先算出 full(x) = Π (x - x_i)，再用綜合除法把 full 除以 (x - x_i)，
得到每一個拉格朗日基多項式的分子；分母為 Π_{j≠i}(x_i - x_j)，
用費馬小定理求逆即可。全部運算 O(n²)，每次查詢用 Horner O(n)。
內建的加權重心式求值 O(n) 作為第二套獨立實作互拍。

若 stdin 有內容：讀 n m、n 對 (x_i, y_i)、m 個查詢點；
若輸入不合法輸出 invalid。若 stdin 為空：執行內建隨機對拍，
最後輸出 all tests passed。
"""

import sys

MOD = 1000000007
MAX_N = 120
MAX_M = 300
INT64_MIN = -(1 << 63)
INT64_MAX = (1 << 63) - 1


class LCG:
    """自製線性同餘亂數，保證與 C++ 版完全同步。"""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def mod_pow(a, e):
    r = 1
    a %= MOD
    while e:
        if e & 1:
            r = r * a % MOD
        a = a * a % MOD
        e >>= 1
    return r


def inv_mod(a):
    """費馬小定理求逆；MOD 為質數，a 非 0 時有效。"""
    return mod_pow(a, MOD - 2)


def normalize(v):
    return v % MOD


def lagrange_coeffs(xs, ys):
    """回傳 f 的單項式係數 c[0..n-1]（常數項在前）。

    full = Π(x - x_i)，full[k] 是 x^k 的係數，full[n] = 1。
    對每個 i：q = full / (x - x_i)，再乘上 ys[i] / Π_{j≠i}(x_i-x_j)。
    """
    n = len(xs)
    full = [0] * (n + 1)
    full[0] = 1
    deg = 0
    for i in range(n):
        full[deg + 1] = full[deg]          # 新最高次係數 = 舊最高次係數
        for k in range(deg, 0, -1):
            full[k] = (full[k - 1] - xs[i] * full[k]) % MOD
        full[0] = -xs[i] * full[0] % MOD
        deg += 1

    coeff = [0] * n
    for i in range(n):
        # 綜合除法：full = q * (x - x_i)  ⟹  q[k-1] = full[k] + x_i * q[k]
        q = [0] * n
        q[n - 1] = full[n]
        for k in range(n - 1, 0, -1):
            q[k - 1] = (full[k] + xs[i] * q[k]) % MOD
        den = 1
        for j in range(n):
            if j != i:
                den = den * ((xs[i] - xs[j]) % MOD) % MOD
        scale = ys[i] * inv_mod(den) % MOD
        for k in range(n):
            coeff[k] = (coeff[k] + q[k] * scale) % MOD
    return coeff


def horner(coeff, z):
    r = 0
    for c in reversed(coeff):
        r = (r * z + c) % MOD
    return r


def barycentric_weights(xs, ys):
    """重心式權重：w_i = y_i / Π_{j≠i}(x_i-x_j)，v_i = 1 / 同分母。"""
    w, v = [], []
    for i in range(len(xs)):
        den = 1
        for j in range(len(xs)):
            if j != i:
                den = den * ((xs[i] - xs[j]) % MOD) % MOD
        iv = inv_mod(den)
        w.append(ys[i] * iv % MOD)
        v.append(iv)
    return w, v


def barycentric_eval(xs, w, v, z):
    """第二套求值路徑：f(z) = Σ w_i/(z-x_i) 除以 Σ v_i/(z-x_i)。"""
    num = den = 0
    for i, x in enumerate(xs):
        if x == z:
            return w[i] * inv_mod(v[i]) % MOD   # 等於原本的 y_i
        iv = inv_mod((z - x) % MOD)
        num = (num + w[i] * iv) % MOD
        den = (den + v[i] * iv) % MOD
    return num * inv_mod(den) % MOD


def gauss_coeffs(xs, ys):
    """暴力高中高斯消去解的 Vandermonde 線性方程，作為對拍真值。"""
    n = len(xs)
    a = []
    for i in range(n):
        row = [1] + [0] * (n - 1) + [ys[i] % MOD]
        for k in range(1, n):
            row[k] = row[k - 1] * xs[i] % MOD
        a.append(row)
    for col in range(n):
        piv = next((r for r in range(col, n) if a[r][col] % MOD), None)
        assert piv is not None
        a[col], a[piv] = a[piv], a[col]
        iv = inv_mod(a[col][col])
        for k in range(col, n + 1):
            a[col][k] = a[col][k] * iv % MOD
        for r in range(n):
            if r != col and a[r][col]:
                f = a[r][col]
                for k in range(col, n + 1):
                    a[r][k] = (a[r][k] - f * a[col][k]) % MOD
    return [a[i][n] for i in range(n)]


def candidates(xs, ys, z, coeff, w, v):
    """三條獨立求值路徑：Horner / 重心式 / 直接拉格朗日求和。"""
    a = horner(coeff, z)
    b = barycentric_eval(xs, w, v, z)
    c = 0
    for i, x in enumerate(xs):
        term = ys[i] % MOD
        for j, xj in enumerate(xs):
            if i != j:
                term = term * ((z - xj) % MOD) % MOD
                term = term * inv_mod((x - xj) % MOD) % MOD
        c = (c + term) % MOD
    assert a == b == c, (xs, ys, z, a, b, c)
    return a


def run_tests():
    rng = LCG(20261127)
    for trial in range(80):
        n = (rng.next() % 7) + 1
        xs = []
        while len(xs) < n:
            x = normalize(rng.next() % 997)
            if x not in xs:
                xs.append(x)
        ys = [normalize(rng.next() % 1000000007) for _ in range(n)]
        coeff = lagrange_coeffs(xs, ys)
        assert coeff == gauss_coeffs(xs, ys), (trial, xs, ys, coeff)
        w, v = barycentric_weights(xs, ys)
        for _ in range(4):
            z = normalize(rng.next() % 997)
            got = candidates(xs, ys, z, coeff, w, v)
            want = horner(gauss_coeffs(xs, ys), z)
            assert got == want, (trial, z, got, want)

    # 固定場景：3 次多項式 f(x) = x^3 + 2x + 5，期望值由高斯消去算出（不手算）。
    xs = [0, 1, 2, 3]
    ys = [x ** 3 + 2 * x + 5 for x in xs]
    coeff = lagrange_coeffs(xs, ys)
    assert coeff == gauss_coeffs(xs, ys)
    assert coeff == [5, 2, 0, 1]
    w, v = barycentric_weights(xs, ys)
    for z in (0, 1, 2, 3, 10, 100):
        assert candidates(xs, ys, z, coeff, w, v) == horner(coeff, z)

    # 退化與邊界：單點、重複 x 由呼叫端擋掉，這裡只測 n=1 的插值求值。
    assert lagrange_coeffs([7], [13]) == [13 % MOD]
    assert horner(lagrange_coeffs([7], [13]), 999) == 13 % MOD


def parse_ints(text):
    """嚴格解析 signed 64-bit 整數；非整數或溢位即視為輸入結束。"""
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
    if len(nums) < 2:
        return "invalid\n"
    n, m = nums[0], nums[1]
    if not (1 <= n <= MAX_N and 0 <= m <= MAX_M):
        return "invalid\n"
    if len(nums) < 2 + 2 * n + m:
        return "invalid\n"
    xs = [normalize(nums[2 + 2 * i]) for i in range(n)]
    ys = [normalize(nums[3 + 2 * i]) for i in range(n)]
    if len(set(xs)) != n:
        return "invalid\n"
    zs = [normalize(v) for v in nums[2 + 2 * n:2 + 2 * n + m]]
    coeff = lagrange_coeffs(xs, ys)
    lines = [" ".join(str(c) for c in coeff)]
    for z in zs:
        lines.append(str(horner(coeff, z)))
    return "\n".join(lines) + "\n"


def main():
    data = sys.stdin.read()
    out = run_io(data) if data.strip() else (run_tests() or "all tests passed\n")
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
