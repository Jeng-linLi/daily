#!/usr/bin/env python3
"""形式冪級數的牛頓迭代：求逆 inv、對數 log、指數 exp、平方根 sqrt。

所有運算在模數 MOD = 998244353 下進行，多項式乘法採 O(n²) 截斷實現，
牛頓迭代每輪長度加倍，因此四個操作均為 O(n²)（本題不走 NTT）。

內建測試同時與四條獨立的 O(n²) 線性遞推對拍，並檢查
exp(log A) = A、log(exp B) = B、sqrt(A)² = A 三條身份。

stdin: 第一列 `op m`（op ∈ inv/log/exp/sqrt），第二列 m 個係數。
stdout: 一列 m 個係數；前導條件不滿足時輸出 -1。
stdin 空白時跑內建對拍並輸出 all tests passed。
"""

import sys

MOD = 998244353
INV2 = (MOD + 1) // 2


def modpow(a, e):
    r = 1
    a %= MOD
    while e:
        if e & 1:
            r = r * a % MOD
        a = a * a % MOD
        e >>= 1
    return r


def trim(p, m):
    """取前 m 項，不足補 0。"""
    return (p[:m] + [0] * m)[:m]


def mul(a, b, m):
    """截斷到 x^m 的乘積；m <= 0 時回傳空陣列。"""
    res = [0] * max(m, 0)
    for i, ai in enumerate(a):
        if ai == 0 or i >= m:
            continue
        for j, bj in enumerate(b):
            if i + j >= m:
                break
            if bj:
                res[i + j] = (res[i + j] + ai * bj) % MOD
    return res


# ---------- 牛頓迭代版 ----------

def poly_inv(A, m):
    if m <= 0:
        return []
    if A[0] % MOD == 0:
        return None
    g = [modpow(A[0] % MOD, MOD - 2)]
    while len(g) < m:
        t = min(len(g) * 2, m)
        old = trim(g, t)
        ag = mul(trim(A, t), old, t)
        # 牛頓公式：g' = g·(2 - A·g)，其中 2 視為常數多項式
        tmp = [((2 if i == 0 else 0) - ag[i]) % MOD for i in range(t)]
        g = mul(old, tmp, t)
    return trim(g, m)


def poly_log(A, m):
    if m <= 0:
        return []
    if A[0] % MOD != 1:
        return None
    invA = poly_inv(A, m)
    der = [0] * max(m - 1, 0)
    for i in range(1, m):
        der[i - 1] = A[i] * i % MOD
    q = mul(der, invA, m - 1)
    res = [0] * m
    for k in range(1, m):
        res[k] = q[k - 1] * modpow(k, MOD - 2) % MOD
    return res


def poly_exp(A, m):
    if m <= 0:
        return []
    if A[0] % MOD != 0:
        return None
    g = [1]
    while len(g) < m:
        t = min(len(g) * 2, m)
        lg = poly_log(trim(g, t), t)
        h = [0] * t
        for i in range(t):
            a = A[i] if i < m else 0
            h[i] = ((1 if i == 0 else 0) - lg[i] + a) % MOD
        g = mul(trim(g, t), h, t)
    return trim(g, m)


def poly_sqrt(A, m):
    if m <= 0:
        return []
    if A[0] % MOD != 1:
        return None
    g = [1]
    while len(g) < m:
        t = min(len(g) * 2, m)
        ig = poly_inv(trim(g, t), t)
        q = mul(trim(A, t), ig, t)
        old = trim(g, t)
        g = [(old[i] + q[i]) * INV2 % MOD for i in range(t)]
    return trim(g, m)


# ---------- 獨立的 O(n²) 線性遞推版（用於對拍） ----------

def naive_inv(A, m):
    a0inv = modpow(A[0] % MOD, MOD - 2)
    g = [0] * m
    g[0] = a0inv
    for k in range(1, m):
        s = sum(A[i] * g[k - i] for i in range(1, k + 1))
        g[k] = (-s * a0inv) % MOD
    return g


def naive_log(A, m):
    L = [0] * m
    a0inv = modpow(A[0] % MOD, MOD - 2)
    for k in range(1, m):
        s = sum(A[i] * (k - i) * L[k - i] for i in range(1, k))
        L[k] = (k * A[k] - s) % MOD * modpow(k, MOD - 2) % MOD * a0inv % MOD
    return L


def naive_exp(A, m):
    B = [0] * m
    B[0] = 1
    for k in range(1, m):
        s = sum(i * A[i] * B[k - i] for i in range(1, k + 1))
        B[k] = s % MOD * modpow(k, MOD - 2) % MOD
    return B


def naive_sqrt(A, m):
    B = [0] * m
    B[0] = 1
    for k in range(1, m):
        s = sum(B[i] * B[k - i] for i in range(1, k))
        B[k] = ((A[k] - s) % MOD) * INV2 % MOD
    return B


OPS = {
    "inv": (poly_inv, naive_inv),
    "log": (poly_log, naive_log),
    "exp": (poly_exp, naive_exp),
    "sqrt": (poly_sqrt, naive_sqrt),
}


class LCG:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def run_tests():
    rng = LCG(11262026)
    for trial in range(300):
        op = list(OPS)[trial % 4]
        m = 1 + (int)(rng.next() % 60)
        A = [rng.next() % MOD for _ in range(m)]
        if op == "inv":
            A[0] = 1 + rng.next() % (MOD - 1)
        elif op in ("log", "sqrt"):
            A[0] = 1
        else:
            A[0] = 0
        fast, slow = OPS[op]
        got = fast(A, m)
        want = slow(A, m)
        assert got == want, (trial, op, m, got, want)

    # 三條身份檢查
    rng = LCG(998244353)
    for _ in range(30):
        m = 1 + (int)(rng.next() % 40)
        A = [rng.next() % MOD for _ in range(m)]
        A[0] = 1
        L = poly_log(A, m)
        assert poly_exp(L, m) == A
        B = [rng.next() % MOD for _ in range(m)]
        B[0] = 0
        E = poly_exp(B, m)
        assert poly_log(E, m) == B
        S = poly_sqrt(A, m)
        assert mul(S, S, m) == trim(A, m)
        assert poly_inv(A, m) == naive_inv(A, m)


def run_io(tokens):
    if len(tokens) < 2:
        return "-1\n"
    op = tokens[0]
    try:
        m = int(tokens[1])
    except ValueError:
        return "-1\n"
    if op not in OPS or m < 0 or m > 2000 or len(tokens) < 2 + m:
        return "-1\n"
    try:
        A = [int(x) % MOD for x in tokens[2:2 + m]]
    except ValueError:
        return "-1\n"
    res = OPS[op][0](A, m)
    if res is None:
        return "-1\n"
    return " ".join(str(v) for v in res) + "\n"


def main():
    data = sys.stdin.read()
    if data.strip():
        out = run_io(data.split())
    else:
        run_tests()
        out = "all tests passed\n"
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
