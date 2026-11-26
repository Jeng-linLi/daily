#!/usr/bin/env python3
"""精確有理數單純形法（Simplex Method）解線性規劃。

問題：maximize c·x，subject to A·x <= b，x >= 0，且假定 b >= 0。
以鬆弛變數建立初始可行基（slack basis），使用 Bland 規則避免循環；
所有運算以 Fraction 精確進行，不引入浮點誤差。

內建測試與「枚舉所有頂點」的暴力解對拍：對每組 (S, V)（|S|=|V|），
令非基本變數為 0，解 A[S][V]·x_V = b[S]，檢查可行性後取最大目標值。

stdin 格式：
  m n
  A[i][0..n-1] b[i]   （共 m 列）
  c[0..n-1]
輸出：
  max <目標值>     或 unbounded / infeasible
  x <x1> <x2> ...    （有理數以 a/b 表示，整數直接印整數）
stdin 空白時跑內建對拍並輸出 all tests passed。
"""

import sys
from fractions import Fraction
from itertools import combinations


def fmt(v):
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def solve_linear(mat, rhs):
    """高斯消去解方陣 mat·x = rhs，奇異則回傳 None。"""
    k = len(mat)
    a = [[Fraction(v) for v in row] + [Fraction(rhs[i])] for i, row in enumerate(mat)]
    for col in range(k):
        piv = -1
        for r in range(col, k):
            if a[r][col] != 0:
                piv = r
                break
        if piv < 0:
            return None
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [v / pv for v in a[col]]
        for r in range(k):
            if r == col:
                continue
            f = a[r][col]
            if f:
                a[r] = [a[r][j] - f * a[col][j] for j in range(k + 1)]
    return [a[i][k] for i in range(k)]


def nullspace(mat, k):
    """回傳 mat·d = 0 的一組零空間基底（mat 為 len(mat)×k）。"""
    a = [[Fraction(v) for v in row] for row in mat]
    pivots = []
    r = 0
    for col in range(k):
        piv = -1
        for i in range(r, len(a)):
            if a[i][col] != 0:
                piv = i
                break
        if piv < 0:
            continue
        a[r], a[piv] = a[piv], a[r]
        pv = a[r][col]
        a[r] = [v / pv for v in a[r]]
        for i in range(len(a)):
            if i != r and a[i][col] != 0:
                f = a[i][col]
                a[i] = [a[i][j] - f * a[r][j] for j in range(k)]
        pivots.append(col)
        r += 1
        if r == len(a):
            break
    free = [j for j in range(k) if j not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)] * k
        v[f] = Fraction(1)
        for i, p in enumerate(pivots):
            v[p] = -a[i][f]
        basis.append(v)
    return basis


def has_ray_brute(m, n, A, c):
    """獨立判定是否存在 d >= 0、A·d <= 0 且 c·d > 0 的無界方向。"""
    rows, cols = list(range(m)), list(range(n))
    for k in range(0, min(m, n - 1) + 1):
        for S in combinations(rows, k):
            for V in combinations(cols, k + 1):
                mat = [[A[i][j] for j in V] for i in S]
                for v in nullspace(mat, k + 1):
                    for sign in (1, -1):
                        d = [Fraction(0)] * n
                        nonzero = False
                        for j, val in zip(V, v):
                            d[j] = sign * val
                            if d[j] != 0:
                                nonzero = True
                        if not nonzero or any(x < 0 for x in d):
                            continue
                        if any(sum(A[i][j] * d[j] for j in range(n)) > 0 for i in range(m)):
                            continue
                        if sum(c[j] * d[j] for j in range(n)) > 0:
                            return True
    return False


def brute_max(m, n, A, b, c):
    """列舉所有頂點，回傳最大目標值；可行域非空時必有頂點或 x=0。"""
    best = Fraction(0)                     # x = 0 永遠可行（b >= 0）
    rows = list(range(m))
    cols = list(range(n))
    for k in range(1, min(m, n) + 1):
        for S in combinations(rows, k):
            for V in combinations(cols, k):
                mat = [[A[i][j] for j in V] for i in S]
                sol = solve_linear(mat, [b[i] for i in S])
                if sol is None:
                    continue
                x = [Fraction(0)] * n
                for j, val in zip(V, sol):
                    x[j] = val
                if any(v < 0 for v in x):
                    continue
                if any(sum(A[i][j] * x[j] for j in range(n)) > b[i] for i in range(m)):
                    continue
                val = sum(c[j] * x[j] for j in range(n))
                if val > best:
                    best = val
    return best


class LCG:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def simplex(m, n, A, b, c):
    """回傳 (status, value, x)；status 為 'ok' / 'unbounded' / 'infeasible'。"""
    if any(v < 0 for v in b):
        return "infeasible", None, None
    W = m + n + 1
    T = [[Fraction(0)] * W for _ in range(m + 1)]
    for i in range(m):
        for j in range(n):
            T[i][j] = Fraction(A[i][j])
        T[i][n + i] = Fraction(1)
        T[i][W - 1] = Fraction(b[i])
    for j in range(n):
        T[m][j] = Fraction(-c[j])
    basis = [n + i for i in range(m)]

    while True:
        entering = -1
        for j in range(m + n):             # Bland：選編號最小的負檢驗數
            if T[m][j] < 0:
                entering = j
                break
        if entering < 0:
            break
        leave = -1
        best_ratio = None
        for i in range(m):
            if T[i][entering] > 0:
                ratio = T[i][W - 1] / T[i][entering]
                if (best_ratio is None or ratio < best_ratio or
                        (ratio == best_ratio and basis[i] < basis[leave])):
                    best_ratio = ratio
                    leave = i
        if leave < 0:
            return "unbounded", None, None
        pv = T[leave][entering]
        T[leave] = [v / pv for v in T[leave]]
        for r in range(m + 1):
            if r == leave:
                continue
            f = T[r][entering]
            if f:
                T[r] = [T[r][j] - f * T[leave][j] for j in range(W)]
        basis[leave] = entering

    x = [Fraction(0)] * n
    for i, var in enumerate(basis):
        if var < n:
            x[var] = T[i][W - 1]
    return "ok", T[m][W - 1], x


def run_tests():
    rng = LCG(11262026)
    for trial in range(400):
        m = rng.next() % 5
        n = rng.next() % 4
        A = [[(rng.next() % 8) - 3 for _ in range(n)] for _ in range(m)]
        b = [rng.next() % 7 for _ in range(m)]
        c = [(rng.next() % 8) - 3 for _ in range(n)]
        st, val, x = simplex(m, n, A, b, c)
        if st == "ok":
            want = brute_max(m, n, A, b, c)
            assert val == want, (trial, m, n, A, b, c, val, want)
            assert all(v >= 0 for v in x)
            assert all(sum(A[i][j] * x[j] for j in range(n)) <= b[i] for i in range(m))
            assert val == sum(c[j] * x[j] for j in range(n))
        else:
            assert st == "unbounded", (trial, st)
            assert has_ray_brute(m, n, A, c), (trial, m, n, A, b, c)

    # 固定案例：期望值由 brute 計算，不手算
    A = [[1, 1], [1, 2], [4, 1]]
    b = [6, 8, 12]
    c = [3, 5]
    st, val, x = simplex(3, 2, A, b, c)
    assert st == "ok" and val == brute_max(3, 2, A, b, c) and val == Fraction(148, 7)


def parse_ints(text):
    out = []
    for tok in text.split():
        t = tok[1:] if tok[:1] in ("+", "-") else tok
        if not t or not t.isdigit():
            break
        out.append(int(tok))
    return out


def run_io(data):
    nums = parse_ints(data)
    if len(nums) < 2:
        return "invalid\n"
    m, n = nums[0], nums[1]
    if m < 0 or n < 0 or m > 30 or n > 30 or len(nums) < 2 + m * (n + 1) + n:
        return "invalid\n"
    pos = 2
    A = []
    b = []
    for _ in range(m):
        A.append(nums[pos:pos + n])
        pos += n
        b.append(nums[pos])
        pos += 1
    c = nums[pos:pos + n]
    st, val, x = simplex(m, n, A, b, c)
    if st == "infeasible":
        return "infeasible\n"
    if st == "unbounded":
        return "unbounded\n"
    return "max " + fmt(val) + "\nx" + "".join(" " + fmt(v) for v in x) + "\n"


def main():
    data = sys.stdin.read()
    if data.strip():
        out = run_io(data)
    else:
        run_tests()
        out = "all tests passed\n"
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
