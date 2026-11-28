#!/usr/bin/env python3
"""穩定婚姻 Gale–Shapley 演算法（男求婚版與女求婚版）。

n 男 n 女，各自給出完整的偏好排列。求婚者依序向尚未拒絕的對象求婚，
被求婚者只保留目前最喜歡的候選人，其餘當場拒絕。O(n²) 時間、O(n²) 空間。

男求婚版的結果是「男最優穩定匹配」；女求婚版的結果是「女最優穩定匹配」。
內建對拍列舉所有 n! 個完美匹配，過濾穩定者，再逐人檢查上述最優性。

stdin：
  n
  男方的 n 行偏好（每行 n 個 0-based 女編號）
  女方的 n 行偏好（每行 n 個 0-based 男編號）
輸出兩行：第一行是男求婚版每位男的妻子，第二行是女求婚版每位女的丈夫。
非法輸入輸出 invalid；stdin 空白時跑內建對拍並輸出 all tests passed。
"""

import itertools
import sys

MAX_N = 40
LIMIT = (1 << 63) - 1


class LCG:
    """自製線性同餘亂數，與 C++ 版同步。"""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def rank_table(pref):
    """rank[x][y] = y 在 x 的偏好序列中的位置，越小越喜歡。"""
    n = len(pref)
    rank = [[0] * n for _ in range(n)]
    for x in range(n):
        for pos, y in enumerate(pref[x]):
            rank[x][y] = pos
    return rank


def gale_shapley(proposer_pref, acceptor_pref):
    """回傳 match[p] = 配對到的被求婚者編號。"""
    n = len(proposer_pref)
    rank = rank_table(acceptor_pref)
    nxt = [0] * n
    match = [-1] * n
    holder = [-1] * n
    free = list(range(n))
    while free:
        p = free.pop(0)
        while nxt[p] < n:
            a = proposer_pref[p][nxt[p]]
            nxt[p] += 1
            cur = holder[a]
            if cur == -1 or rank[a][p] < rank[a][cur]:
                if cur != -1:
                    match[cur] = -1
                    free.append(cur)
                match[p] = a
                holder[a] = p
                break
    return match


def is_stable(n, wife, m_pref, w_pref):
    hus = [-1] * n
    for m in range(n):
        hus[wife[m]] = m
    rank_w = rank_table(w_pref)
    mrank = rank_table(m_pref)
    for m in range(n):
        current = wife[m]
        for w in range(n):
            if w == current:
                continue
            if mrank[m][w] < mrank[m][current] and rank_w[w][m] < rank_w[w][hus[w]]:
                return False
    return True


def all_stable(n, m_pref, w_pref):
    result = []
    for perm in itertools.permutations(range(n)):
        if is_stable(n, perm, m_pref, w_pref):
            result.append(perm)
    return result


def run_tests():
    rnd = LCG(20261128)
    for n in range(1, 7):
        for _ in range(12):
            m_pref = []
            w_pref = []
            for _ in range(n):
                p = list(range(n))
                for i in range(n - 1, 0, -1):
                    j = rnd.next() % (i + 1)
                    p[i], p[j] = p[j], p[i]
                m_pref.append(p)
            for _ in range(n):
                p = list(range(n))
                for i in range(n - 1, 0, -1):
                    j = rnd.next() % (i + 1)
                    p[i], p[j] = p[j], p[i]
                w_pref.append(p)
            wife = gale_shapley(m_pref, w_pref)
            husband = gale_shapley(w_pref, m_pref)
            assert is_stable(n, wife, m_pref, w_pref)
            stable = all_stable(n, m_pref, w_pref)
            assert stable
            mrank = rank_table(m_pref)
            wrank = rank_table(w_pref)
            # 男最優：每位男在男求婚版拿到的配偶，是所有穩定匹配中他最喜歡的。
            for m in range(n):
                best = min((wife_s[m] for wife_s in stable), key=lambda w: mrank[m][w])
                assert wife[m] == best
            # 女最優：每位女在女求婚版拿到的丈夫，是所有穩定匹配中她最喜歡的。
            for w in range(n):
                best_hus = husband[w]
                best = min((wife_s.index(w) for wife_s in stable), key=lambda m: wrank[w][m])
                assert best_hus == best

    # 固定案例：所有人偏好一致時，求婚者拿到自己的第一志願。
    n = 4
    pref = [list(range(n)) for _ in range(n)]
    assert gale_shapley(pref, pref) == list(range(n))


def parse_ints(data):
    out = []
    i = 0
    length = len(data)
    while i < length:
        while i < length and data[i].isspace():
            i += 1
        if i >= length:
            break
        neg = False
        if data[i] in "+-":
            neg = data[i] == "-"
            i += 1
        start = i
        while i < length and data[i].isdigit():
            i += 1
        if start == i:
            break
        v = int(data[start:i])
        if v > LIMIT:
            break
        out.append(-v if neg else v)
    return out


def valid_permutation(block, n):
    return len(block) == n and sorted(block) == list(range(n))


def run_io(data):
    nums = parse_ints(data)
    if len(nums) < 1:
        return "invalid\n"
    n = nums[0]
    if n < 1 or n > MAX_N or len(nums) < 1 + 2 * n * n:
        return "invalid\n"
    p = 1
    m_pref = []
    w_pref = []
    for _ in range(n):
        block = nums[p:p + n]
        p += n
        if not valid_permutation(block, n):
            return "invalid\n"
        m_pref.append(block)
    for _ in range(n):
        block = nums[p:p + n]
        p += n
        if not valid_permutation(block, n):
            return "invalid\n"
        w_pref.append(block)
    wife = gale_shapley(m_pref, w_pref)
    husband = gale_shapley(w_pref, m_pref)
    return " ".join(str(v) for v in wife) + "\n" + " ".join(str(v) for v in husband) + "\n"


def main():
    data = sys.stdin.read()
    out = run_io(data) if data.strip() else (run_tests() or "all tests passed\n")
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
