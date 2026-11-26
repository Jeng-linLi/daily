#!/usr/bin/env python3
"""左傾紅黑樹（Left-Leaning Red-Black Tree, LLRB）。

支援插入、刪除、查找、排名（小於 x 的元素個數）、第 k 小（1-based），
所有操作 O(log n)。節點額外維護 size，因此 rank / kth 也是 O(log n)。

若 stdin 有內容：讀入 q 與 q 組 (op, x)：
  op=1 插入 x；op=2 刪除 x；op=3 查找 x；op=4 回傳 rank(x)；op=5 回傳第 x 小
只有 op=3/4/5 產生輸出，每筆一列。
若 stdin 為空：執行內建隨機對拍（與排序陣列 + bisect 比較），最後輸出 all tests passed。
"""

import sys
from bisect import bisect_left, insort


class Node:
    __slots__ = ("key", "red", "left", "right", "size")

    def __init__(self, key):
        self.key = key
        self.red = True          # 新節點一律紅色
        self.left = None
        self.right = None
        self.size = 1


def is_red(t):
    return t is not None and t.red


def size(t):
    return t.size if t is not None else 0


def pull(t):
    """重新計算子樹大小。"""
    if t is not None:
        t.size = 1 + size(t.left) + size(t.right)
    return t


def rotate_left(h):
    #   h              x
    #  / \            / \
    # a   x   ->     h   c
    #    / \        / \
    #   b   c      a   b
    x = h.right
    h.right = x.left
    x.left = h
    x.red = h.red
    h.red = True
    pull(h)
    pull(x)
    return x


def rotate_right(h):
    x = h.left
    h.left = x.right
    x.right = h
    x.red = h.red
    h.red = True
    pull(h)
    pull(x)
    return x


def flip_colors(h):
    h.red = not h.red
    h.left.red = not h.left.red
    h.right.red = not h.right.red


def fix_up(h):
    """修正 2-3 樹等價的三種局部違規。"""
    if is_red(h.right) and not is_red(h.left):
        h = rotate_left(h)
    if is_red(h.left) and is_red(h.left.left):
        h = rotate_right(h)
    if is_red(h.left) and is_red(h.right):
        flip_colors(h)
    return pull(h)


def insert(h, key):
    if h is None:
        return Node(key)
    if key < h.key:
        h.left = insert(h.left, key)
    elif key > h.key:
        h.right = insert(h.right, key)
    else:
        return h                      # 重複鍵：直接忽略
    return fix_up(h)


def move_red_left(h):
    """準備從左子樹刪除：保證 h.left 或 h.left.left 為紅。"""
    flip_colors(h)
    if is_red(h.right.left):
        h.right = rotate_right(h.right)
        h = rotate_left(h)
        flip_colors(h)
    return h


def move_red_right(h):
    """準備從右子樹刪除：保證 h.right 或 h.right.left 為紅。"""
    flip_colors(h)
    if is_red(h.left.left):
        h = rotate_right(h)
        flip_colors(h)
    return h


def min_key(h):
    while h.left is not None:
        h = h.left
    return h.key


def delete_min(h):
    if h.left is None:
        return None
    if not is_red(h.left) and not is_red(h.left.left):
        h = move_red_left(h)
    h.left = delete_min(h.left)
    return balance(h)


def balance(h):
    if is_red(h.right):
        h = rotate_left(h)
    if is_red(h.left) and is_red(h.left.left):
        h = rotate_right(h)
    if is_red(h.left) and is_red(h.right):
        flip_colors(h)
    return pull(h)


def delete(h, key):
    if h is None:
        return None
    if key < h.key:
        if h.left is None:
            return h                  # key 不存在，左子樹為空
        if not is_red(h.left) and not is_red(h.left.left):
            h = move_red_left(h)
        h.left = delete(h.left, key)
    else:
        if is_red(h.left):
            h = rotate_right(h)
        if key == h.key and h.right is None:
            return None
        if h.right is None:
            return h                  # key 不存在，右子樹為空
        if not is_red(h.right) and not is_red(h.right.left):
            h = move_red_right(h)
        if key == h.key:
            h.key = min_key(h.right)
            h.right = delete_min(h.right)
        else:
            h.right = delete(h.right, key)
    return balance(h)


def search(h, key):
    while h is not None:
        if key < h.key:
            h = h.left
        elif key > h.key:
            h = h.right
        else:
            return 1
    return 0


def rank_of(h, key):
    """嚴格小於 key 的元素個數。"""
    ans = 0
    while h is not None:
        if key <= h.key:
            h = h.left
        else:
            ans += size(h.left) + 1
            h = h.right
    return ans


def kth(h, k):
    """第 k 小（1-based）；越界回傳 -1。"""
    if k < 1 or k > size(h):
        return -1
    while h is not None:
        left = size(h.left)
        if k <= left:
            h = h.left
        elif k == left + 1:
            return h.key
        else:
            k -= left + 1
            h = h.right
    return -1


def check(h, lo, hi):
    """回傳 (是否合法, 黑高, 節點數)；同時驗證 BST 順序、size 與紅黑不變量。"""
    if h is None:
        return True, 1, 0
    if (lo is not None and h.key <= lo) or (hi is not None and h.key >= hi):
        return False, 0, 0
    if is_red(h) and (is_red(h.left) or is_red(h.right)):
        return False, 0, 0
    if h.size != 1 + size(h.left) + size(h.right):
        return False, 0, 0
    ok1, bh1, c1 = check(h.left, lo, h.key)
    ok2, bh2, c2 = check(h.right, h.key, hi)
    if not ok1 or not ok2 or bh1 != bh2:
        return False, 0, 0
    return True, bh1 + (0 if is_red(h) else 1), c1 + c2 + 1


class LLRB:
    """封裝根節點，保證根永遠是黑色。"""

    def __init__(self):
        self.root = None

    def insert(self, x):
        self.root = insert(self.root, x)
        self.root.red = False

    def delete(self, x):
        self.root = delete(self.root, x)
        if self.root is not None:
            self.root.red = False

    def search(self, x):
        return search(self.root, x)

    def rank(self, x):
        return rank_of(self.root, x)

    def kth(self, k):
        return kth(self.root, k)

    def valid(self):
        if self.root is None:
            return True
        if self.root.red:
            return False
        return check(self.root, None, None)[0]


class LCG:
    """自製亂數流，保證 Python / C++ 產生完全相同的操作序列。"""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def run_tests():
    rng = LCG(20261126)
    for trial in range(60):
        tree = LLRB()
        ref = []
        for _ in range(160):
            op = rng.next() % 5
            x = (rng.next() % 199) - 99
            got = None
            want = None
            if op == 0:                     # 插入
                tree.insert(x)
                if x not in ref:
                    insort(ref, x)
            elif op == 1:                   # 刪除
                tree.delete(x)
                p = bisect_left(ref, x)
                if p < len(ref) and ref[p] == x:
                    ref.pop(p)
            elif op == 2:                   # 查找
                got, want = tree.search(x), int(x in ref)
            elif op == 3:                   # 排名
                got, want = tree.rank(x), bisect_left(ref, x)
            else:                           # 第 k 小（含越界）
                k = (rng.next() % (len(ref) + 5)) + 1
                got = tree.kth(k)
                want = ref[k - 1] if 1 <= k <= len(ref) else -1
            assert got == want, (trial, op, x, got, want)
            assert tree.valid(), (trial, op, x, "紅黑不變量失敗")

    # 固定場景：由排序參考陣列直接給出期望值（不手算）
    tree = LLRB()
    ref = []
    for x in (5, 1, 9, 3, 7, 2, 8, 4, 6):
        tree.insert(x)
        insort(ref, x)
    for x in (5, 1, 99):
        tree.delete(x)
        p = bisect_left(ref, x)
        if p < len(ref) and ref[p] == x:
            ref.pop(p)
    assert [tree.kth(i) for i in range(1, len(ref) + 1)] == ref
    assert tree.rank(6) == bisect_left(ref, 6)
    assert tree.valid()


def parse_ints(text):
    """嚴格解析整數 token；遇到非整數即視為輸入結束。"""
    out = []
    for tok in text.split():
        t = tok
        if t[:1] in ("+", "-"):
            t = t[1:]
        if not t or not t.isdigit():
            break
        out.append(int(tok))
    return out


def run_io(data):
    nums = parse_ints(data)
    if not nums:
        return ""
    q = max(0, min(nums[0], 1000000))
    tree = LLRB()
    lines = []
    pos = 1
    for _ in range(q):
        if pos + 1 >= len(nums):
            break
        op, x = nums[pos], nums[pos + 1]
        pos += 2
        if op == 1:
            tree.insert(x)
        elif op == 2:
            tree.delete(x)
        elif op == 3:
            lines.append(str(tree.search(x)))
        elif op == 4:
            lines.append(str(tree.rank(x)))
        elif op == 5:
            lines.append(str(tree.kth(x)))
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    data = sys.stdin.read()
    if data.strip():
        out = run_io(data)
    else:
        run_tests()
        out = "all tests passed\n"
    # 直接寫位元組，避免 Windows 文字模式把 \n 變成 \r\n
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
