#!/usr/bin/env python3
"""B 樹（最小度 t=2，即 2-3-4 樹）。

支援 insert / erase / search / rank / kth（第 k 小，1-based），
並維護 size 欄位，因此順序統計與搜尋均為 O(log n)。
刪除完整實作 CLRS 的三種情況：前驅/後繼頂替、兄弟借鍵、合併後再刪。
內建隨機對拍以「有序陣列 + bisect」為真值，並逐步檢查 B 樹不變量
（鍵有序、子樹鍵數上下界、所有葉子同深度、size 守恆）。

若 stdin 有內容：讀 q 與 q 組 (op, x)：
  op=1 插入；op=2 刪除；op=3 查找；op=4 rank(x)；op=5 第 x 小
只有 op=3/4/5 輸出。若 stdin 為空：執行內建對拍並輸出 all tests passed。
"""

import sys
from bisect import bisect_left, insort

T = 2
MIN_KEYS = T - 1
MAX_KEYS = 2 * T - 1


class Node:
    __slots__ = ("keys", "children", "leaf", "size")

    def __init__(self, leaf=True):
        self.keys = []
        self.children = []
        self.leaf = leaf
        self.size = 0


def pull(t):
    """重算子樹鍵數：自身鍵數 + 所有子女子樹鍵數。"""
    t.size = len(t.keys) + sum(c.size for c in t.children)
    return t


def split_child(parent, i):
    """把已滿（2t-1 鍵）的子節點切成兩個 t-1 鍵節點，中間鍵上提。"""
    y = parent.children[i]
    z = Node(y.leaf)
    mid = T - 1
    median = y.keys[mid]
    z.keys = y.keys[mid + 1:]
    y.keys = y.keys[:mid]
    if not y.leaf:
        z.children = y.children[mid + 1:]
        y.children = y.children[:mid + 1]
    parent.keys.insert(i, median)
    parent.children.insert(i + 1, z)
    pull(y)
    pull(z)
    pull(parent)


def insert_non_full(t, k):
    if t.leaf:
        insort(t.keys, k)
        pull(t)
        return
    i = bisect_left(t.keys, k)
    if len(t.children[i].keys) == MAX_KEYS:
        split_child(t, i)
        if k > t.keys[i]:
            i += 1
    insert_non_full(t.children[i], k)
    pull(t)


def insert(root, k):
    if search(root, k):
        return root                 # 集合語意：重複鍵直接忽略
    if len(root.keys) == MAX_KEYS:
        new_root = Node(False)
        new_root.children.append(root)
        split_child(new_root, 0)
        insert_non_full(new_root, k)
        return pull(new_root)
    insert_non_full(root, k)
    return pull(root)


def get_pred(t):
    """左子樹最大鍵：一路走最右。"""
    while not t.leaf:
        t = t.children[-1]
    return t.keys[-1]


def get_succ(t):
    """右子樹最小鍵：一路走最左。"""
    while not t.leaf:
        t = t.children[0]
    return t.keys[0]


def merge(parent, i):
    """合併 children[i]、keys[i]、children[i+1] 成一個已滿子樹。"""
    left, right = parent.children[i], parent.children[i + 1]
    left.keys.append(parent.keys.pop(i))
    left.keys.extend(right.keys)
    if not right.leaf:
        left.children.extend(right.children)
    parent.children.pop(i + 1)
    pull(left)
    pull(parent)


def borrow_from_prev(parent, i):
    child, sib = parent.children[i], parent.children[i - 1]
    child.keys.insert(0, parent.keys[i - 1])
    parent.keys[i - 1] = sib.keys.pop()
    if not sib.leaf:
        child.children.insert(0, sib.children.pop())
    pull(sib)
    pull(child)
    pull(parent)


def borrow_from_next(parent, i):
    child, sib = parent.children[i], parent.children[i + 1]
    child.keys.append(parent.keys[i])
    parent.keys[i] = sib.keys.pop(0)
    if not sib.leaf:
        child.children.append(sib.children.pop(0))
    pull(sib)
    pull(child)
    pull(parent)


def fill(parent, i):
    """下降前確保 child[i] 至少有 t 個鍵，可借則借，否則合併。"""
    if i > 0 and len(parent.children[i - 1].keys) >= T:
        borrow_from_prev(parent, i)
    elif i + 1 < len(parent.children) and len(parent.children[i + 1].keys) >= T:
        borrow_from_next(parent, i)
    elif i + 1 < len(parent.children):
        merge(parent, i)
    else:
        merge(parent, i - 1)


def delete_from_internal(t, i, k):
    """刪除內部節點的鍵：前驅頂替、後繼頂替，或合併後下沉再刪。"""
    left, right = t.children[i], t.children[i + 1]
    if len(left.keys) >= T:
        pred = get_pred(left)
        t.keys[i] = pred
        erase(left, pred)
    elif len(right.keys) >= T:
        succ = get_succ(right)
        t.keys[i] = succ
        erase(right, succ)
    else:
        merge(t, i)
        erase(t.children[i], k)
    pull(t)


def erase(t, k):
    i = bisect_left(t.keys, k)
    if i < len(t.keys) and t.keys[i] == k:
        if t.leaf:
            t.keys.pop(i)
            pull(t)
        else:
            delete_from_internal(t, i, k)
            pull(t)
        return
    if t.leaf:
        return                    # 不存在，不改變結構
    if len(t.children[i].keys) == MIN_KEYS:
        fill(t, i)
        # 若填補時和「前一個兄弟」合併，父節點少一個鍵，原本的目標子樹
        # 向左挪一格；修正索引後再下降（與 CLRS 的 flag 判斷等價）。
        if i > len(t.keys):
            i -= 1
    erase(t.children[i], k)
    pull(t)


def erase_root(root, k):
    erase(root, k)
    if not root.keys:
        return root.children[0] if root.children else Node()
    return pull(root)


def search(t, k):
    i = bisect_left(t.keys, k)
    if i < len(t.keys) and t.keys[i] == k:
        return 1
    if t.leaf:
        return 0
    return search(t.children[i], k)


def rank_of(t, k):
    """嚴格小於 k 的鍵數。"""
    i = bisect_left(t.keys, k)
    total = 0
    if t.leaf:
        return i
    for j in range(i):
        total += t.children[j].size + 1
    return total + rank_of(t.children[i], k)


def kth(t, k):
    """第 k 小（1-based）；越界回 -1。"""
    if k < 1 or k > t.size:
        return -1
    for i, key in enumerate(t.keys):
        left = 0 if t.leaf else t.children[i].size
        if k <= left:
            return kth(t.children[i], k)
        if k == left + 1:
            return key
        k -= left + 1
    return kth(t.children[-1], k)


def valid(t, low, high, is_root, depth=None):
    """檢查 B 樹全部結構不變量；回傳葉子深度（None 代表失敗）。"""
    if not (0 <= len(t.keys) <= MAX_KEYS):
        return None
    if not is_root and len(t.keys) < MIN_KEYS:
        return None
    for i in range(1, len(t.keys)):
        if t.keys[i - 1] >= t.keys[i]:
            return None
    for key in t.keys:
        if low is not None and key <= low:
            return None
        if high is not None and key >= high:
            return None
    if t.leaf:
        if t.children:
            return None
        if t.size != len(t.keys):
            return None
        return 0 if depth is None else depth
    if len(t.children) != len(t.keys) + 1:
        return None
    if t.size != len(t.keys) + sum(c.size for c in t.children):
        return None
    bounds = [low] + list(t.keys) + [high]
    first = None
    for i, c in enumerate(t.children):
        d = valid(c, bounds[i], bounds[i + 1], False, depth)
        if d is None or (first is not None and d != first):
            return None
        first = d
    return first + 1


class LCG:
    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


def run_tests():
    rng = LCG(20261127)
    for trial in range(60):
        root, ref = Node(), []
        for step in range(220):
            op = rng.next() % 5
            x = (rng.next() % 121) - 60
            got = want = None
            if op == 0:
                root = insert(root, x)
                if x not in ref:
                    insort(ref, x)
            elif op == 1:
                root = erase_root(root, x)
                p = bisect_left(ref, x)
                if p < len(ref) and ref[p] == x:
                    ref.pop(p)
            elif op == 2:
                got, want = search(root, x), int(x in ref)
            elif op == 3:
                got, want = rank_of(root, x), bisect_left(ref, x)
            else:
                k = (rng.next() % (len(ref) + 5)) + 1
                got, want = kth(root, k), (ref[k - 1] if 1 <= k <= len(ref) else -1)
            assert got == want, (trial, step, op, x, got, want)
            assert root.size == len(ref), (trial, step, "size", root.size, len(ref))
            assert valid(root, None, None, True) is not None, (trial, step, "invariant")
            assert [kth(root, i) for i in range(1, root.size + 1)] == ref

    # 固定場景：期望值由有序陣列參考實作算出，不手算。
    root, ref = Node(), []
    for x in (5, 1, 9, 3, 7, 2, 8, 4, 6, 0, 10, 11):
        root = insert(root, x)
        insort(ref, x)
    for x in (5, 1, 9, 100):
        root = erase_root(root, x)
        p = bisect_left(ref, x)
        if p < len(ref) and ref[p] == x:
            ref.pop(p)
    assert [kth(root, i) for i in range(1, root.size + 1)] == ref
    assert rank_of(root, 6) == bisect_left(ref, 6)
    assert valid(root, None, None, True) is not None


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
    if not nums:
        return ""
    q = max(0, min(nums[0], 200000))
    root = Node()
    lines = []
    pos = 1
    for _ in range(q):
        if pos + 1 >= len(nums):
            break
        op, x = nums[pos], nums[pos + 1]
        pos += 2
        if op == 1:
            root = insert(root, x)
        elif op == 2:
            root = erase_root(root, x)
        elif op == 3:
            lines.append(str(search(root, x)))
        elif op == 4:
            lines.append(str(rank_of(root, x)))
        elif op == 5:
            lines.append(str(kth(root, x)))
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    data = sys.stdin.read()
    out = run_io(data) if data.strip() else (run_tests() or "all tests passed\n")
    sys.stdout.buffer.write(out.encode("ascii"))


if __name__ == "__main__":
    main()
