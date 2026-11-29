#!/usr/bin/env python3
"""壓縮前綴樹 Radix Tree（又稱 compressed trie / PATRICIA trie）。

普通 Trie 每條邊只存一個字元；Radix Tree 把只有一個孩子的連續節點
壓成一條邊，邊上存放一整段字串。插入時若新字串與既有邊只共用部分前綴，
就把該邊「分裂」出一個中間節點；刪除時反向做「合併」，保證樹始終壓縮。

stdin 格式：
  q
  op s      （共 q 行，op ∈ {I, F, P, D, L}，s 為 1..32 位小寫英文字母）
I s：插入，回傳 1（新插入）或 0（已存在）
F s：是否存在完全相同的字串，回傳 1/0
P s：有多少字串以 s 為前綴
D s：刪除，回傳 1（成功）或 0（不存在）
L s：列出以 s 為前綴的全部字串（字典序），格式為「k w1 w2 ... wk」，k=0 時只印 0

stdin 空白時執行內建隨機對拍（直接拿有序集合當參考），輸出 all tests passed。
"""

import re
import sys

MAX_Q = 2000
MAX_LEN = 32
INT_RE = re.compile(r"^[+-]?[0-9]+$")


class LCG:
    """自製線性同餘亂數，與 C++ 版共用常數，確保兩邊測試序列一致。"""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.s >> 17


class Node:
    __slots__ = ("label", "children", "terminal", "cnt")

    def __init__(self, label=""):
        self.label = label          # 從父節點到本節點的字串片段
        self.children = {}          # 首字元 -> 子節點
        self.terminal = False       # 是否有一個字串正好在此結束
        self.cnt = 0                # 本子樹內的字串總數


class RadixTree:
    def __init__(self):
        self.root = Node()
        self.size = 0

    def _find_node(self, s):
        """回傳 (節點, 是否恰好落在節點上, 節點代表的完整前綴)。

        s 可能是某條邊標籤的「真前綴」：此時也屬於合法前綴查詢，
        只是不存在以 s 結尾的明確節點，exact=False。
        """
        node = self.root
        pos = 0
        while pos < len(s):
            nxt = node.children.get(s[pos])
            if nxt is None:
                return None
            lab = nxt.label
            lim = min(len(lab), len(s) - pos)
            k = 0
            while k < lim and lab[k] == s[pos + k]:
                k += 1
            if k < lim:
                return None
            if k < len(lab):
                # s 在邊的中間結束：整條邊的子樹都共用此前綴
                return (nxt, False, s[:pos] + lab)
            pos += k
            node = nxt
        return (node, True, s)

    def search(self, s):
        found = self._find_node(s)
        return bool(found is not None and found[1] and found[0].terminal)

    def count_prefix(self, s):
        if s == "":
            return self.size
        found = self._find_node(s)
        return found[0].cnt if found is not None else 0

    def insert(self, s):
        if self.search(s):
            return 0
        node = self.root
        pos = 0
        while pos < len(s):
            ch = s[pos]
            nxt = node.children.get(ch)
            if nxt is None:
                leaf = Node(s[pos:])
                leaf.cnt = 1
                leaf.terminal = True
                node.children[ch] = leaf
                self.size += 1
                return 1
            lab = nxt.label
            lim = min(len(lab), len(s) - pos)
            k = 0
            while k < lim and lab[k] == s[pos + k]:
                k += 1
            if k == len(lab):
                # 整條邊都吻合，繼續往下走；沿路子樹計數 +1
                nxt.cnt += 1
                node = nxt
                pos += k
                continue
            # 只吻合前 k 個字元：分裂這條邊
            mid = Node(lab[:k])
            mid.cnt = nxt.cnt + 1
            nxt.label = lab[k:]
            mid.children[nxt.label[0]] = nxt
            if k == len(s) - pos:
                mid.terminal = True
            else:
                added = Node(s[pos + k:])
                added.cnt = 1
                added.terminal = True
                mid.children[s[pos + k]] = added
            node.children[ch] = mid
            self.size += 1
            return 1
        # s 正好在某個既有節點結束
        node.terminal = True
        self.size += 1
        return 1

    def erase(self, s):
        if not self.search(s):
            return 0
        path = []
        node = self.root
        pos = 0
        while pos < len(s):
            ch = s[pos]
            nxt = node.children[ch]
            path.append((node, ch, nxt))
            pos += len(nxt.label)
            node = nxt
        for _, _, v in path:
            v.cnt -= 1
        node.terminal = False
        self.size -= 1
        # 由最深處往上收回：cnt=0 直接摘掉；非終點且只剩一個孩子就合併邊
        for parent, ch, v in reversed(path):
            if v.cnt == 0:
                del parent.children[ch]
            elif not v.terminal and len(v.children) == 1:
                only = next(iter(v.children.values()))
                v.label += only.label
                v.terminal = only.terminal
                v.children = only.children
        return 1

    def collect(self, prefix=""):
        found = self._find_node(prefix)
        if found is None:
            return []
        node = found[0]
        out = []
        stack = [(node, found[2])]
        while stack:
            v, p = stack.pop()
            if v.terminal:
                out.append(p)
            for ch in sorted(v.children):
                c = v.children[ch]
                stack.append((c, p + c.label))
        out.sort()
        return out


def valid_word(tok):
    return 1 <= len(tok) <= MAX_LEN and all("a" <= c <= "z" for c in tok)


def run_io(text):
    toks = text.split()
    i = 0
    if i >= len(toks) or not INT_RE.match(toks[i]):
        return ""
    q = int(toks[i])
    i += 1
    q = max(0, min(q, MAX_Q))
    tree = RadixTree()
    out = []
    for _ in range(q):
        if i >= len(toks):
            break
        op = toks[i]
        i += 1
        if op not in ("I", "F", "P", "D", "L"):
            break
        if i >= len(toks):
            break
        word = toks[i]
        i += 1
        if not valid_word(word):
            break
        if op == "I":
            out.append(str(tree.insert(word)))
        elif op == "F":
            out.append(str(1 if tree.search(word) else 0))
        elif op == "P":
            out.append(str(tree.count_prefix(word)))
        elif op == "D":
            out.append(str(tree.erase(word)))
        else:
            ws = tree.collect(word)
            parts = [str(len(ws))] + ws
            out.append(" ".join(parts))
    return "\n".join(out) + ("\n" if out else "")


def make_word(rnd):
    n = 1 + (rnd.next() % 8)
    alphabet = "abcde"
    return "".join(alphabet[rnd.next() % len(alphabet)] for _ in range(n))


def run_tests():
    tree = RadixTree()
    ref = set()
    rnd = LCG(20261130)
    ops = "IFPDL"

    def check(w):
        assert tree.search(w) == (w in ref)
        assert tree.count_prefix(w) == sum(1 for x in ref if x.startswith(w))
        ws = tree.collect(w)
        assert ws == sorted(x for x in ref if x.startswith(w))
        assert len(tree.collect("")) == len(ref) == tree.size

    # 固定情境：前綴包含、分裂、刪除合併都用參考集合即時算期望值
    for op, w in [("I", "romane"), ("I", "romanus"), ("I", "romulus"),
                  ("I", "rubens"), ("I", "ruber"), ("I", "rubicon"),
                  ("I", "rubicundus"), ("D", "romulus"), ("D", "rubens"),
                  ("I", "romulus"), ("D", "r")]:
        got = {"I": tree.insert, "D": tree.erase}[op](w)
        want = 1 if (op == "I" and w not in ref) or (op == "D" and w in ref) else 0
        assert got == want
        if op == "I":
            ref.add(w)
        else:
            ref.discard(w)
        check(w)

    for t in range(300):
        op = ops[rnd.next() % len(ops)]
        w = make_word(rnd)
        if op == "I":
            got = tree.insert(w)
            want = 1 if w not in ref else 0
            ref.add(w)
        elif op == "D":
            got = tree.erase(w)
            want = 1 if w in ref else 0
            ref.discard(w)
        elif op == "F":
            got = 1 if tree.search(w) else 0
            want = 1 if w in ref else 0
        elif op == "P":
            got = tree.count_prefix(w)
            want = sum(1 for x in ref if x.startswith(w))
        else:
            got = tree.collect(w)
            want = sorted(x for x in ref if x.startswith(w))
        assert got == want, (t, op, w, got, want)
        check(w)

    assert tree.collect("") == sorted(ref)
    assert not valid_word("")
    assert not valid_word("ABC")
    assert valid_word("a" * MAX_LEN)


def main():
    data = sys.stdin.read()
    if data.strip():
        sys.stdout.buffer.write(run_io(data).encode("latin-1"))
    else:
        run_tests()
        sys.stdout.buffer.write(b"all tests passed\n")


if __name__ == "__main__":
    main()
