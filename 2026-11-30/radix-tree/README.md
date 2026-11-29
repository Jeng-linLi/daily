# Radix Tree 壓縮前綴樹

## 題意

維護一個**字串集合**，支援插入、精確查找、前綴計數、刪除，以及列出具有某前綴的所有字串。

普通 Trie 每條邊只有一個字元；Radix Tree 把「只有一個孩子的連續節點」壓成一條邊，邊上直接存一整段字串。插入 `romanus` 到已有 `romane` 的樹時，共用的 `roma` 保留，剩下的 `ne` / `nus` 分成兩條邊；刪除時反向合併，避免留下退化成鏈的節點。

## 思路

- 每個節點存：`label`（由父節點到本節點的字串片段）、`children`（首字元 → 子節點）、`terminal`（是否有字串恰在此結束）、`cnt`（子樹內字串數）。
- `insert(s)`：若 `s` 已存在直接回 `0`。沿著相符的邊走；遇到只共用部分前綴的邊就**分裂**成中間節點，並把新字串的剩餘部分接到中間節點下。
- `erase(s)`：先確認存在，沿路徑把 `cnt` 減一；由深到淺處理：子樹為空就摘掉；非終點且只剩一個孩子就把兩條邊**合併**。
- `count_prefix(s)`：`s` 可能落在某條邊的中間，這仍然是合法前綴；找到該邊的終點節點後直接回傳它的 `cnt`。
- `collect(s)`：從前綴所指節點 DFS，收集所有 `terminal` 節點，最後排序輸出。

內建測試同時維護一個有序集合當參考，對每個操作核對四種查詢，並檢查 `collect("")` 與集合完全一致；C++ 與 Python 使用同一組 LCG，測試序列相同。

## 複雜度

設 `L` 為字串長度，`K` 為前綴查詢命中的字串數。

| 操作 | 時間 | 說明 |
|---|---|---|
| insert / search / erase | O(L) | 不回溯、不壓縮路徑，單次只走一條鏈 |
| count_prefix | O(L) | 最壞比對到邊尾 |
| collect | O(L + K log K + 總輸出長度) | 需排序命中結果 |
| 空間 | O(Σ 字串長度) | 邊被共用，重複前綴只存一次 |

## 輸入輸出

stdin：

```text
q
op s
```

共 `q` 行操作；`op` 為 `I`（插入）、`F`（精確查找）、`P`（前綴計數）、`D`（刪除）、`L`（列出前綴命中）；`s` 是 1–32 位小寫英文字母。若某行格式不合法，視為輸入結束。

| 操作 | 輸出 |
|---|---|
| `I s` | `1` 表示新插入，`0` 表示已存在 |
| `D s` | `1` 表示成功刪除，`0` 表示不存在 |
| `F s` | `1` / `0` |
| `P s` | 整數個數 |
| `L s` | `k w1 w2 ... wk`（字典序；`k=0` 時只印 `0`） |

stdin 為空白時不讀輸入，執行內建隨機對拍並印出 `all tests passed`。

### 範例（已實跑）

輸入：

```text
12
I romane
I romanus
I romulus
P rom
F romane
L ru
D romulus
F romulus
P rom
L roma
I romulus
L rom
```

輸出：

```text
1
1
1
3
1
0
1
0
2
2 romane romanus
1
3 romane romanus romulus
```

## 驗證

```bash
python solution.py < /dev/null
g++ -std=c++17 -O2 -Wall solution.cpp -o radix.exe
radix.exe < /dev/null
```
