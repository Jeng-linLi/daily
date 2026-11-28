// B 樹（最小度 t=2，即 2-3-4 樹）
// insert / erase / search / rank / kth 全部 O(log n)；size 欄位支援順序統計。
// 刪除含前驅後繼頂替、兄弟借鍵、合併後下沉三種情況。
// stdin 有內容：q 與 q 組 (op,x)，op=1/2/3/4/5 為插入/刪除/查找/rank/kth；
// stdin 空白：執行內建與有序陣列對拍（含不變量檢查）並輸出 all tests passed。
// 編譯：g++ -std=c++17 -O2 -Wall solution.cpp -o solution.exe

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdint>
#include <cctype>
#include <climits>
#include <cstdlib>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace std;

static const int T = 2;
static const int MIN_KEYS = T - 1;
static const int MAX_KEYS = 2 * T - 1;

struct Node;
static void eraseTree(Node *t, long long k);

struct Node {
    vector<long long> keys;
    vector<Node *> children;
    bool leaf;
    int size;
    Node() : leaf(true), size(0) {}
    explicit Node(bool lf) : leaf(lf), size(0) {}
};

static void pull(Node *t) {
    t->size = (int)t->keys.size();
    for (Node *c : t->children) t->size += c->size;
}

static void splitChild(Node *parent, int i) {
    Node *y = parent->children[i];
    Node *z = new Node(y->leaf);
    int mid = T - 1;
    long long median = y->keys[mid];
    z->keys.assign(y->keys.begin() + mid + 1, y->keys.end());
    y->keys.resize(mid);
    if (!y->leaf) {
        z->children.assign(y->children.begin() + mid + 1, y->children.end());
        y->children.resize(mid + 1);
    }
    parent->keys.insert(parent->keys.begin() + i, median);
    parent->children.insert(parent->children.begin() + i + 1, z);
    pull(y);
    pull(z);
    pull(parent);
}

static void insertNonFull(Node *t, long long k) {
    if (t->leaf) {
        t->keys.insert(lower_bound(t->keys.begin(), t->keys.end(), k), k);
        pull(t);
        return;
    }
    int i = (int)(lower_bound(t->keys.begin(), t->keys.end(), k) - t->keys.begin());
    if ((int)t->children[i]->keys.size() == MAX_KEYS) {
        splitChild(t, i);
        if (k > t->keys[i]) ++i;
    }
    insertNonFull(t->children[i], k);
    pull(t);
}

static int search(Node *t, long long k) {
    int i = (int)(lower_bound(t->keys.begin(), t->keys.end(), k) - t->keys.begin());
    if (i < (int)t->keys.size() && t->keys[i] == k) return 1;
    if (t->leaf) return 0;
    return search(t->children[i], k);
}

static Node *insertRoot(Node *root, long long k) {
    if (search(root, k)) return root;              // 集合語意：重複鍵忽略
    if ((int)root->keys.size() == MAX_KEYS) {
        Node *nr = new Node(false);
        nr->children.push_back(root);
        splitChild(nr, 0);
        insertNonFull(nr, k);
        pull(nr);
        return nr;
    }
    insertNonFull(root, k);
    pull(root);
    return root;
}

static long long getPred(Node *t) {
    while (!t->leaf) t = t->children.back();
    return t->keys.back();
}

static long long getSucc(Node *t) {
    while (!t->leaf) t = t->children.front();
    return t->keys.front();
}

static void mergeChildren(Node *parent, int i) {
    Node *left = parent->children[i], *right = parent->children[i + 1];
    left->keys.push_back(parent->keys[i]);
    parent->keys.erase(parent->keys.begin() + i);
    left->keys.insert(left->keys.end(), right->keys.begin(), right->keys.end());
    if (!right->leaf) left->children.insert(left->children.end(), right->children.begin(), right->children.end());
    parent->children.erase(parent->children.begin() + i + 1);
    pull(left);
    pull(parent);
}

static void borrowPrev(Node *parent, int i) {
    Node *child = parent->children[i], *sib = parent->children[i - 1];
    child->keys.insert(child->keys.begin(), parent->keys[i - 1]);
    parent->keys[i - 1] = sib->keys.back();
    sib->keys.pop_back();
    if (!sib->leaf) {
        child->children.insert(child->children.begin(), sib->children.back());
        sib->children.pop_back();
    }
    pull(sib);
    pull(child);
    pull(parent);
}

static void borrowNext(Node *parent, int i) {
    Node *child = parent->children[i], *sib = parent->children[i + 1];
    child->keys.push_back(parent->keys[i]);
    parent->keys[i] = sib->keys.front();
    sib->keys.erase(sib->keys.begin());
    if (!sib->leaf) {
        child->children.push_back(sib->children.front());
        sib->children.erase(sib->children.begin());
    }
    pull(sib);
    pull(child);
    pull(parent);
}

static void fill(Node *parent, int i) {
    if (i > 0 && (int)parent->children[i - 1]->keys.size() >= T) borrowPrev(parent, i);
    else if (i + 1 < (int)parent->children.size() && (int)parent->children[i + 1]->keys.size() >= T) borrowNext(parent, i);
    else if (i + 1 < (int)parent->children.size()) mergeChildren(parent, i);
    else mergeChildren(parent, i - 1);
}

static void deleteFromInternal(Node *t, int i, long long k) {
    Node *left = t->children[i], *right = t->children[i + 1];
    if ((int)left->keys.size() >= T) {
        long long pred = getPred(left);
        t->keys[i] = pred;
        eraseTree(left, pred);
    } else if ((int)right->keys.size() >= T) {
        long long succ = getSucc(right);
        t->keys[i] = succ;
        eraseTree(right, succ);
    } else {
        mergeChildren(t, i);
        eraseTree(t->children[i], k);
    }
    pull(t);
}

static void eraseTree(Node *t, long long k) {
    int i = (int)(lower_bound(t->keys.begin(), t->keys.end(), k) - t->keys.begin());
    if (i < (int)t->keys.size() && t->keys[i] == k) {
        if (t->leaf) t->keys.erase(t->keys.begin() + i);
        else deleteFromInternal(t, i, k);
        pull(t);
        return;
    }
    if (t->leaf) return;
    if ((int)t->children[i]->keys.size() == MIN_KEYS) {
        fill(t, i);
        // 和前一個兄弟合併時，父節點少一個鍵，目標子樹向左挪一格。
        if (i > (int)t->keys.size()) --i;
    }
    eraseTree(t->children[i], k);
    pull(t);
}

static Node *eraseRoot(Node *root, long long k) {
    eraseTree(root, k);
    if (root->keys.empty()) return root->children.empty() ? new Node() : root->children.front();
    pull(root);
    return root;
}

static int rankOf(Node *t, long long k) {
    int i = (int)(lower_bound(t->keys.begin(), t->keys.end(), k) - t->keys.begin());
    if (t->leaf) return i;
    int total = 0;
    for (int j = 0; j < i; ++j) total += t->children[j]->size + 1;
    return total + rankOf(t->children[i], k);
}

static long long kth(Node *t, long long k) {
    if (k < 1 || k > t->size) return -1;
    for (size_t i = 0; i < t->keys.size(); ++i) {
        int left = t->leaf ? 0 : t->children[i]->size;
        if (k <= left) return kth(t->children[i], k);
        if (k == left + 1) return t->keys[i];
        k -= left + 1;
    }
    return kth(t->children.back(), k);
}

// 回傳「此節點到葉子的高度」，不安全時回 -1；所有葉子高度必須相同。
static int valid(Node *t, long long low, long long high, bool hasLow, bool hasHigh, bool isRoot) {
    if ((int)t->keys.size() > MAX_KEYS || (!isRoot && (int)t->keys.size() < MIN_KEYS)) return -1;
    for (size_t i = 1; i < t->keys.size(); ++i) if (t->keys[i - 1] >= t->keys[i]) return -1;
    for (long long key : t->keys) {
        if (hasLow && key <= low) return -1;
        if (hasHigh && key >= high) return -1;
    }
    if (t->leaf) {
        if (!t->children.empty() || t->size != (int)t->keys.size()) return -1;
        return 0;
    }
    if ((int)t->children.size() != (int)t->keys.size() + 1) return -1;
    int expect = (int)t->keys.size();
    for (Node *c : t->children) expect += c->size;
    if (t->size != expect) return -1;
    int first = -1;
    for (size_t i = 0; i < t->children.size(); ++i) {
        bool hl = i > 0 || hasLow;
        bool hh = i + 1 < t->keys.size() || hasHigh;
        long long lo = hl ? (i == 0 ? low : t->keys[i - 1]) : 0;
        long long hi = hh ? (i == t->keys.size() ? high : t->keys[i]) : 0;
        int d = valid(t->children[i], lo, hi, hl, hh, false);
        if (d < 0 || (first >= 0 && d != first)) return -1;
        first = d;
    }
    return first + 1;
}

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

static void runTests() {
    LCG rng(20261127);
    for (int trial = 0; trial < 60; ++trial) {
        Node *root = new Node();
        vector<long long> ref;
        for (int step = 0; step < 220; ++step) {
            int op = (int)(rng.next() % 5);
            long long x = (long long)(rng.next() % 121) - 60;
            long long got = 0, want = 0;
            if (op == 0) {
                root = insertRoot(root, x);
                if (find(ref.begin(), ref.end(), x) == ref.end()) ref.insert(lower_bound(ref.begin(), ref.end(), x), x);
            } else if (op == 1) {
                root = eraseRoot(root, x);
                auto it = lower_bound(ref.begin(), ref.end(), x);
                if (it != ref.end() && *it == x) ref.erase(it);
            } else if (op == 2) {
                got = search(root, x);
                want = find(ref.begin(), ref.end(), x) != ref.end() ? 1 : 0;
            } else if (op == 3) {
                got = rankOf(root, x);
                want = lower_bound(ref.begin(), ref.end(), x) - ref.begin();
            } else {
                long long k = (long long)(rng.next() % (ref.size() + 5)) + 1;
                got = kth(root, k);
                want = (k >= 1 && k <= (long long)ref.size()) ? ref[k - 1] : -1;
            }
            if (got != want || root->size != (int)ref.size()) exit(1);
            if (valid(root, 0, 0, false, false, true) < 0) exit(1);
            for (size_t i = 0; i < ref.size(); ++i) if (kth(root, (long long)i + 1) != ref[i]) exit(1);
        }
    }
    Node *root = new Node();
    vector<long long> ref;
    const long long ins[] = {5, 1, 9, 3, 7, 2, 8, 4, 6, 0, 10, 11};
    const long long del[] = {5, 1, 9, 100};
    for (long long x : ins) {
        root = insertRoot(root, x);
        ref.insert(lower_bound(ref.begin(), ref.end(), x), x);
    }
    for (long long x : del) {
        root = eraseRoot(root, x);
        auto it = lower_bound(ref.begin(), ref.end(), x);
        if (it != ref.end() && *it == x) ref.erase(it);
    }
    for (size_t i = 0; i < ref.size(); ++i) if (kth(root, (long long)i + 1) != ref[i]) exit(1);
    if (rankOf(root, 6) != (int)(lower_bound(ref.begin(), ref.end(), 6) - ref.begin())) exit(1);
    if (valid(root, 0, 0, false, false, true) < 0) exit(1);
}

static bool strictInt(const string &tok, long long &val) {
    if (tok.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (tok[0] == '+' || tok[0] == '-') { neg = tok[0] == '-'; i = 1; }
    if (i == tok.size()) return false;
    unsigned long long v = 0;
    unsigned long long limit = neg ? 9223372036854775808ULL : 9223372036854775807ULL;
    for (; i < tok.size(); ++i) {
        if (!isdigit((unsigned char)tok[i])) return false;
        v = v * 10ULL + (unsigned)(tok[i] - '0');
        if (v > limit) return false;
    }
    if (neg) val = (v == 9223372036854775808ULL) ? LLONG_MIN : -(long long)v;
    else val = (long long)v;
    return true;
}

static vector<long long> parseInts(const string &data) {
    vector<long long> nums;
    size_t p = 0;
    while (p < data.size()) {
        while (p < data.size() && isspace((unsigned char)data[p])) ++p;
        size_t st = p;
        while (p < data.size() && !isspace((unsigned char)data[p])) ++p;
        if (st == p) break;
        long long v;
        if (!strictInt(data.substr(st, p - st), v)) break;
        nums.push_back(v);
    }
    return nums;
}

static string runIO(const string &data) {
    vector<long long> nums = parseInts(data);
    if (nums.empty()) return "";
    long long q = max<long long>(0, min(nums[0], 200000LL));
    Node *root = new Node();
    string out;
    size_t pos = 1;
    for (long long i = 0; i < q; ++i) {
        if (pos + 1 >= nums.size()) break;
        int op = (int)nums[pos];
        long long x = nums[pos + 1];
        pos += 2;
        if (op == 1) root = insertRoot(root, x);
        else if (op == 2) root = eraseRoot(root, x);
        else if (op == 3) out += to_string(search(root, x)) + "\n";
        else if (op == 4) out += to_string(rankOf(root, x)) + "\n";
        else if (op == 5) out += to_string(kth(root, x)) + "\n";
    }
    return out;
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    string data((istreambuf_iterator<char>(cin)), istreambuf_iterator<char>());
    bool hasToken = false;
    for (char c : data) if (!isspace((unsigned char)c)) { hasToken = true; break; }
    if (hasToken) cout << runIO(data);
    else { runTests(); cout << "all tests passed\n"; }
    return 0;
}
