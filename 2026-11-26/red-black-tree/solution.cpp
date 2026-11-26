// 左傾紅黑樹（Left-Leaning Red-Black Tree, LLRB）
// 插入 / 刪除 / 查找 / rank / kth 全部 O(log n)，以 size 欄位支援順序統計。
// stdin 有內容時讀 q 與 q 組 (op, x)，只有 op=3/4/5 輸出；
// stdin 空白時執行內建隨機對拍並輸出 all tests passed。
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

struct Node {
    int key;
    bool red;
    int size;
    Node *left, *right;
    explicit Node(int k) : key(k), red(true), size(1), left(nullptr), right(nullptr) {}
};

static bool isRed(Node *t) { return t != nullptr && t->red; }
static int sz(Node *t) { return t ? t->size : 0; }

static Node *pull(Node *t) {
    if (t) t->size = 1 + sz(t->left) + sz(t->right);
    return t;
}

//  rotateLeft: 把 h 的右子 x 提為新根，x 的左子 b 變成 h 的右子。
//  rotateRight 為鏡像操作。旋轉後必須重新計算 sub tree size。
static Node *rotateLeft(Node *h) {
    Node *x = h->right;
    h->right = x->left;
    x->left = h;
    x->red = h->red;
    h->red = true;
    pull(h);
    pull(x);
    return x;
}

static Node *rotateRight(Node *h) {
    Node *x = h->left;
    h->left = x->right;
    x->right = h;
    x->red = h->red;
    h->red = true;
    pull(h);
    pull(x);
    return x;
}

static void flipColors(Node *h) {
    h->red = !h->red;
    h->left->red = !h->left->red;
    h->right->red = !h->right->red;
}

static Node *fixUp(Node *h) {
    if (isRed(h->right) && !isRed(h->left)) h = rotateLeft(h);
    if (isRed(h->left) && isRed(h->left->left)) h = rotateRight(h);
    if (isRed(h->left) && isRed(h->right)) flipColors(h);
    return pull(h);
}

static Node *insert(Node *h, int key) {
    if (!h) return new Node(key);
    if (key < h->key) h->left = insert(h->left, key);
    else if (key > h->key) h->right = insert(h->right, key);
    else return h;                       // 重複鍵忽略
    return fixUp(h);
}

static Node *moveRedLeft(Node *h) {
    flipColors(h);
    if (isRed(h->right->left)) {
        h->right = rotateRight(h->right);
        h = rotateLeft(h);
        flipColors(h);
    }
    return h;
}

static Node *moveRedRight(Node *h) {
    flipColors(h);
    if (isRed(h->left->left)) {
        h = rotateRight(h);
        flipColors(h);
    }
    return h;
}

static int minKey(Node *h) {
    while (h->left) h = h->left;
    return h->key;
}

static Node *balance(Node *h) {
    if (isRed(h->right)) h = rotateLeft(h);
    if (isRed(h->left) && isRed(h->left->left)) h = rotateRight(h);
    if (isRed(h->left) && isRed(h->right)) flipColors(h);
    return pull(h);
}

static Node *deleteMin(Node *h) {
    if (!h->left) return nullptr;
    if (!isRed(h->left) && !isRed(h->left->left)) h = moveRedLeft(h);
    h->left = deleteMin(h->left);
    return balance(h);
}

static Node *erase(Node *h, int key) {
    if (!h) return nullptr;
    if (key < h->key) {
        if (!h->left) return h;          // 左子樹為空，key 不存在
        if (!isRed(h->left) && !isRed(h->left->left)) h = moveRedLeft(h);
        h->left = erase(h->left, key);
    } else {
        if (isRed(h->left)) h = rotateRight(h);
        if (key == h->key && !h->right) {
            delete h;
            return nullptr;
        }
        if (!h->right) return h;         // key 不存在
        if (!isRed(h->right) && !isRed(h->right->left)) h = moveRedRight(h);
        if (key == h->key) {
            h->key = minKey(h->right);
            h->right = deleteMin(h->right);
        } else {
            h->right = erase(h->right, key);
        }
    }
    return balance(h);
}

static int search(Node *h, int key) {
    while (h) {
        if (key < h->key) h = h->left;
        else if (key > h->key) h = h->right;
        else return 1;
    }
    return 0;
}

// 嚴格小於 key 的元素個數
static int rankOf(Node *h, int key) {
    int ans = 0;
    while (h) {
        if (key <= h->key) h = h->left;
        else {
            ans += sz(h->left) + 1;
            h = h->right;
        }
    }
    return ans;
}

// 第 k 小（1-based），越界回 -1
static int kth(Node *h, int k) {
    if (k < 1 || k > sz(h)) return -1;
    while (h) {
        int l = sz(h->left);
        if (k <= l) h = h->left;
        else if (k == l + 1) return h->key;
        else { k -= l + 1; h = h->right; }
    }
    return -1;
}

struct CheckRes { bool ok; int bh; int cnt; };

// 驗證 BST 順序、size 是否正確、無紅紅相連、各路徑黑高相同
static CheckRes check(Node *h, const int *lo, const int *hi) {
    if (!h) return {true, 1, 0};
    if ((lo && h->key <= *lo) || (hi && h->key >= *hi)) return {false, 0, 0};
    if (isRed(h) && (isRed(h->left) || isRed(h->right))) return {false, 0, 0};
    if (h->size != 1 + sz(h->left) + sz(h->right)) return {false, 0, 0};
    CheckRes a = check(h->left, lo, &h->key);
    CheckRes b = check(h->right, &h->key, hi);
    if (!a.ok || !b.ok || a.bh != b.bh) return {false, 0, 0};
    return {true, a.bh + (h->red ? 0 : 1), a.cnt + b.cnt + 1};
}

class LLRB {
public:
    Node *root = nullptr;

    void insert(int x) {
        root = ::insert(root, x);
        root->red = false;
    }
    void erase(int x) {
        root = ::erase(root, x);
        if (root) root->red = false;
    }
    bool valid() const {
        if (!root) return true;
        if (root->red) return false;
        return check(root, nullptr, nullptr).ok;
    }
};

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

static void runTests() {
    LCG rng(20261126ULL);
    for (int trial = 0; trial < 60; ++trial) {
        LLRB tree;
        vector<int> ref;
        for (int step = 0; step < 160; ++step) {
            int op = (int)(rng.next() % 5);
            int x = (int)(rng.next() % 199) - 99;
            int got = 0, want = 0;
            if (op == 0) {
                tree.insert(x);
                auto it = lower_bound(ref.begin(), ref.end(), x);
                if (it == ref.end() || *it != x) ref.insert(it, x);
            } else if (op == 1) {
                tree.erase(x);
                auto it = lower_bound(ref.begin(), ref.end(), x);
                if (it != ref.end() && *it == x) ref.erase(it);
            } else if (op == 2) {
                got = search(tree.root, x);
                want = binary_search(ref.begin(), ref.end(), x) ? 1 : 0;
            } else if (op == 3) {
                got = rankOf(tree.root, x);
                want = (int)(lower_bound(ref.begin(), ref.end(), x) - ref.begin());
            } else {
                int k = (int)(rng.next() % (ref.size() + 5)) + 1;
                got = kth(tree.root, k);
                want = (k >= 1 && k <= (int)ref.size()) ? ref[k - 1] : -1;
            }
            if (got != want) {
                cerr << "MISMATCH trial=" << trial << " step=" << step
                     << " op=" << op << " x=" << x << " got=" << got
                     << " want=" << want << "\n";
                exit(1);
            }
            if (!tree.valid()) {
                cerr << "INVARIANT FAIL trial=" << trial << " step=" << step
                     << " op=" << op << " x=" << x << "\n";
                exit(1);
            }
        }
    }

    LLRB tree;
    vector<int> ref;
    const int fixedIns[] = {5, 1, 9, 3, 7, 2, 8, 4, 6};
    for (int x : fixedIns) {
        tree.insert(x);
        ref.insert(lower_bound(ref.begin(), ref.end(), x), x);
    }
    for (int x : {5, 1, 99}) {
        tree.erase(x);
        auto it = lower_bound(ref.begin(), ref.end(), x);
        if (it != ref.end() && *it == x) ref.erase(it);
    }
    for (size_t i = 0; i < ref.size(); ++i) {
        if (kth(tree.root, (int)i + 1) != ref[i]) exit(1);
    }
    if (rankOf(tree.root, 6) != (int)(lower_bound(ref.begin(), ref.end(), 6) - ref.begin())) exit(1);
}

static bool strictInt(const string &tok, long long &val) {
    if (tok.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (tok[0] == '+' || tok[0] == '-') { neg = tok[0] == '-'; i = 1; }
    if (i == tok.size()) return false;
    unsigned long long v = 0;
    for (; i < tok.size(); ++i) {
        if (!isdigit((unsigned char)tok[i])) return false;
        v = v * 10ULL + (unsigned)(tok[i] - '0');
        if (v > 9223372036854775808ULL) return false;
    }
    if (neg) {
        if (v > 9223372036854775808ULL) return false;
        val = (v == 9223372036854775808ULL) ? LLONG_MIN : -(long long)v;
    } else {
        if (v > 9223372036854775807ULL) return false;
        val = (long long)v;
    }
    return true;
}

static string runIO(const string &data) {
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
    if (nums.empty()) return "";
    long long q = max<long long>(0, min(nums[0], 1000000LL));
    LLRB tree;
    string out;
    size_t pos = 1;
    for (long long i = 0; i < q; ++i) {
        if (pos + 1 >= nums.size()) break;
        int op = (int)nums[pos];
        int x = (int)nums[pos + 1];
        pos += 2;
        if (op == 1) tree.insert(x);
        else if (op == 2) tree.erase(x);
        else if (op == 3) out += to_string(search(tree.root, x)) + "\n";
        else if (op == 4) out += to_string(rankOf(tree.root, x)) + "\n";
        else if (op == 5) out += to_string(kth(tree.root, x)) + "\n";
    }
    return out;
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    string data((istreambuf_iterator<char>(cin)), istreambuf_iterator<char>());
    bool hasToken = false;
    for (char c : data) {
        if (!isspace((unsigned char)c)) { hasToken = true; break; }
    }
    if (hasToken) {
        string out = runIO(data);
        cout << out;
    } else {
        runTests();
        cout << "all tests passed\n";
    }
    return 0;
}
