// 壓縮前綴樹 Radix Tree（compressed trie / PATRICIA trie）
// 每條邊存一整段字串；插入時分裂邊，刪除時合併邊。
// 與 solution.py 使用完全相同的 stdin/stdout 格式。

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <fcntl.h>
#include <iostream>
#include <io.h>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using namespace std;

static const int MAX_Q = 2000;
static const int MAX_LEN = 32;

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

struct Node {
    string label;
    map<char, Node*> children;
    bool terminal;
    long long cnt;
    Node() : label(""), terminal(false), cnt(0) {}
    explicit Node(const string& l) : label(l), terminal(false), cnt(0) {}
};

struct Found {
    bool ok;
    bool exact;
    Node* node;
    string acc;
    Found() : ok(false), exact(false), node(nullptr), acc("") {}
};

class RadixTree {
public:
    vector<Node*> pool;
    Node* root;
    long long size;

    RadixTree() : size(0) {
        root = newNode();
    }

    Node* newNode() {
        Node* p = new Node();
        pool.push_back(p);
        return p;
    }

    Node* newNode(const string& label) {
        Node* p = new Node(label);
        pool.push_back(p);
        return p;
    }

    Found findNode(const string& s) const {
        Node* node = root;
        size_t pos = 0;
        while (pos < s.size()) {
            auto it = node->children.find(s[pos]);
            if (it == node->children.end()) return Found();
            Node* nxt = it->second;
            const string& lab = nxt->label;
            size_t lim = min(lab.size(), s.size() - pos);
            size_t k = 0;
            while (k < lim && lab[k] == s[pos + k]) ++k;
            if (k < lim) return Found();
            if (k < lab.size()) {
                Found f;
                f.ok = true;
                f.exact = false;
                f.node = nxt;
                f.acc = s.substr(0, pos) + lab;
                return f;
            }
            pos += k;
            node = nxt;
        }
        Found f;
        f.ok = true;
        f.exact = true;
        f.node = node;
        f.acc = s;
        return f;
    }

    bool search(const string& s) const {
        Found f = findNode(s);
        return f.ok && f.exact && f.node->terminal;
    }

    long long countPrefix(const string& s) const {
        if (s.empty()) return size;
        Found f = findNode(s);
        return f.ok ? f.node->cnt : 0;
    }

    int insert(const string& s) {
        if (search(s)) return 0;
        Node* node = root;
        size_t pos = 0;
        while (pos < s.size()) {
            char ch = s[pos];
            auto it = node->children.find(ch);
            if (it == node->children.end()) {
                Node* leaf = newNode(s.substr(pos));
                leaf->cnt = 1;
                leaf->terminal = true;
                node->children[ch] = leaf;
                ++size;
                return 1;
            }
            Node* nxt = it->second;
            const string lab = nxt->label;  // 稍後會修改 nxt->label，先複製
            size_t lim = min(lab.size(), s.size() - pos);
            size_t k = 0;
            while (k < lim && lab[k] == s[pos + k]) ++k;
            if (k == lab.size()) {
                ++nxt->cnt;
                node = nxt;
                pos += k;
                continue;
            }
            Node* mid = newNode(lab.substr(0, k));
            mid->cnt = nxt->cnt + 1;
            nxt->label = lab.substr(k);
            mid->children[nxt->label[0]] = nxt;
            if (k == s.size() - pos) {
                mid->terminal = true;
            } else {
                Node* added = newNode(s.substr(pos + k));
                added->cnt = 1;
                added->terminal = true;
                mid->children[s[pos + k]] = added;
            }
            node->children[ch] = mid;
            ++size;
            return 1;
        }
        node->terminal = true;
        ++size;
        return 1;
    }

    int erase(const string& s) {
        if (!search(s)) return 0;
        vector<tuple<Node*, char, Node*>> path;
        Node* node = root;
        size_t pos = 0;
        while (pos < s.size()) {
            char ch = s[pos];
            Node* nxt = node->children[ch];
            path.push_back(make_tuple(node, ch, nxt));
            pos += nxt->label.size();
            node = nxt;
        }
        for (auto& t : path) --get<2>(t)->cnt;
        node->terminal = false;
        --size;
        for (auto it = path.rbegin(); it != path.rend(); ++it) {
            Node* parent = get<0>(*it);
            char ch = get<1>(*it);
            Node* v = get<2>(*it);
            if (v->cnt == 0) {
                parent->children.erase(ch);
            } else if (!v->terminal && v->children.size() == 1) {
                Node* only = v->children.begin()->second;
                v->label += only->label;
                v->terminal = only->terminal;
                v->children = only->children;
            }
        }
        return 1;
    }

    vector<string> collect(const string& prefix) const {
        Found f = findNode(prefix);
        vector<string> out;
        if (!f.ok) return out;
        vector<pair<Node*, string>> stk;
        stk.push_back(make_pair(f.node, f.acc));
        while (!stk.empty()) {
            Node* v = stk.back().first;
            string p = stk.back().second;
            stk.pop_back();
            if (v->terminal) out.push_back(p);
            for (const auto& kv : v->children) {
                stk.push_back(make_pair(kv.second, p + kv.second->label));
            }
        }
        sort(out.begin(), out.end());
        return out;
    }
};

static bool isInt(const string& t) {
    size_t i = 0;
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) ++i;
    if (i == t.size()) return false;
    for (; i < t.size(); ++i) {
        if (!isdigit(static_cast<unsigned char>(t[i]))) return false;
    }
    return true;
}

static long long clampLL(long long v, long long lo, long long hi) {
    if (v < lo) return lo;
    if (v > hi) return hi;
    return v;
}

static long long parseClamped(const string& t, long long lo, long long hi) {
    bool neg = (!t.empty() && t[0] == '-');
    size_t i = (!t.empty() && (t[0] == '-' || t[0] == '+')) ? 1 : 0;
    long long v = 0;
    for (; i < t.size(); ++i) {
        int d = t[i] - '0';
        if (v > (hi - d) / 10) return neg ? lo : hi;
        v = v * 10 + d;
    }
    return clampLL(neg ? -v : v, lo, hi);
}

static bool validWord(const string& w) {
    if (w.empty() || w.size() > MAX_LEN) return false;
    for (char c : w) {
        if (c < 'a' || c > 'z') return false;
    }
    return true;
}

static string runIO(const string& text) {
    vector<string> toks;
    stringstream ss(text);
    string tok;
    while (ss >> tok) toks.push_back(tok);
    size_t i = 0;
    if (i >= toks.size() || !isInt(toks[i])) return "";
    int q = static_cast<int>(parseClamped(toks[i++], 0, MAX_Q));
    RadixTree tree;
    ostringstream oss;
    for (int step = 0; step < q; ++step) {
        if (i >= toks.size()) break;
        string op = toks[i++];
        if (op != "I" && op != "F" && op != "P" && op != "D" && op != "L") break;
        if (i >= toks.size()) break;
        string word = toks[i++];
        if (!validWord(word)) break;
        if (op == "I") {
            oss << tree.insert(word) << '\n';
        } else if (op == "F") {
            oss << (tree.search(word) ? 1 : 0) << '\n';
        } else if (op == "P") {
            oss << tree.countPrefix(word) << '\n';
        } else if (op == "D") {
            oss << tree.erase(word) << '\n';
        } else {
            vector<string> ws = tree.collect(word);
            oss << ws.size();
            for (const string& w : ws) oss << ' ' << w;
            oss << '\n';
        }
    }
    return oss.str();
}

static string makeWord(LCG& rnd) {
    int n = 1 + static_cast<int>(rnd.next() % 8);
    const string alphabet = "abcde";
    string s;
    for (int i = 0; i < n; ++i) s += alphabet[rnd.next() % alphabet.size()];
    return s;
}

static void runTests() {
    RadixTree tree;
    set<string> ref;
    LCG rnd(20261130);
    const string ops = "IFPDL";

    auto check = [&](const string& w) {
        assert(tree.search(w) == (ref.count(w) != 0));
        long long wantP = 0;
        for (const string& x : ref) {
            if (x.size() >= w.size() && x.compare(0, w.size(), w) == 0) ++wantP;
        }
        assert(tree.countPrefix(w) == wantP);
        vector<string> wantC;
        for (const string& x : ref) {
            if (x.size() >= w.size() && x.compare(0, w.size(), w) == 0) wantC.push_back(x);
        }
        sort(wantC.begin(), wantC.end());
        assert(tree.collect(w) == wantC);
        assert(static_cast<long long>(tree.collect("").size()) == static_cast<long long>(ref.size()));
        assert(tree.size == static_cast<long long>(ref.size()));
    };

    const vector<pair<string, string>> fixed = {
        {"I", "romane"}, {"I", "romanus"}, {"I", "romulus"},
        {"I", "rubens"}, {"I", "ruber"}, {"I", "rubicon"},
        {"I", "rubicundus"}, {"D", "romulus"}, {"D", "rubens"},
        {"I", "romulus"}, {"D", "r"}
    };
    for (const auto& item : fixed) {
        const string& op = item.first;
        const string& w = item.second;
        int got = (op == "I") ? tree.insert(w) : tree.erase(w);
        int want = (op == "I") ? (ref.count(w) ? 0 : 1) : (ref.count(w) ? 1 : 0);
        assert(got == want);
        if (op == "I") ref.insert(w); else ref.erase(w);
        check(w);
    }

    for (int t = 0; t < 300; ++t) {
        string op(1, ops[rnd.next() % ops.size()]);
        string w = makeWord(rnd);
        if (op == "I") {
            int got = tree.insert(w);
            int want = ref.count(w) ? 0 : 1;
            assert(got == want);
            ref.insert(w);
        } else if (op == "D") {
            int got = tree.erase(w);
            int want = ref.count(w) ? 1 : 0;
            assert(got == want);
            ref.erase(w);
        } else if (op == "F") {
            assert((tree.search(w) ? 1 : 0) == (ref.count(w) ? 1 : 0));
        } else if (op == "P") {
            long long want = 0;
            for (const string& x : ref) {
                if (x.size() >= w.size() && x.compare(0, w.size(), w) == 0) ++want;
            }
            assert(tree.countPrefix(w) == want);
        } else {
            vector<string> want(ref.begin(), ref.end());
            vector<string> got;
            for (const string& x : ref) {
                if (x.size() >= w.size() && x.compare(0, w.size(), w) == 0) got.push_back(x);
            }
            sort(got.begin(), got.end());
            assert(tree.collect(w) == got);
        }
        check(w);
    }

    assert(!validWord(""));
    assert(!validWord("ABC"));
    assert(validWord(string(MAX_LEN, 'a')));
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    stringstream buffer;
    buffer << cin.rdbuf();
    string text = buffer.str();
    bool hasToken = false;
    for (char c : text) {
        if (!isspace(static_cast<unsigned char>(c))) { hasToken = true; break; }
    }
    if (hasToken) {
        cout << runIO(text);
    } else {
        runTests();
        cout << "all tests passed\n";
    }
    return 0;
}
