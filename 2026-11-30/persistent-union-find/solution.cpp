// 完全持久化並查集 Full Persistent Union-Find
// parent[] / size[] 放進持久化線段樹，每次 union 只複製 O(log n) 個節點。
// find 不做路徑壓縮，靠 union-by-size 保證樹高 O(log n)。
// 與 solution.py 的 stdin/stdout 格式完全一致。

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <fcntl.h>
#include <iostream>
#include <io.h>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace std;

static const int MAX_Q = 2000;
static const int LIMIT = 1 << 30;

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

class PersistentUF {
public:
    int n;
    vector<int> lc, rc, par, sz;
    vector<int> verRoot, comp;

    explicit PersistentUF(int n_) : n(n_) {
        lc.push_back(0); rc.push_back(0); par.push_back(0); sz.push_back(0);
        verRoot.push_back(n > 0 ? build(0, n - 1) : 0);
        comp.push_back(n);
    }

    int versionCount() const { return static_cast<int>(verRoot.size()); }

private:
    int newNode(int src = 0) {
        lc.push_back(src ? lc[src] : 0);
        rc.push_back(src ? rc[src] : 0);
        par.push_back(src ? par[src] : 0);
        sz.push_back(src ? sz[src] : 0);
        return static_cast<int>(lc.size()) - 1;
    }

    int build(int l, int r) {
        int node = newNode();
        if (l == r) {
            par[node] = l;
            sz[node] = 1;
        } else {
            int m = l + (r - l) / 2;
            lc[node] = build(l, m);
            rc[node] = build(m + 1, r);
        }
        return node;
    }

    int update(int prev, int l, int r, int pos, int newPar, int newSz) {
        int node = newNode(prev);
        if (l == r) {
            par[node] = newPar;
            sz[node] = newSz;
        } else {
            int m = l + (r - l) / 2;
            if (pos <= m) {
                lc[node] = update(lc[prev], l, m, pos, newPar, newSz);
                rc[node] = rc[prev];
            } else {
                lc[node] = lc[prev];
                rc[node] = update(rc[prev], m + 1, r, pos, newPar, newSz);
            }
        }
        return node;
    }

    pair<int, int> getNode(int node, int l, int r, int pos) const {
        if (node == 0) return make_pair(0, 0);
        if (l == r) return make_pair(par[node], sz[node]);
        int m = l + (r - l) / 2;
        if (pos <= m) return getNode(lc[node], l, m, pos);
        return getNode(rc[node], m + 1, r, pos);
    }

public:
    pair<int, int> get(int t, int x) const {
        if (t < 0 || t >= versionCount() || x < 0 || x >= n) return make_pair(0, 0);
        return getNode(verRoot[t], 0, n - 1, x);
    }

    int find(int t, int x) const {
        if (t < 0 || t >= versionCount() || x < 0 || x >= n) return -1;
        int cur = x;
        int steps = 0;
        while (true) {
            pair<int, int> v = getNode(verRoot[t], 0, n - 1, cur);
            int p = v.first;
            if (p == cur) return cur;
            cur = p;
            ++steps;
            if (steps > n + 2) return -1;
        }
    }

    int unite(int a, int b) {
        if (a < 0 || a >= n || b < 0 || b >= n) return -1;
        int t = versionCount() - 1;
        int ra = find(t, a);
        int rb = find(t, b);
        int newRoot = verRoot[t];
        int newComp = comp[t];
        if (ra != rb) {
            int sa = getNode(verRoot[t], 0, n - 1, ra).second;
            int sb = getNode(verRoot[t], 0, n - 1, rb).second;
            if (sa < sb) { swap(ra, rb); swap(sa, sb); }
            newRoot = update(newRoot, 0, n - 1, ra, rb, sa + sb);
            newRoot = update(newRoot, 0, n - 1, rb, rb, sa + sb);
            --newComp;
        }
        verRoot.push_back(newRoot);
        comp.push_back(newComp);
        return versionCount() - 1;
    }

    int connected(int a, int b, int t) const {
        int ra = find(t, a);
        int rb = find(t, b);
        if (ra < 0 || rb < 0) return -1;
        return ra == rb ? 1 : 0;
    }

    int componentSize(int a, int t) const {
        int ra = find(t, a);
        if (ra < 0) return -1;
        return getNode(verRoot[t], 0, n - 1, ra).second;
    }

    int components(int t) const {
        if (t < 0 || t >= static_cast<int>(comp.size())) return -1;
        return comp[t];
    }
};

class BruteUF {
public:
    int n;
    vector<vector<int>> par, sz;
    vector<int> comp;

    explicit BruteUF(int n_) : n(n_) {
        par.push_back(vector<int>(n));
        sz.push_back(vector<int>(n, 1));
        comp.push_back(n);
        for (int i = 0; i < n; ++i) par[0][i] = i;
    }

    static int findIn(const vector<int>& p, int x) {
        while (p[x] != x) x = p[x];
        return x;
    }

    int unite(int a, int b) {
        if (a < 0 || a >= n || b < 0 || b >= n) return -1;
        int t = static_cast<int>(par.size()) - 1;
        vector<int> p = par[t];
        vector<int> s = sz[t];
        int ra = findIn(p, a);
        int rb = findIn(p, b);
        int c = comp[t];
        if (ra != rb) {
            if (s[ra] < s[rb]) swap(ra, rb);
            p[ra] = rb;
            s[rb] += s[ra];
            --c;
        }
        par.push_back(p);
        sz.push_back(s);
        comp.push_back(c);
        return static_cast<int>(par.size()) - 1;
    }

    int find(int t, int a) const {
        if (t < 0 || t >= static_cast<int>(par.size()) || a < 0 || a >= n) return -1;
        return findIn(par[t], a);
    }

    int connected(int a, int b, int t) const {
        if (t < 0 || t >= static_cast<int>(par.size())) return -1;
        int ra = find(t, a);
        int rb = find(t, b);
        if (ra < 0 || rb < 0) return -1;
        return ra == rb ? 1 : 0;
    }

    int componentSize(int a, int t) const {
        int ra = find(t, a);
        if (ra < 0) return -1;
        return sz[t][ra];
    }

    int components(int t) const {
        if (t < 0 || t >= static_cast<int>(comp.size())) return -1;
        return comp[t];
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

static int clampInt(long long v, long long lo, long long hi) {
    if (v < lo) return static_cast<int>(lo);
    if (v > hi) return static_cast<int>(hi);
    return static_cast<int>(v);
}

static int parseClamped(const string& t, long long lo, long long hi) {
    if (!isInt(t)) return static_cast<int>(lo);
    bool neg = (!t.empty() && t[0] == '-');
    size_t i = (!t.empty() && (t[0] == '-' || t[0] == '+')) ? 1 : 0;
    long long v = 0;
    for (; i < t.size(); ++i) {
        int d = t[i] - '0';
        if (v > (hi - d) / 10) return static_cast<int>(neg ? lo : hi);
        v = v * 10 + d;
    }
    return clampInt(neg ? -v : v, lo, hi);
}

static string runIO(const string& text) {
    vector<string> toks;
    stringstream ss(text);
    string tok;
    while (ss >> tok) toks.push_back(tok);
    size_t i = 0;
    int raw = 0;
    auto readInt = [&](int& out) -> bool {
        if (i >= toks.size() || !isInt(toks[i])) return false;
        out = parseClamped(toks[i++], -LIMIT, LIMIT);
        return true;
    };
    if (!readInt(raw)) return "";
    int n = clampInt(raw, 0, MAX_Q);
    if (!readInt(raw)) return "";
    int q = clampInt(raw, 0, MAX_Q);
    PersistentUF uf(n);
    ostringstream oss;
    int a = 0, b = 0, t = 0;
    for (int step = 0; step < q; ++step) {
        if (i >= toks.size()) break;
        string op = toks[i++];
        if (op == "U") {
            if (!readInt(a) || !readInt(b)) break;
            oss << uf.unite(a, b) << '\n';
        } else if (op == "F") {
            if (!readInt(a) || !readInt(t)) break;
            oss << uf.find(t, a) << '\n';
        } else if (op == "C") {
            if (!readInt(a) || !readInt(b) || !readInt(t)) break;
            oss << uf.connected(a, b, t) << '\n';
        } else if (op == "Z") {
            if (!readInt(a) || !readInt(t)) break;
            oss << uf.componentSize(a, t) << '\n';
        } else if (op == "S") {
            if (!readInt(t)) break;
            oss << uf.components(t) << '\n';
        } else {
            break;
        }
    }
    return oss.str();
}

static void runTests() {
    const int ns[] = {0, 1, 2, 7, 25};
    for (int n : ns) {
        PersistentUF uf(n);
        BruteUF bf(n);
        LCG rnd(20261130ULL + static_cast<uint64_t>(n));
        const string ops = "UFCZS";

        auto checkAll = [&](int vt) {
            assert(uf.versionCount() == static_cast<int>(bf.par.size()));
            assert(uf.components(vt) == bf.components(vt));
            for (int x = 0; x < n; ++x) {
                assert(uf.find(vt, x) == bf.find(vt, x));
                assert(uf.componentSize(x, vt) == bf.componentSize(x, vt));
                for (int y = 0; y < n; ++y) {
                    assert(uf.connected(x, y, vt) == bf.connected(x, y, vt));
                }
            }
        };

        checkAll(0);
        for (int step = 0; step < 200; ++step) {
            string op(1, ops[rnd.next() % ops.size()]);
            int a = n ? (static_cast<int>(rnd.next() % (n + 3)) - 1) : (static_cast<int>(rnd.next() % 3) - 1);
            int b = n ? (static_cast<int>(rnd.next() % (n + 3)) - 1) : (static_cast<int>(rnd.next() % 3) - 1);
            int t = static_cast<int>(rnd.next() % (uf.versionCount() + 2)) - 1;
            if (op == "U") {
                assert(uf.unite(a, b) == bf.unite(a, b));
            } else if (op == "F") {
                assert(uf.find(t, a) == bf.find(t, a));
            } else if (op == "C") {
                assert(uf.connected(a, b, t) == bf.connected(a, b, t));
            } else if (op == "Z") {
                assert(uf.componentSize(a, t) == bf.componentSize(a, t));
            } else {
                assert(uf.components(t) == bf.components(t));
            }
            if (step % 20 == 0) {
                for (int vt = 0; vt < uf.versionCount(); ++vt) checkAll(vt);
            }
        }
        assert(uf.find(-1, 0) == bf.find(-1, 0));
        assert(uf.find(uf.versionCount(), 0) == bf.find(static_cast<int>(bf.par.size()), 0));
        assert(uf.connected(-1, -1, -1) == bf.connected(-1, -1, -1));
        assert(uf.components(-1) == bf.components(-1));
    }
    assert(parseClamped("+12", -LIMIT, LIMIT) == 12);
    assert(parseClamped("99999999999999999999", -LIMIT, LIMIT) == LIMIT);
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
