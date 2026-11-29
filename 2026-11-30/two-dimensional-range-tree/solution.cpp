// 二維區間樹 2D Range Tree：靜態點集的矩形和 / 計數 / 列舉
// 主樹按 x 排序，每個主樹節點附一棵依 y 排序的副樹（含權值前綴和）。
// 查詢 [x1,x2] × [y1,y2]：O(log² n) 求和 / 計數。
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

static const int MAX_N = 2000;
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

struct Point {
    int x, y, w, id;
    Point() : x(0), y(0), w(0), id(0) {}
    Point(int x_, int y_, int w_, int id_) : x(x_), y(y_), w(w_), id(id_) {}
};

struct QueryResult {
    long long sum;
    int cnt;
    vector<int> ids;
    QueryResult() : sum(0), cnt(0) {}
};

class RangeTree2D {
public:
    int n, treeSize;
    vector<Point> pts;
    vector<int> xs;
    vector<vector<Point>> buckets;
    vector<vector<int>> ys;
    vector<vector<long long>> pref;
    vector<int> xById, yById;

    explicit RangeTree2D(const vector<Point>& points) {
        n = static_cast<int>(points.size());
        pts = points;
        sort(pts.begin(), pts.end(), [](const Point& a, const Point& b) {
            if (a.x != b.x) return a.x < b.x;
            if (a.y != b.y) return a.y < b.y;
            return a.id < b.id;
        });
        xs.reserve(n);
        for (const Point& p : pts) xs.push_back(p.x);
        treeSize = 1;
        while (treeSize < n) treeSize <<= 1;
        buckets.assign(2 * treeSize, vector<Point>());
        for (int i = 0; i < n; ++i) buckets[treeSize + i].push_back(pts[i]);
        for (int node = treeSize - 1; node >= 1; --node) {
            vector<Point> cur = buckets[node << 1];
            const vector<Point>& right = buckets[node << 1 | 1];
            cur.insert(cur.end(), right.begin(), right.end());
            sort(cur.begin(), cur.end(), [](const Point& a, const Point& b) {
                if (a.y != b.y) return a.y < b.y;
                if (a.x != b.x) return a.x < b.x;
                return a.id < b.id;
            });
            buckets[node] = cur;
        }
        ys.assign(2 * treeSize, vector<int>());
        pref.assign(2 * treeSize, vector<long long>());
        for (int node = 1; node < 2 * treeSize; ++node) {
            ys[node].reserve(buckets[node].size());
            pref[node].reserve(buckets[node].size() + 1);
            pref[node].push_back(0);
            for (const Point& p : buckets[node]) {
                ys[node].push_back(p.y);
                pref[node].push_back(pref[node].back() + p.w);
            }
        }
        xById.assign(n, 0);
        yById.assign(n, 0);
        for (const Point& p : points) {
            xById[p.id] = p.x;
            yById[p.id] = p.y;
        }
    }

    QueryResult query(int x1, int y1, int x2, int y2, bool wantReport) const {
        if (x1 > x2) swap(x1, x2);
        if (y1 > y2) swap(y1, y2);
        QueryResult res;
        int l = static_cast<int>(lower_bound(xs.begin(), xs.end(), x1) - xs.begin());
        int r = static_cast<int>(upper_bound(xs.begin(), xs.end(), x2) - xs.begin());
        if (l >= r) return res;
        l += treeSize;
        r += treeSize;
        auto useNode = [&](int node) {
            int lo = static_cast<int>(lower_bound(ys[node].begin(), ys[node].end(), y1) - ys[node].begin());
            int hi = static_cast<int>(upper_bound(ys[node].begin(), ys[node].end(), y2) - ys[node].begin());
            res.cnt += hi - lo;
            res.sum += pref[node][hi] - pref[node][lo];
            if (wantReport) {
                for (int i = lo; i < hi; ++i) res.ids.push_back(buckets[node][i].id);
            }
        };
        while (l < r) {
            if (l & 1) useNode(l++);
            if (r & 1) useNode(--r);
            l >>= 1;
            r >>= 1;
        }
        if (wantReport) {
            sort(res.ids.begin(), res.ids.end(), [&](int a, int b) {
                if (xById[a] != xById[b]) return xById[a] < xById[b];
                if (yById[a] != yById[b]) return yById[a] < yById[b];
                return a < b;
            });
        }
        return res;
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
    int n = clampInt(raw, 0, MAX_N);
    vector<Point> points;
    points.reserve(n);
    for (int k = 0; k < n; ++k) {
        int x, y, w;
        if (!readInt(x) || !readInt(y) || !readInt(w)) return "";
        points.push_back(Point(x, y, w, k));
    }
    if (!readInt(raw)) return "";
    int q = clampInt(raw, 0, MAX_Q);
    RangeTree2D tree(points);
    ostringstream oss;
    for (int step = 0; step < q; ++step) {
        if (i >= toks.size()) break;
        string op = toks[i++];
        if (op != "Q" && op != "C" && op != "R") break;
        int x1, y1, x2, y2;
        if (!readInt(x1) || !readInt(y1) || !readInt(x2) || !readInt(y2)) break;
        if (op == "R") {
            QueryResult r = tree.query(x1, y1, x2, y2, true);
            oss << r.ids.size();
            for (int id : r.ids) oss << ' ' << id;
            oss << '\n';
        } else {
            QueryResult r = tree.query(x1, y1, x2, y2, false);
            oss << (op == "Q" ? r.sum : static_cast<long long>(r.cnt)) << '\n';
        }
    }
    return oss.str();
}

static QueryResult brute(const vector<Point>& pts, int x1, int y1, int x2, int y2) {
    if (x1 > x2) swap(x1, x2);
    if (y1 > y2) swap(y1, y2);
    QueryResult res;
    vector<int> hit;
    for (const Point& p : pts) {
        if (x1 <= p.x && p.x <= x2 && y1 <= p.y && p.y <= y2) {
            res.sum += p.w;
            ++res.cnt;
            hit.push_back(p.id);
        }
    }
    sort(hit.begin(), hit.end(), [&](int a, int b) {
        if (pts[a].x != pts[b].x) return pts[a].x < pts[b].x;
        if (pts[a].y != pts[b].y) return pts[a].y < pts[b].y;
        return a < b;
    });
    res.ids = hit;
    return res;
}

static void same(const QueryResult& a, const QueryResult& b) {
    assert(a.sum == b.sum);
    assert(a.cnt == b.cnt);
    assert(a.ids == b.ids);
}

static void runTests() {
    LCG rnd(20261130);
    for (int trial = 0; trial < 60; ++trial) {
        int n = static_cast<int>(rnd.next() % 31);
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            int x = static_cast<int>(rnd.next() % 21) - 10;
            int y = static_cast<int>(rnd.next() % 21) - 10;
            int w = static_cast<int>(rnd.next() % 21) - 10;
            pts.push_back(Point(x, y, w, i));
        }
        RangeTree2D tree(pts);
        for (int q = 0; q < 60; ++q) {
            int x1 = static_cast<int>(rnd.next() % 27) - 13;
            int y1 = static_cast<int>(rnd.next() % 27) - 13;
            int x2 = static_cast<int>(rnd.next() % 27) - 13;
            int y2 = static_cast<int>(rnd.next() % 27) - 13;
            same(tree.query(x1, y1, x2, y2, true), brute(pts, x1, y1, x2, y2));
        }
    }

    vector<Point> fixed = {
        Point(0, 0, 1, 0), Point(0, 0, -2, 1), Point(1, 1, 5, 2),
        Point(-3, 4, 7, 3), Point(1, 1, 3, 4)
    };
    RangeTree2D tree(fixed);
    const int cases[5][4] = {
        {1, 1, 1, 1}, {-10, -10, 10, 10}, {5, 5, -5, -5}, {0, 0, 1, 4}, {2, 2, 2, 2}
    };
    for (const auto& c : cases) same(tree.query(c[0], c[1], c[2], c[3], true), brute(fixed, c[0], c[1], c[2], c[3]));

    assert(parseClamped("+7", -LIMIT, LIMIT) == 7);
    assert(parseClamped("a", -LIMIT, LIMIT) == -LIMIT);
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
