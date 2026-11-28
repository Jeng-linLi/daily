// Delaunay 三角剖分（Bowyer–Watson 增量演算法，精確整數 incircle 判定）
// 每個新點：刪除所有外接圓嚴格包含它的三角形，boundary 邊與新點重連。
// 內建以 O(n^4) 空圓枚舉、凸包面積、邊使用次數三套方法互拍。
// stdin：n 與 n 個整數座標點，輸出三角形數及端點（1-based、字典序）；
// stdin 空白：執行內建對拍並輸出 all tests passed。
// 編譯：g++ -std=c++17 -O2 -Wall solution.cpp -o solution.exe

#include <iostream>
#include <vector>
#include <string>
#include <array>
#include <set>
#include <map>
#include <utility>
#include <algorithm>
#include <cstdint>
#include <cctype>
#include <cstdlib>
#include <climits>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace std;

static const int MAX_N = 200;
static const long long MAX_COORD = 1000000;

struct Pt {
    long long x, y;
    bool operator<(const Pt &o) const { return x != o.x ? x < o.x : y < o.y; }
    bool operator==(const Pt &o) const { return x == o.x && y == o.y; }
};

typedef array<int, 3> Tri;

static long long orient(const Pt &a, const Pt &b, const Pt &c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

// a,b,c 需逆時針；det > 0 表示 d 在外接圓內。用 __int128 防溢位。
static __int128 incircle(const Pt &a, const Pt &b, const Pt &c, const Pt &d) {
    __int128 ax = (__int128)a.x - d.x, ay = (__int128)a.y - d.y;
    __int128 bx = (__int128)b.x - d.x, by = (__int128)b.y - d.y;
    __int128 cx = (__int128)c.x - d.x, cy = (__int128)c.y - d.y;
    return (ax * ax + ay * ay) * (bx * cy - by * cx)
         - (bx * bx + by * by) * (ax * cy - ay * cx)
         + (cx * cx + cy * cy) * (ax * by - ay * bx);
}

static bool ccw(const vector<Pt> &p, int a, int b, int c, Tri &out) {
    long long o = orient(p[a], p[b], p[c]);
    if (o == 0) return false;
    if (o < 0) swap(b, c);
    out = Tri{{a, b, c}};
    return true;
}

static bool allCollinear(const vector<Pt> &pts) {
    if (pts.size() < 3) return true;
    for (size_t i = 2; i < pts.size(); ++i)
        if (orient(pts[0], pts[1], pts[i]) != 0) return false;
    return true;
}

// 回傳 -1 代表有重複點；否則回傳字典序三角陣列。
static int delaunay(const vector<Pt> &pts, vector<Tri> &result) {
    int n = (int)pts.size();
    set<Pt> uniq(pts.begin(), pts.end());
    if ((int)uniq.size() != n) return -1;
    result.clear();
    if (n < 3 || allCollinear(pts)) return 0;
    long long m = 0;
    for (const Pt &q : pts) m = max(m, max(llabs(q.x), llabs(q.y)));
    long long s = 100 * (m + 1);
    vector<Pt> p = pts;
    p.push_back(Pt{0, 3 * s});
    p.push_back(Pt{-3 * s, -3 * s});
    p.push_back(Pt{3 * s, -3 * s});
    vector<Tri> tris;
    Tri super;
    ccw(p, n, n + 1, n + 2, super);
    tris.push_back(super);
    for (int i = 0; i < n; ++i) {
        vector<int> bad;
        for (size_t k = 0; k < tris.size(); ++k) {
            const Tri &t = tris[k];
            if (incircle(p[t[0]], p[t[1]], p[t[2]], p[i]) > 0) bad.push_back((int)k);
        }
        map<pair<int, int>, int> edges;
        for (int k : bad) {
            const Tri &t = tris[k];
            int v[3] = {t[0], t[1], t[2]};
            for (int e = 0; e < 3; ++e) {
                int u = v[e], w = v[(e + 1) % 3];
                edges[{min(u, w), max(u, w)}]++;
            }
        }
        set<int> badSet(bad.begin(), bad.end());
        vector<Tri> next;
        for (size_t k = 0; k < tris.size(); ++k) if (!badSet.count((int)k)) next.push_back(tris[k]);
        for (const auto &kv : edges) {
            if (kv.second != 1) continue;
            Tri t;
            if (ccw(p, kv.first.first, kv.first.second, i, t)) next.push_back(t);
        }
        tris.swap(next);
    }
    set<Tri> out;
    for (const Tri &t : tris) {
        if (max(t[0], max(t[1], t[2])) < n) {
            Tri srt = t;
            sort(srt.begin(), srt.end());
            out.insert(srt);
        }
    }
    result.assign(out.begin(), out.end());
    return (int)result.size();
}

static vector<Tri> bruteDelaunay(const vector<Pt> &pts) {
    int n = (int)pts.size();
    vector<Tri> out;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) for (int k = j + 1; k < n; ++k) {
        Pt a = pts[i], b = pts[j], c = pts[k];
        long long o = orient(a, b, c);
        if (o == 0) continue;
        if (o < 0) swap(b, c);
        bool ok = true;
        for (int d = 0; d < n; ++d) {
            if (d == i || d == j || d == k) continue;
            if (incircle(a, b, c, pts[d]) > 0) { ok = false; break; }
        }
        if (ok) out.push_back(Tri{{i, j, k}});
    }
    sort(out.begin(), out.end());
    return out;
}

static vector<Pt> convexHull(vector<Pt> p) {
    sort(p.begin(), p.end());
    p.erase(unique(p.begin(), p.end()), p.end());
    if (p.size() < 3) return p;
    vector<Pt> lower, upper;
    for (const Pt &q : p) {
        while (lower.size() >= 2 && orient(lower[lower.size() - 2], lower.back(), q) <= 0) lower.pop_back();
        lower.push_back(q);
    }
    for (auto it = p.rbegin(); it != p.rend(); ++it) {
        while (upper.size() >= 2 && orient(upper[upper.size() - 2], upper.back(), *it) <= 0) upper.pop_back();
        upper.push_back(*it);
    }
    lower.pop_back();
    upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());
    return lower;
}

static long long hullArea2(const vector<Pt> &pts) {
    vector<Pt> h = convexHull(pts);
    if (h.size() < 3) return 0;
    long long s = 0;
    for (size_t i = 0; i < h.size(); ++i) {
        const Pt &a = h[i], &b = h[(i + 1) % h.size()];
        s += a.x * b.y - a.y * b.x;
    }
    return llabs(s);
}

static bool generalPosition(const vector<Pt> &pts) {
    int n = (int)pts.size();
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) for (int k = j + 1; k < n; ++k) {
        Pt a = pts[i], b = pts[j], c = pts[k];
        if (orient(a, b, c) == 0) return false;
        if (orient(a, b, c) < 0) swap(b, c);
        for (int l = k + 1; l < n; ++l) if (incircle(a, b, c, pts[l]) == 0) return false;
    }
    return true;
}

static bool verifyStructure(const vector<Pt> &pts, const vector<Tri> &tris) {
    map<pair<int, int>, int> edges;
    long long area = 0;
    for (const Tri &t : tris) {
        area += llabs(orient(pts[t[0]], pts[t[1]], pts[t[2]]));
        int v[3] = {t[0], t[1], t[2]};
        for (int e = 0; e < 3; ++e) {
            int u = v[e], w = v[(e + 1) % 3];
            edges[{min(u, w), max(u, w)}]++;
        }
    }
    vector<Pt> h = convexHull(pts);
    set<pair<Pt, Pt> > hullEdges;
    for (size_t i = 0; i < h.size(); ++i) {
        Pt a = h[i], b = h[(i + 1) % h.size()];
        hullEdges.insert({min(a, b), max(a, b)});
    }
    for (const auto &kv : edges) {
        Pt a = pts[kv.first.first], b = pts[kv.first.second];
        bool onHull = hullEdges.count({min(a, b), max(a, b)}) != 0;
        if (kv.second != (onHull ? 1 : 2)) return false;
    }
    return area == hullArea2(pts);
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
    bool haveFixed = false;
    vector<Pt> fixedPts;
    vector<Tri> fixedWant;
    int done = 0;
    for (int attempt = 0; attempt < 4000; ++attempt) {
        int n = 4 + (int)(rng.next() % 6);
        vector<Pt> pts;
        while ((int)pts.size() < n) {
            Pt q{(long long)(rng.next() % 201) - 100, (long long)(rng.next() % 201) - 100};
            if (find(pts.begin(), pts.end(), q) == pts.end()) pts.push_back(q);
        }
        if (!generalPosition(pts)) continue;
        vector<Tri> got, want = bruteDelaunay(pts);
        delaunay(pts, got);
        if (got != want || !verifyStructure(pts, got)) exit(1);
        for (const Tri &t : got) {
            Pt a = pts[t[0]], b = pts[t[1]], c = pts[t[2]];
            if (orient(a, b, c) < 0) swap(b, c);
            for (const Pt &d : pts) if (!(d == a || d == b || d == c) && incircle(a, b, c, d) > 0) exit(1);
        }
        if (!haveFixed && n == 6) { haveFixed = true; fixedPts = pts; fixedWant = want; }
        if (++done >= 60) break;
    }
    if (done < 50) exit(1);
    vector<Tri> t;
    if (delaunay(vector<Pt>(), t) != 0 || !t.empty()) exit(1);
    if (delaunay({Pt{0, 0}}, t) != 0 || !t.empty()) exit(1);
    if (delaunay({Pt{0, 0}, Pt{1, 0}}, t) != 0 || !t.empty()) exit(1);
    if (delaunay({Pt{0, 0}, Pt{1, 0}, Pt{2, 0}, Pt{3, 0}}, t) != 0 || !t.empty()) exit(1);
    if (delaunay({Pt{0, 0}, Pt{1, 1}, Pt{0, 0}}, t) != -1) exit(1);
    vector<Tri> got;
    delaunay(fixedPts, got);
    if (got != fixedWant) exit(1);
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
    long long n = nums[0];
    if (n < 0 || n > MAX_N || nums.size() < 1 + 2 * (size_t)n) return "invalid\n";
    vector<Pt> pts;
    for (int i = 0; i < n; ++i) {
        long long x = nums[1 + 2 * i], y = nums[2 + 2 * i];
        if (llabs(x) > MAX_COORD || llabs(y) > MAX_COORD) return "invalid\n";
        pts.push_back(Pt{x, y});
    }
    vector<Tri> tris;
    int status = delaunay(pts, tris);
    if (status < 0) return "invalid\n";
    string out = to_string(status) + "\n";
    for (const Tri &t : tris)
        out += to_string(t[0] + 1) + " " + to_string(t[1] + 1) + " " + to_string(t[2] + 1) + "\n";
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
