// 小波矩陣 Wavelet Matrix（靜態序列上的 range kth / 區間計數）
// 按位元由高到低穩定劃分，每層存前綴零個數 pref 與零總數 zadd，
// 查詢時逐層把 [l, r) 映射到下一層，單次 O(log σ)。
// stdin：n、a[0..n-1]、q、q 行 (op l r x [y])；op=1 kth，op=2 count_le，op=3 count_range。
// stdin 空白：執行內建隨機對拍並輸出 all tests passed。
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

static const int MAX_N = 2000;
static const int MAX_Q = 2000;
static const long long LIMIT = (1LL << 62) - 1;
static const long long CAP = 1LL << 31;   // 大於所有合法元素值，作為計數 Threshold 上限

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

static int clampInt(long long v, int lo, int hi) {
    if (v < lo) return lo;
    if (v > hi) return hi;
    return (int)v;
}

struct WaveletMatrix {
    int n;
    int bits;
    vector<vector<int> > pref;
    vector<int> zadd;

    explicit WaveletMatrix(const vector<int> &a) {
        n = (int)a.size();
        int mx = 0;
        for (int v : a) mx = max(mx, v);
        bits = 0;
        while ((1LL << bits) <= mx) ++bits;
        vector<int> cur = a;
        for (int t = 0; t < bits; ++t) {
            int b = bits - 1 - t;
            vector<int> p(n + 1, 0);
            for (int i = 0; i < n; ++i) p[i + 1] = p[i] + (((cur[i] >> b) & 1) == 0 ? 1 : 0);
            pref.push_back(p);
            zadd.push_back(p[n]);
            vector<int> z, o;
            z.reserve(p[n]);
            o.reserve(n - p[n]);
            for (int v : cur) {
                if (((v >> b) & 1) == 0) z.push_back(v);
                else o.push_back(v);
            }
            cur = z;
            cur.insert(cur.end(), o.begin(), o.end());
        }
    }

    void seg(long long l, long long r, int &lo, int &hi) const {
        lo = clampInt(l, 0, n);
        hi = clampInt(r, 0, n);
        if (hi < lo) hi = lo;
    }

    long long kth(long long l, long long r, long long k) const {
        int lo, hi;
        seg(l, r, lo, hi);
        if (k < 0 || k >= hi - lo) return -1;
        long long ans = 0;
        for (int t = 0; t < bits; ++t) {
            const vector<int> &p = pref[t];
            int lz = p[lo], rz = p[hi];
            if (rz - lz > k) {
                lo = lz;
                hi = rz;
            } else {
                k -= rz - lz;
                lo = zadd[t] + (lo - lz);
                hi = zadd[t] + (hi - rz);
                ans |= (1LL << (bits - 1 - t));
            }
        }
        return ans;
    }

    // 統計嚴格小於 th 的元素數
    long long countLess(long long l, long long r, long long th) const {
        int lo, hi;
        seg(l, r, lo, hi);
        if (th <= 0) return 0;
        if (th >= (1LL << bits)) return hi - lo;
        long long res = 0;
        for (int t = 0; t < bits; ++t) {
            int b = bits - 1 - t;
            const vector<int> &p = pref[t];
            if ((th >> b) & 1) {
                int lz = p[lo], rz = p[hi];
                res += rz - lz;
                lo = zadd[t] + (lo - lz);
                hi = zadd[t] + (hi - rz);
            } else {
                lo = p[lo];
                hi = p[hi];
            }
        }
        return res;
    }

    long long countLe(long long l, long long r, long long x) const {
        if (x >= CAP) {
            int lo, hi;
            seg(l, r, lo, hi);
            return hi - lo;
        }
        return countLess(l, r, x + 1);
    }

    long long countRange(long long l, long long r, long long x, long long y) const {
        if (x > y) return 0;
        long long hiTh = (y >= CAP) ? CAP : y + 1;
        return countLess(l, r, hiTh) - countLess(l, r, x);
    }
};

static long long bruteKth(const vector<int> &a, long long l, long long r, long long k) {
    int lo = clampInt(l, 0, (int)a.size());
    int hi = clampInt(r, 0, (int)a.size());
    if (hi < lo) hi = lo;
    if (k < 0 || k >= hi - lo) return -1;
    vector<int> tmp(a.begin() + lo, a.begin() + hi);
    nth_element(tmp.begin(), tmp.begin() + k, tmp.end());
    return tmp[k];
}

static long long bruteCountLess(const vector<int> &a, long long l, long long r, long long th) {
    int lo = clampInt(l, 0, (int)a.size());
    int hi = clampInt(r, 0, (int)a.size());
    if (hi < lo) hi = lo;
    long long res = 0;
    for (int i = lo; i < hi; ++i) if (a[i] < th) ++res;
    return res;
}

static void runTests() {
    LCG rnd(20261128);
    for (int it = 0; it < 400; ++it) {
        int n = (int)(rnd.next() % 41);
        vector<int> a;
        for (int i = 0; i < n; ++i) {
            if (rnd.next() % 17 == 0) a.push_back(1 << 30);
            else a.push_back((int)(rnd.next() % 16));
        }
        WaveletMatrix wm(a);
        for (int j = 0; j < 30; ++j) {
            long long l = (long long)(rnd.next() % (n + 9)) - 4;
            long long r = (long long)(rnd.next() % (n + 9)) - 4;
            long long k = (long long)(rnd.next() % (n + 9)) - 4;
            long long x = (long long)(rnd.next() % 40) - 8;
            long long y = (long long)(rnd.next() % 40) - 8;
            if (wm.kth(l, r, k) != bruteKth(a, l, r, k)) { cerr << "kth fail\n"; exit(1); }
            if (wm.countLess(l, r, x) != bruteCountLess(a, l, r, x)) { cerr << "less fail\n"; exit(1); }
            long long want = 0;
            if (x <= y) want = bruteCountLess(a, l, r, y + 1) - bruteCountLess(a, l, r, x);
            if (wm.countRange(l, r, x, y) != want) { cerr << "range fail\n"; exit(1); }
        }
    }
    const int BIG = 1 << 30;
    vector<vector<int> > fixed;
    fixed.push_back(vector<int>());
    fixed.push_back(vector<int>{0});
    fixed.push_back(vector<int>(9, 0));
    fixed.push_back(vector<int>(5, BIG));
    fixed.push_back(vector<int>{0, 1, 0, 1, 0});
    const long long xs[] = {-2, -1, 0, 1, 2, (long long)BIG - 1, BIG, (long long)BIG + 1};
    for (const vector<int> &a : fixed) {
        WaveletMatrix wm(a);
        int n = (int)a.size();
        for (int l = -1; l <= n + 1; ++l) {
            for (int r = -1; r <= n + 1; ++r) {
                for (int k = -1; k <= n; ++k) {
                    if (wm.kth(l, r, k) != bruteKth(a, l, r, k)) { cerr << "fixed kth fail\n"; exit(1); }
                }
                for (long long x : xs) {
                    long long want = 0;
                    int lo = clampInt(l, 0, n), hi = clampInt(r, 0, n);
                    if (hi < lo) hi = lo;
                    for (int i = lo; i < hi; ++i) if (a[i] <= x) ++want;
                    if (wm.countLe(l, r, x) != want) { cerr << "fixed le fail\n"; exit(1); }
                }
            }
        }
    }
}

static vector<long long> parseInts(const string &data) {
    vector<long long> out;
    size_t i = 0;
    while (i < data.size()) {
        while (i < data.size() && isspace((unsigned char)data[i])) ++i;
        if (i >= data.size()) break;
        bool neg = false;
        if (data[i] == '+' || data[i] == '-') { neg = data[i] == '-'; ++i; }
        size_t start = i;
        while (i < data.size() && isdigit((unsigned char)data[i])) ++i;
        if (start == i) break;
        string tok = data.substr(start, i - start);
        long long v = 0;
        for (char c : tok) {
            if (v > (LIMIT - (c - '0')) / 10) return out;
            v = v * 10 + (c - '0');
        }
        out.push_back(neg ? -v : v);
    }
    return out;
}

static string runIO(const string &data) {
    vector<long long> nums = parseInts(data);
    if (nums.size() < 2) return "invalid\n";
    long long n = nums[0];
    if (n < 0 || n > MAX_N || nums.size() < (size_t)(2 + n)) return "invalid\n";
    vector<int> a;
    for (int i = 0; i < n; ++i) {
        long long v = nums[1 + i];
        if (v < 0 || v > (1LL << 30)) return "invalid\n";
        a.push_back((int)v);
    }
    size_t p = (size_t)(1 + n);
    long long q = nums[p++];
    if (q < 0 || q > MAX_Q) return "invalid\n";
    WaveletMatrix wm(a);
    string out;
    for (int i = 0; i < q; ++i) {
        if (nums.size() < p + 4) return "invalid\n";
        long long op = nums[p], l = nums[p + 1], r = nums[p + 2], x = nums[p + 3];
        p += 4;
        long long ans = -1;
        if (op == 1) ans = wm.kth(l, r, x);
        else if (op == 2) ans = wm.countLe(l, r, x);
        else if (op == 3) {
            if (nums.size() < p + 1) return "invalid\n";
            long long y = nums[p++];
            ans = wm.countRange(l, r, x, y);
        }
        if (i) out += "\n";
        out += to_string(ans);
    }
    if (!out.empty()) out += "\n";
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
