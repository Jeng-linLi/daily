// 快速子集卷積（Fast Subset Convolution）：h[S] = Σ_{T⊆S} f[T]·g[S\T] mod 1e9+7
// 依集合大小分層的 zeta transform → 同層逐點相乘 → mobius 還原，O(n²·2^n)。
// stdin：n、f[0..2^n-1]、g[0..2^n-1]、q、q 個查詢 mask。
// stdin 空白：與 O(3^n) 暴力對拍並輸出 all tests passed。
// 編譯：g++ -std=c++17 -O2 -Wall solution.cpp -o solution.exe

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdint>
#include <cctype>
#include <cstdlib>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace std;

static const long long MOD = 1000000007LL;
static const int MAX_N = 12;
static const int MAX_Q = 4000;
static const long long LIMIT = (1LL << 62) - 1;

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

static long long norm(long long v) {
    long long r = v % MOD;
    return r < 0 ? r + MOD : r;
}

typedef vector<vector<long long> > Layers;

static void zeta(Layers &f, int n) {
    int size = 1 << n;
    for (int k = 0; k <= n; ++k) {
        for (int i = 0; i < n; ++i) {
            int bit = 1 << i;
            for (int s = 0; s < size; ++s) {
                if (s & bit) {
                    f[k][s] += f[k][s ^ bit];
                    if (f[k][s] >= MOD) f[k][s] -= MOD;
                }
            }
        }
    }
}

static void mobius(Layers &f, int n) {
    int size = 1 << n;
    for (int k = 0; k <= n; ++k) {
        for (int i = 0; i < n; ++i) {
            int bit = 1 << i;
            for (int s = 0; s < size; ++s) {
                if (s & bit) {
                    long long v = f[k][s] - f[k][s ^ bit];
                    f[k][s] = v < 0 ? v + MOD : v;
                }
            }
        }
    }
}

static vector<long long> subsetConvolution(int n, const vector<long long> &f, const vector<long long> &g) {
    int size = 1 << n;
    Layers fl(n + 1, vector<long long>(size, 0)), gl(n + 1, vector<long long>(size, 0));
    for (int s = 0; s < size; ++s) {
        int rank = __builtin_popcount((unsigned)s);
        fl[rank][s] = norm(f[s]);
        gl[rank][s] = norm(g[s]);
    }
    zeta(fl, n);
    zeta(gl, n);
    Layers hl(n + 1, vector<long long>(size, 0));
    for (int k = 0; k <= n; ++k) {
        for (int j = 0; j <= k; ++j) {
            const vector<long long> &a = fl[j];
            const vector<long long> &b = gl[k - j];
            for (int s = 0; s < size; ++s) {
                hl[k][s] = (hl[k][s] + a[s] * b[s]) % MOD;
            }
        }
    }
    mobius(hl, n);
    vector<long long> res(size);
    for (int s = 0; s < size; ++s) res[s] = hl[__builtin_popcount((unsigned)s)][s];
    return res;
}

static vector<long long> bruteConvolution(int n, const vector<long long> &f, const vector<long long> &g) {
    int size = 1 << n;
    vector<long long> h(size, 0);
    for (int s = 0; s < size; ++s) {
        long long total = 0;
        int t = s;
        while (true) {
            total = (total + norm(f[t]) * norm(g[s ^ t])) % MOD;
            if (t == 0) break;
            t = (t - 1) & s;
        }
        h[s] = total;
    }
    return h;
}

static void runTests() {
    LCG rnd(20261128);
    for (int n = 0; n <= 8; ++n) {
        int size = 1 << n;
        for (int it = 0; it < 18; ++it) {
            vector<long long> f(size), g(size);
            for (int i = 0; i < size; ++i) f[i] = (long long)(rnd.next() % 21) - 10;
            for (int i = 0; i < size; ++i) g[i] = (long long)(rnd.next() % 21) - 10;
            if (subsetConvolution(n, f, g) != bruteConvolution(n, f, g)) {
                cerr << "subset convolution mismatch\n";
                exit(1);
            }
        }
    }
    if (subsetConvolution(0, vector<long long>{-5}, vector<long long>{7})[0] != MOD - 35) exit(1);
    vector<long long> f2{0, 0, 0, 9}, g2{8, 0, 0, 0};
    vector<long long> want2{0, 0, 0, 72};
    if (subsetConvolution(2, f2, g2) != want2) exit(1);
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
    long long n = nums[0], q = nums[1];
    if (n < 0 || n > MAX_N || q < 0 || q > MAX_Q) return "invalid\n";
    int size = 1 << (int)n;
    size_t p = 2;
    if (nums.size() < p + 2 * (size_t)size) return "invalid\n";
    vector<long long> f(nums.begin() + p, nums.begin() + p + size);
    vector<long long> g(nums.begin() + p + size, nums.begin() + p + 2 * size);
    p += 2 * (size_t)size;
    if (nums.size() < p + (size_t)q) return "invalid\n";
    vector<long long> h = subsetConvolution((int)n, f, g);
    string out;
    for (int i = 0; i < q; ++i) {
        if (i) out += "\n";
        int mask = (int)(nums[p + i] & (size - 1));
        out += to_string(h[mask]);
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
