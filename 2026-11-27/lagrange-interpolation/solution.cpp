// 拉格朗日插值（模 1000000007 的單項式係數還原 + 多點求值）
// full(x) = Π(x-x_i) 用綜合除法逐個除去 (x-x_i)，O(n²) 得到所有係數；
// 每次查詢用 Horner O(n)。內建另用重心式與直接求和兩條路徑交叉驗證。
// stdin 有內容：n m、n 對 (x_i,y_i)、m 個查詢點；非法輸入輸出 invalid。
// stdin 空白：執行內建隨機對拍並輸出 all tests passed。
// 編譯：g++ -std=c++17 -O2 -Wall solution.cpp -o solution.exe

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdint>
#include <cctype>
#include <climits>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace std;

static const long long MOD = 1000000007LL;
static const int MAX_N = 120;
static const int MAX_M = 300;

static long long modPow(long long a, long long e) {
    long long r = 1;
    a %= MOD;
    while (e) {
        if (e & 1) r = r * a % MOD;
        a = a * a % MOD;
        e >>= 1;
    }
    return r;
}

static long long invMod(long long a) { return modPow((a % MOD + MOD) % MOD, MOD - 2); }
static long long norm(long long v) { long long r = v % MOD; return r < 0 ? r + MOD : r; }

// 回傳 c[0..n-1]：常數項在前的單項式係數。
static vector<long long> lagrangeCoeffs(const vector<long long> &xs, const vector<long long> &ys) {
    int n = (int)xs.size();
    vector<long long> full(n + 1, 0);
    full[0] = 1;
    int deg = 0;
    for (int i = 0; i < n; ++i) {
        full[deg + 1] = full[deg];
        for (int k = deg; k >= 1; --k) {
            full[k] = (full[k - 1] - xs[i] * full[k]) % MOD;
            if (full[k] < 0) full[k] += MOD;
        }
        full[0] = MOD - xs[i] * full[0] % MOD;
        if (full[0] == MOD) full[0] = 0;
        ++deg;
    }
    vector<long long> coeff(n, 0);
    for (int i = 0; i < n; ++i) {
        vector<long long> q(n, 0);
        q[n - 1] = full[n];
        for (int k = n - 1; k >= 1; --k) q[k - 1] = (full[k] + xs[i] * q[k]) % MOD;
        long long den = 1;
        for (int j = 0; j < n; ++j) if (j != i) den = den * ((xs[i] - xs[j] + MOD) % MOD) % MOD;
        long long scale = norm(ys[i]) * invMod(den) % MOD;
        for (int k = 0; k < n; ++k) coeff[k] = (coeff[k] + q[k] * scale) % MOD;
    }
    return coeff;
}

static long long horner(const vector<long long> &coeff, long long z) {
    long long r = 0;
    for (int i = (int)coeff.size() - 1; i >= 0; --i) r = (r * z + coeff[i]) % MOD;
    return r;
}

static void baryWeights(const vector<long long> &xs, const vector<long long> &ys,
                        vector<long long> &w, vector<long long> &v) {
    int n = (int)xs.size();
    w.assign(n, 0);
    v.assign(n, 0);
    for (int i = 0; i < n; ++i) {
        long long den = 1;
        for (int j = 0; j < n; ++j) if (j != i) den = den * ((xs[i] - xs[j] + MOD) % MOD) % MOD;
        v[i] = invMod(den);
        w[i] = norm(ys[i]) * v[i] % MOD;
    }
}

static long long baryEval(const vector<long long> &xs, const vector<long long> &w,
                          const vector<long long> &v, long long z) {
    long long num = 0, den = 0;
    for (size_t i = 0; i < xs.size(); ++i) {
        if (xs[i] == z) return w[i] * invMod(v[i]) % MOD;
        long long iv = invMod((z - xs[i] + MOD) % MOD);
        num = (num + w[i] * iv) % MOD;
        den = (den + v[i] * iv) % MOD;
    }
    return num * invMod(den) % MOD;
}

// 高斯消去解 Vandermonde 方程組，作為對拍真值。
static vector<long long> gaussCoeffs(const vector<long long> &xs, const vector<long long> &ys) {
    int n = (int)xs.size();
    vector<vector<long long> > a(n, vector<long long>(n + 1, 0));
    for (int i = 0; i < n; ++i) {
        a[i][0] = 1;
        for (int k = 1; k < n; ++k) a[i][k] = a[i][k - 1] * xs[i] % MOD;
        a[i][n] = norm(ys[i]);
    }
    for (int col = 0; col < n; ++col) {
        int piv = -1;
        for (int r = col; r < n; ++r) if (a[r][col]) { piv = r; break; }
        if (piv < 0) return vector<long long>();
        swap(a[col], a[piv]);
        long long iv = invMod(a[col][col]);
        for (int k = col; k <= n; ++k) a[col][k] = a[col][k] * iv % MOD;
        for (int r = 0; r < n; ++r) {
            if (r == col || !a[r][col]) continue;
            long long f = a[r][col];
            for (int k = col; k <= n; ++k) {
                a[r][k] = (a[r][k] - f * a[col][k]) % MOD;
                if (a[r][k] < 0) a[r][k] += MOD;
            }
        }
    }
    vector<long long> res(n);
    for (int i = 0; i < n; ++i) res[i] = a[i][n];
    return res;
}

static long long directLagrange(const vector<long long> &xs, const vector<long long> &ys, long long z) {
    long long total = 0;
    int n = (int)xs.size();
    for (int i = 0; i < n; ++i) {
        long long term = norm(ys[i]);
        for (int j = 0; j < n; ++j) if (j != i) {
            term = term * ((z - xs[j] + MOD) % MOD) % MOD;
            term = term * invMod((xs[i] - xs[j] + MOD) % MOD) % MOD;
        }
        total = (total + term) % MOD;
    }
    return total;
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
    for (int trial = 0; trial < 80; ++trial) {
        int n = (int)(rng.next() % 7) + 1;
        vector<long long> xs, ys;
        while ((int)xs.size() < n) {
            long long x = (long long)(rng.next() % 997);
            bool dup = false;
            for (long long u : xs) if (u == x) dup = true;
            if (!dup) xs.push_back(x);
        }
        for (int i = 0; i < n; ++i) ys.push_back((long long)(rng.next() % 1000000007ULL));
        vector<long long> coeff = lagrangeCoeffs(xs, ys);
        vector<long long> truth = gaussCoeffs(xs, ys);
        if (coeff != truth) exit(1);
        vector<long long> w, v;
        baryWeights(xs, ys, w, v);
        for (int t = 0; t < 4; ++t) {
            long long z = (long long)(rng.next() % 997);
            long long a = horner(coeff, z);
            long long b = baryEval(xs, w, v, z);
            long long c = directLagrange(xs, ys, z);
            long long want = horner(truth, z);
            if (a != b || a != c || a != want) exit(1);
        }
    }
    vector<long long> xs, ys;
    for (int x = 0; x <= 3; ++x) {
        xs.push_back(x);
        ys.push_back((long long)x * x * x + 2LL * x + 5);
    }
    vector<long long> coeff = lagrangeCoeffs(xs, ys);
    if (coeff != gaussCoeffs(xs, ys)) exit(1);
    if (coeff != vector<long long>({5, 2, 0, 1})) exit(1);
    vector<long long> w, v;
    baryWeights(xs, ys, w, v);
    const long long zs[] = {0, 1, 2, 3, 10, 100};
    for (long long z : zs) {
        if (baryEval(xs, w, v, z) != horner(coeff, z)) exit(1);
        if (directLagrange(xs, ys, z) != horner(coeff, z)) exit(1);
    }
    if (lagrangeCoeffs({7}, {13}) != vector<long long>({13})) exit(1);
    if (horner(lagrangeCoeffs({7}, {13}), 999) != 13) exit(1);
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
    if (nums.size() < 2) return "invalid\n";
    long long n = nums[0], m = nums[1];
    if (n < 1 || n > MAX_N || m < 0 || m > MAX_M) return "invalid\n";
    size_t need = 2 + 2 * (size_t)n + (size_t)m;
    if (nums.size() < need) return "invalid\n";
    vector<long long> xs, ys;
    for (int i = 0; i < n; ++i) {
        xs.push_back(norm(nums[2 + 2 * i]));
        ys.push_back(norm(nums[3 + 2 * i]));
    }
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) if (xs[i] == xs[j]) return "invalid\n";
    vector<long long> coeff = lagrangeCoeffs(xs, ys);
    string out;
    for (int i = 0; i < n; ++i) {
        if (i) out += " ";
        out += to_string(coeff[i]);
    }
    out += "\n";
    for (int i = 0; i < m; ++i) out += to_string(horner(coeff, norm(nums[2 + 2 * (size_t)n + i]))) + "\n";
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
