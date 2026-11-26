// 精確有理數單純形法：maximize c·x, A·x <= b, x >= 0（要求 b >= 0）
// Bland 規則選進出基變數；所有運算用自製有理數，無浮點誤差。
// 內建測試與「列舉所有頂點 + 錐極射線」的暴力版對拍。
// stdin 有內容時讀 LP 並輸出 max/unbounded/infeasible/x；空白時跑內建對拍。
// 編譯：g++ -std=c++17 -O2 -Wall solution.cpp -o solution.exe

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdint>
#include <climits>
#include <cstdlib>
#include <cctype>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace std;

static __int128 gcd128(__int128 a, __int128 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { __int128 t = a % b; a = b; b = t; }
    return a;
}

struct Rat {
    long long n, d;                    // d > 0，且 gcd(|n|, d) = 1
    Rat(long long v = 0) : n(v), d(1) {}
    static Rat make(__int128 a, __int128 b) {
        if (b < 0) { a = -a; b = -b; }
        if (a == 0) return Rat(0);
        __int128 g = gcd128(a, b);
        a /= g; b /= g;
        Rat r;                              // 本題數值很小，化簡後必在 int64 內
        r.n = (long long)a;
        r.d = (long long)b;
        return r;
    }
    Rat operator+(const Rat &o) const { return make((__int128)n * o.d + (__int128)o.n * d, (__int128)d * o.d); }
    Rat operator-(const Rat &o) const { return make((__int128)n * o.d - (__int128)o.n * d, (__int128)d * o.d); }
    Rat operator*(const Rat &o) const { return make((__int128)n * o.n, (__int128)d * o.d); }
    Rat operator/(const Rat &o) const { return make((__int128)n * o.d, (__int128)d * o.n); }
    bool operator==(const Rat &o) const { return n == o.n && d == o.d; }
    bool operator!=(const Rat &o) const { return !(*this == o); }
    bool operator<(const Rat &o) const { return (__int128)n * o.d < (__int128)o.n * d; }
    bool operator>(const Rat &o) const { return o < *this; }
    bool operator<=(const Rat &o) const { return !(*this > o); }
    bool operator>=(const Rat &o) const { return !(*this < o); }
    string str() const {
        if (d == 1) return to_string(n);
        return to_string(n) + "/" + to_string(d);
    }
};

using Matrix = vector<vector<Rat> >;

// 解 mat·x = rhs（mat 為方陣），奇異則回傳 false
static bool solveLinear(const Matrix &mat, const vector<Rat> &rhs, vector<Rat> &sol) {
    int k = (int)mat.size();
    Matrix a = mat;
    vector<Rat> b = rhs;
    for (int col = 0; col < k; ++col) {
        int piv = -1;
        for (int r = col; r < k; ++r) if (a[r][col] != Rat(0)) { piv = r; break; }
        if (piv < 0) return false;
        swap(a[col], a[piv]);
        swap(b[col], b[piv]);
        Rat pv = a[col][col];
        for (int j = col; j < k; ++j) a[col][j] = a[col][j] / pv;
        b[col] = b[col] / pv;
        for (int r = 0; r < k; ++r) {
            if (r == col || a[r][col] == Rat(0)) continue;
            Rat f = a[r][col];
            for (int j = col; j < k; ++j) a[r][j] = a[r][j] - f * a[col][j];
            b[r] = b[r] - f * b[col];
        }
    }
    sol.assign(k, Rat(0));
    for (int i = 0; i < k; ++i) sol[i] = b[i];
    return true;
}

// 枚舉所有 S / V 組合，呼叫 fn(vector<int>)
template <typename F>
static void forCombos(int start, int need, int total, vector<int> &cur, F fn) {
    if (need == 0) { fn(cur); return; }
    for (int x = start; x <= total - need; ++x) {
        cur.push_back(x);
        forCombos(x + 1, need - 1, total, cur, fn);
        cur.pop_back();
    }
}

static Rat bruteMax(int m, int n, const Matrix &A, const vector<Rat> &b, const vector<Rat> &c) {
    Rat best(0);                       // x = 0 永遠可行（b >= 0）
    for (int k = 1; k <= min(m, n); ++k) {
        vector<int> tmp;
        forCombos(0, k, m, tmp, [&](const vector<int> &Sref) {
            vector<int> S = Sref;
            vector<int> tmpV;                  // 內層必須用獨立容器，不能沿用外層的 tmp
            forCombos(0, k, n, tmpV, [&](const vector<int> &Vref) {
                vector<int> V = Vref;
                Matrix mat(k, vector<Rat>(k));
                vector<Rat> rhs(k);
                for (int i = 0; i < k; ++i) {
                    rhs[i] = b[S[i]];
                    for (int j = 0; j < k; ++j) mat[i][j] = A[S[i]][V[j]];
                }
                vector<Rat> sol;
                if (!solveLinear(mat, rhs, sol)) return;
                vector<Rat> x(n, Rat(0));
                for (int j = 0; j < k; ++j) x[V[j]] = sol[j];
                for (auto v : x) if (v < Rat(0)) return;
                for (int i = 0; i < m; ++i) {
                    Rat lhs(0);
                    for (int j = 0; j < n; ++j) lhs = lhs + A[i][j] * x[j];
                    if (lhs > b[i]) return;
                }
                Rat val(0);
                for (int j = 0; j < n; ++j) val = val + c[j] * x[j];
                if (val > best) best = val;
            });
        });
    }
    return best;
}

// 回傳 mat·d = 0 的零空間基底（mat 為 rows×k）
static vector<vector<Rat> > nullspace(const Matrix &mat, int k) {
    Matrix a = mat;
    vector<int> pivots;
    int r = 0;
    for (int col = 0; col < k; ++col) {
        int p = -1;
        for (int i = r; i < (int)a.size(); ++i) if (a[i][col] != Rat(0)) { p = i; break; }
        if (p < 0) continue;
        swap(a[r], a[p]);
        Rat pv = a[r][col];
        for (int j = col; j < k; ++j) a[r][j] = a[r][j] / pv;
        for (int i = 0; i < (int)a.size(); ++i) {
            if (i == r || a[i][col] == Rat(0)) continue;
            Rat f = a[i][col];
            for (int j = col; j < k; ++j) a[i][j] = a[i][j] - f * a[r][j];
        }
        pivots.push_back(col);
        ++r;
        if (r == (int)a.size()) break;
    }
    vector<char> isPivot(k, 0);
    for (int p : pivots) isPivot[p] = 1;
    vector<vector<Rat> > basis;
    for (int f = 0; f < k; ++f) {
        if (isPivot[f]) continue;
        vector<Rat> v(k, Rat(0));
        v[f] = Rat(1);
        for (int i = 0; i < (int)pivots.size(); ++i) v[pivots[i]] = Rat(0) - a[i][f];
        basis.push_back(v);
    }
    return basis;
}

// 是否存在 d >= 0、A·d <= 0、c·d > 0（獨立於單純形的無界性檢查）
static bool hasRayBrute(int m, int n, const Matrix &A, const vector<Rat> &c) {
    bool found = false;
    for (int k = 0; k <= min(m, n - 1) && !found; ++k) {
        vector<int> tmp;
        forCombos(0, k, m, tmp, [&](const vector<int> &Sref) {
            if (found) return;
            vector<int> S = Sref;
            vector<int> tmpV;                  // 同上：內層用獨立容器
            forCombos(0, k + 1, n, tmpV, [&](const vector<int> &Vref) {
                if (found) return;
                vector<int> V = Vref;
                Matrix mat(k, vector<Rat>(k + 1));
                for (int i = 0; i < k; ++i)
                    for (int j = 0; j <= k; ++j) mat[i][j] = A[S[i]][V[j]];
                for (const auto &v : nullspace(mat, k + 1)) {
                    for (int sign = 1; sign >= -1 && !found; sign -= 2) {
                        vector<Rat> d(n, Rat(0));
                        bool nonzero = false;
                        for (int j = 0; j <= k; ++j) {
                            d[V[j]] = (sign == 1) ? v[j] : Rat(0) - v[j];
                            if (d[V[j]] != Rat(0)) nonzero = true;
                        }
                        if (!nonzero) continue;
                        bool ok = true;
                        for (auto val : d) if (val < Rat(0)) { ok = false; break; }
                        if (!ok) continue;
                        for (int i = 0; i < m; ++i) {
                            Rat lhs(0);
                            for (int j = 0; j < n; ++j) lhs = lhs + A[i][j] * d[j];
                            if (lhs > Rat(0)) { ok = false; break; }
                        }
                        if (!ok) continue;
                        Rat cd(0);
                        for (int j = 0; j < n; ++j) cd = cd + c[j] * d[j];
                        if (cd > Rat(0)) found = true;
                    }
                    if (found) break;
                }
            });
        });
    }
    return found;
}

struct Result { string status; Rat val; vector<Rat> x; };

static Result simplex(int m, int n, const Matrix &A, const vector<Rat> &b, const vector<Rat> &c) {
    for (auto v : b) if (v < Rat(0)) return {"infeasible", Rat(0), {}};
    int W = m + n + 1;
    Matrix T(m + 1, vector<Rat>(W, Rat(0)));
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) T[i][j] = A[i][j];
        T[i][n + i] = Rat(1);
        T[i][W - 1] = b[i];
    }
    for (int j = 0; j < n; ++j) T[m][j] = Rat(0) - c[j];
    vector<int> basis(m);
    for (int i = 0; i < m; ++i) basis[i] = n + i;

    while (true) {
        int entering = -1;
        for (int j = 0; j < m + n; ++j) if (T[m][j] < Rat(0)) { entering = j; break; }
        if (entering < 0) break;
        int leave = -1;
        Rat bestRatio(0);
        for (int i = 0; i < m; ++i) {
            if (T[i][entering] <= Rat(0)) continue;
            Rat ratio = T[i][W - 1] / T[i][entering];
            if (leave < 0 || ratio < bestRatio ||
                (ratio == bestRatio && basis[i] < basis[leave])) {
                bestRatio = ratio;
                leave = i;
            }
        }
        if (leave < 0) return {"unbounded", Rat(0), {}};
        Rat pv = T[leave][entering];
        for (int j = 0; j < W; ++j) T[leave][j] = T[leave][j] / pv;
        for (int r = 0; r <= m; ++r) {
            if (r == leave || T[r][entering] == Rat(0)) continue;
            Rat f = T[r][entering];
            for (int j = 0; j < W; ++j) T[r][j] = T[r][j] - f * T[leave][j];
        }
        basis[leave] = entering;
    }
    vector<Rat> x(n, Rat(0));
    for (int i = 0; i < m; ++i) if (basis[i] < n) x[basis[i]] = T[i][W - 1];
    return {"ok", T[m][W - 1], x};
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
    LCG rng(11262026ULL);
    for (int trial = 0; trial < 400; ++trial) {
        int m = (int)(rng.next() % 5);
        int n = (int)(rng.next() % 4);
        Matrix A(m, vector<Rat>(n));
        vector<Rat> b(m), c(n);
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) A[i][j] = Rat((long long)(rng.next() % 8) - 3);
            b[i] = Rat((long long)(rng.next() % 7));
        }
        for (int j = 0; j < n; ++j) c[j] = Rat((long long)(rng.next() % 8) - 3);
        Result r = simplex(m, n, A, b, c);
        if (r.status == "ok") {
            Rat want = bruteMax(m, n, A, b, c);
            if (!(r.val == want)) {
                cerr << "MISMATCH trial=" << trial << " got=" << r.val.str()
                     << " want=" << want.str() << "\n";
                exit(1);
            }
        } else if (r.status == "unbounded") {
            if (!hasRayBrute(m, n, A, c)) {
                cerr << "FALSE UNBOUNDED trial=" << trial << "\n";
                exit(1);
            }
        } else {
            cerr << "UNEXPECTED STATUS trial=" << trial << "\n";
            exit(1);
        }
    }
    Matrix A = {{Rat(1), Rat(1)}, {Rat(1), Rat(2)}, {Rat(4), Rat(1)}};
    vector<Rat> b = {Rat(6), Rat(8), Rat(12)};
    vector<Rat> c = {Rat(3), Rat(5)};
    Result r = simplex(3, 2, A, b, c);
    if (!(r.status == "ok" && r.val == Rat::make(148, 7))) exit(1);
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
    if (neg) val = (v == 9223372036854775808ULL) ? LLONG_MIN : -(long long)v;
    else {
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
    if (nums.size() < 2) return "invalid\n";
    int m = (int)nums[0], n = (int)nums[1];
    if (m < 0 || n < 0 || m > 30 || n > 30 ||
        nums.size() < (size_t)(2 + m * (n + 1) + n)) return "invalid\n";
    size_t pos = 2;
    Matrix A(m, vector<Rat>(n));
    vector<Rat> b(m), c(n);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) A[i][j] = Rat(nums[pos++]);
        b[i] = Rat(nums[pos++]);
    }
    for (int j = 0; j < n; ++j) c[j] = Rat(nums[pos++]);
    Result r = simplex(m, n, A, b, c);
    if (r.status != "ok") return r.status + "\n";
    string out = "max " + r.val.str() + "\nx";
    for (auto v : r.x) out += " " + v.str();
    return out + "\n";
}

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    string data((istreambuf_iterator<char>(cin)), istreambuf_iterator<char>());
    bool hasToken = false;
    for (char ch : data) if (!isspace((unsigned char)ch)) { hasToken = true; break; }
    if (hasToken) cout << runIO(data);
    else { runTests(); cout << "all tests passed\n"; }
    return 0;
}
