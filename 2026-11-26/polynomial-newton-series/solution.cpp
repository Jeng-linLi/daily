// 形式冪級數的牛頓迭代：inv / log / exp / sqrt，模數 998244353。
// 多項式乘法 O(n²) 截斷；牛頓每輪長度加倍，總複雜度 O(n²)。
// 內建四條獨立 O(n²) 線性遞推對拍 + exp(log A)=A / log(exp B)=B / sqrt(A)²=A。
// stdin: `op m` 接 m 個係數；空白 stdin 跑內建對拍並輸出 all tests passed。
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

static const long long MOD = 998244353;
static const long long INV2 = (MOD + 1) / 2;

static long long modpow(long long a, long long e) {
    long long r = 1;
    a %= MOD;
    if (a < 0) a += MOD;
    while (e) {
        if (e & 1) r = r * a % MOD;
        a = a * a % MOD;
        e >>= 1;
    }
    return r;
}

static long long norm(long long v) {
    v %= MOD;
    if (v < 0) v += MOD;
    return v;
}

static vector<long long> trim(const vector<long long> &p, int m) {
    vector<long long> r(max(m, 0), 0);
    for (int i = 0; i < m && i < (int)p.size(); ++i) r[i] = p[i];
    return r;
}

// 截斷到 x^m
static vector<long long> multiply(const vector<long long> &a, const vector<long long> &b, int m) {
    vector<long long> res(max(m, 0), 0);
    for (int i = 0; i < (int)a.size() && i < m; ++i) {
        if (a[i] == 0) continue;
        for (int j = 0; j < (int)b.size() && i + j < m; ++j) {
            if (b[j] == 0) continue;
            res[i + j] = (res[i + j] + a[i] * b[j]) % MOD;
        }
    }
    return res;
}

// ---------- 牛頓迭代 ----------

static vector<long long> polyInv(const vector<long long> &A, int m) {
    if (m <= 0) return {};
    if (norm(A[0]) == 0) return {};
    vector<long long> g(1, modpow(A[0], MOD - 2));
    while ((int)g.size() < m) {
        int t = min((int)g.size() * 2, m);
        vector<long long> old = trim(g, t);
        vector<long long> ag = multiply(trim(A, t), old, t);
        // g' = g·(2 - A·g)
        vector<long long> tmp(t, 0);
        for (int i = 0; i < t; ++i) tmp[i] = norm((i == 0 ? 2 : 0) - ag[i]);
        g = multiply(old, tmp, t);
    }
    return trim(g, m);
}

static vector<long long> polyLog(const vector<long long> &A, int m) {
    if (m <= 0) return {};
    if (norm(A[0]) != 1) return {};
    vector<long long> invA = polyInv(A, m);
    vector<long long> der(max(m - 1, 0), 0);
    for (int i = 1; i < m; ++i) der[i - 1] = A[i] * i % MOD;
    vector<long long> q = multiply(der, invA, m - 1);
    vector<long long> res(m, 0);
    for (int k = 1; k < m; ++k) res[k] = q[k - 1] * modpow(k, MOD - 2) % MOD;
    return res;
}

static vector<long long> polyExp(const vector<long long> &A, int m) {
    if (m <= 0) return {};
    if (norm(A[0]) != 0) return {};
    vector<long long> g(1, 1);
    while ((int)g.size() < m) {
        int t = min((int)g.size() * 2, m);
        vector<long long> old = trim(g, t);
        vector<long long> lg = polyLog(old, t);
        vector<long long> h(t, 0);
        for (int i = 0; i < t; ++i) {
            long long a = i < m ? A[i] : 0;
            h[i] = norm((i == 0 ? 1 : 0) - lg[i] + a);
        }
        g = multiply(old, h, t);
    }
    return trim(g, m);
}

static vector<long long> polySqrt(const vector<long long> &A, int m) {
    if (m <= 0) return {};
    if (norm(A[0]) != 1) return {};
    vector<long long> g(1, 1);
    while ((int)g.size() < m) {
        int t = min((int)g.size() * 2, m);
        vector<long long> old = trim(g, t);
        vector<long long> ig = polyInv(old, t);
        vector<long long> q = multiply(trim(A, t), ig, t);
        vector<long long> ng(t, 0);
        for (int i = 0; i < t; ++i) ng[i] = (old[i] + q[i]) % MOD * INV2 % MOD;
        g = ng;
    }
    return trim(g, m);
}

// ---------- 獨立的 O(n²) 遞推 ----------

static vector<long long> naiveInv(const vector<long long> &A, int m) {
    long long a0inv = modpow(A[0], MOD - 2);
    vector<long long> g(m, 0);
    g[0] = a0inv;
    for (int k = 1; k < m; ++k) {
        long long s = 0;
        for (int i = 1; i <= k; ++i) {
            s = (s + A[i] % MOD * g[k - i]) % MOD;
        }
        g[k] = norm(-s * a0inv);
    }
    return g;
}

static vector<long long> naiveLog(const vector<long long> &A, int m) {
    vector<long long> L(m, 0);
    long long a0inv = modpow(A[0], MOD - 2);
    for (int k = 1; k < m; ++k) {
        long long s = 0;
        for (int i = 1; i < k; ++i) {
            long long term = (long long)(k - i) % MOD * norm(A[i]) % MOD * L[k - i] % MOD;
            s = (s + term) % MOD;
        }
        long long v = ((long long)k % MOD * norm(A[k]) - s) % MOD;
        L[k] = norm(v) * modpow(k, MOD - 2) % MOD * a0inv % MOD;
    }
    return L;
}

static vector<long long> naiveExp(const vector<long long> &A, int m) {
    vector<long long> B(m, 0);
    B[0] = 1;
    for (int k = 1; k < m; ++k) {
        long long s = 0;
        for (int i = 1; i <= k; ++i) {
            long long term = (long long)i % MOD * norm(A[i]) % MOD * B[k - i] % MOD;
            s = (s + term) % MOD;
        }
        B[k] = s * modpow(k, MOD - 2) % MOD;
    }
    return B;
}

static vector<long long> naiveSqrt(const vector<long long> &A, int m) {
    vector<long long> B(m, 0);
    B[0] = 1;
    for (int k = 1; k < m; ++k) {
        long long s = 0;
        for (int i = 1; i < k; ++i) s = (s + B[i] * B[k - i]) % MOD;
        B[k] = norm(A[k] - s) * INV2 % MOD;
    }
    return B;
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
    for (int trial = 0; trial < 300; ++trial) {
        int op = trial % 4;
        int m = 1 + (int)(rng.next() % 60);
        vector<long long> A(m);
        for (int i = 0; i < m; ++i) A[i] = (long long)(rng.next() % MOD);
        if (op == 0) A[0] = 1 + (long long)(rng.next() % (MOD - 1));
        else if (op == 1 || op == 3) A[0] = 1;
        else A[0] = 0;
        vector<long long> got, want;
        if (op == 0) { got = polyInv(A, m); want = naiveInv(A, m); }
        else if (op == 1) { got = polyLog(A, m); want = naiveLog(A, m); }
        else if (op == 2) { got = polyExp(A, m); want = naiveExp(A, m); }
        else { got = polySqrt(A, m); want = naiveSqrt(A, m); }
        if (got != want) {
            cerr << "MISMATCH trial=" << trial << " op=" << op << "\n";
            exit(1);
        }
    }

    LCG rng2(998244353ULL);
    for (int t = 0; t < 30; ++t) {
        int m = 1 + (int)(rng2.next() % 40);
        vector<long long> A(m);
        for (int i = 0; i < m; ++i) A[i] = (long long)(rng2.next() % MOD);
        A[0] = 1;
        vector<long long> L = polyLog(A, m);
        if (polyExp(L, m) != A) exit(1);
        vector<long long> B(m);
        for (int i = 0; i < m; ++i) B[i] = (long long)(rng2.next() % MOD);
        B[0] = 0;
        vector<long long> E = polyExp(B, m);
        if (polyLog(E, m) != B) exit(1);
        vector<long long> S = polySqrt(A, m);
        if (multiply(S, S, m) != trim(A, m)) exit(1);
        if (polyInv(A, m) != naiveInv(A, m)) exit(1);
    }
}

static bool isIntToken(const string &t) {
    if (t.empty()) return false;
    size_t i = (t[0] == '+' || t[0] == '-') ? 1 : 0;
    if (i == t.size()) return false;
    for (; i < t.size(); ++i) if (!isdigit((unsigned char)t[i])) return false;
    return true;
}

static string runIO(const string &data) {
    vector<string> tok;
    size_t p = 0;
    while (p < data.size()) {
        while (p < data.size() && isspace((unsigned char)data[p])) ++p;
        size_t st = p;
        while (p < data.size() && !isspace((unsigned char)data[p])) ++p;
        if (st < p) tok.push_back(data.substr(st, p - st));
    }
    if (tok.size() < 2 || !isIntToken(tok[1])) return "-1\n";
    long long mv = strtoll(tok[1].c_str(), nullptr, 10);
    if (mv < 0 || mv > 2000) return "-1\n";
    int m = (int)mv;
    if (tok.size() < (size_t)(2 + m)) return "-1\n";
    for (int i = 0; i < m; ++i) if (!isIntToken(tok[2 + i])) return "-1\n";
    vector<long long> A(m);
    for (int i = 0; i < m; ++i) A[i] = norm(strtoll(tok[2 + i].c_str(), nullptr, 10));
    vector<long long> res;
    if (tok[0] == "inv") res = polyInv(A, m);
    else if (tok[0] == "log") res = polyLog(A, m);
    else if (tok[0] == "exp") res = polyExp(A, m);
    else if (tok[0] == "sqrt") res = polySqrt(A, m);
    else return "-1\n";
    if ((int)res.size() != m) return "-1\n";
    string out;
    for (int i = 0; i < m; ++i) {
        if (i) out += " ";
        out += to_string(res[i]);
    }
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
