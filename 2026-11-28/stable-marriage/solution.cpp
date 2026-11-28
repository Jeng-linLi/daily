// 穩定婚姻 Gale–Shapley：男求婚版得到男最優穩定匹配，女求婚版得到女最優穩定匹配。
// 內建對拍列舉 n! 個完美匹配，篩出穩定者並檢查兩版的最優性。
// stdin：n、男方 n 行偏好、女方 n 行偏好（0-based 排列）。
// 輸出兩行：男求婚版妻子陣列、女求婚版丈夫陣列；非法輸入輸出 invalid。
// stdin 空白：執行內建對拍並輸出 all tests passed。
// 編譯：g++ -std=c++17 -O2 -Wall solution.cpp -o solution.exe

#include <iostream>
#include <vector>
#include <string>
#include <queue>
#include <algorithm>
#include <cstdint>
#include <cctype>
#include <cstdlib>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using namespace std;

static const int MAX_N = 40;
static const long long LIMIT = (1LL << 62) - 1;

struct LCG {
    uint64_t s;
    explicit LCG(uint64_t seed) : s(seed) {}
    uint64_t next() {
        s = 6364136223846793005ULL * s + 1442695040888963407ULL;
        return s >> 17;
    }
};

typedef vector<vector<int> > Prefs;

static Prefs rankTable(const Prefs &pref) {
    int n = (int)pref.size();
    Prefs rank(n, vector<int>(n, 0));
    for (int x = 0; x < n; ++x)
        for (int pos = 0; pos < n; ++pos)
            rank[x][pref[x][pos]] = pos;
    return rank;
}

static vector<int> galeShapley(const Prefs &proposer, const Prefs &acceptor) {
    int n = (int)proposer.size();
    Prefs rank = rankTable(acceptor);
    vector<int> nxt(n, 0), match(n, -1), holder(n, -1);
    queue<int> free;
    for (int i = 0; i < n; ++i) free.push(i);
    while (!free.empty()) {
        int p = free.front();
        free.pop();
        while (nxt[p] < n) {
            int a = proposer[p][nxt[p]++];
            int cur = holder[a];
            if (cur == -1 || rank[a][p] < rank[a][cur]) {
                if (cur != -1) {
                    match[cur] = -1;
                    free.push(cur);
                }
                match[p] = a;
                holder[a] = p;
                break;
            }
        }
    }
    return match;
}

static bool isStable(int n, const vector<int> &wife, const Prefs &mPref, const Prefs &wPref) {
    vector<int> hus(n, -1);
    for (int m = 0; m < n; ++m) hus[wife[m]] = m;
    Prefs rankW = rankTable(wPref), rankM = rankTable(mPref);
    for (int m = 0; m < n; ++m) {
        int current = wife[m];
        for (int w = 0; w < n; ++w) {
            if (w == current) continue;
            if (rankM[m][w] < rankM[m][current] && rankW[w][m] < rankW[w][hus[w]]) return false;
        }
    }
    return true;
}

static vector<vector<int> > allStable(int n, const Prefs &mPref, const Prefs &wPref) {
    vector<vector<int> > res;
    vector<int> wife(n);
    for (int i = 0; i < n; ++i) wife[i] = i;
    sort(wife.begin(), wife.end());
    do {
        if (isStable(n, wife, mPref, wPref)) res.push_back(wife);
    } while (next_permutation(wife.begin(), wife.end()));
    return res;
}

static Prefs randomPrefs(LCG &rnd, int n) {
    Prefs p(n, vector<int>(n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) p[i][j] = j;
        for (int j = n - 1; j > 0; --j) {
            int k = (int)(rnd.next() % (j + 1));
            swap(p[i][j], p[i][k]);
        }
    }
    return p;
}

static void runTests() {
    LCG rnd(20261128);
    for (int n = 1; n <= 6; ++n) {
        for (int it = 0; it < 12; ++it) {
            Prefs mPref = randomPrefs(rnd, n);
            Prefs wPref = randomPrefs(rnd, n);
            vector<int> wife = galeShapley(mPref, wPref);
            vector<int> husband = galeShapley(wPref, mPref);
            if (!isStable(n, wife, mPref, wPref)) { cerr << "unstable result\n"; exit(1); }
            vector<vector<int> > stable = allStable(n, mPref, wPref);
            if (stable.empty()) { cerr << "no stable matching\n"; exit(1); }
            Prefs rankM = rankTable(mPref), rankW = rankTable(wPref);
            for (int m = 0; m < n; ++m) {
                int best = stable[0][m];
                for (const vector<int> &s : stable) if (rankM[m][s[m]] < rankM[m][best]) best = s[m];
                if (wife[m] != best) { cerr << "not men-optimal\n"; exit(1); }
            }
            for (int w = 0; w < n; ++w) {
                int bestHus = husband[w];
                int best = -1;
                for (const vector<int> &s : stable) {
                    int m = (int)(find(s.begin(), s.end(), w) - s.begin());
                    if (best == -1 || rankW[w][m] < rankW[w][best]) best = m;
                }
                if (bestHus != best) { cerr << "not women-optimal\n"; exit(1); }
            }
        }
    }
    int n = 4;
    Prefs same(n, vector<int>(n));
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) same[i][j] = j;
    vector<int> want{0, 1, 2, 3};
    if (galeShapley(same, same) != want) { cerr << "fixed case fail\n"; exit(1); }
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

static bool validPermutation(const vector<long long> &block, int n) {
    if ((int)block.size() != n) return false;
    vector<int> seen(n, 0);
    for (long long v : block) {
        if (v < 0 || v >= n || seen[v]) return false;
        seen[(int)v] = 1;
    }
    return true;
}

static string runIO(const string &data) {
    vector<long long> nums = parseInts(data);
    if (nums.empty()) return "invalid\n";
    long long n = nums[0];
    if (n < 1 || n > MAX_N || nums.size() < (size_t)(1 + 2 * n * n)) return "invalid\n";
    size_t p = 1;
    Prefs mPref((int)n, vector<int>((int)n)), wPref((int)n, vector<int>((int)n));
    for (int i = 0; i < n; ++i) {
        vector<long long> block(nums.begin() + p, nums.begin() + p + n);
        p += (size_t)n;
        if (!validPermutation(block, (int)n)) return "invalid\n";
        for (int j = 0; j < n; ++j) mPref[i][j] = (int)block[j];
    }
    for (int i = 0; i < n; ++i) {
        vector<long long> block(nums.begin() + p, nums.begin() + p + n);
        p += (size_t)n;
        if (!validPermutation(block, (int)n)) return "invalid\n";
        for (int j = 0; j < n; ++j) wPref[i][j] = (int)block[j];
    }
    vector<int> wife = galeShapley(mPref, wPref);
    vector<int> husband = galeShapley(wPref, mPref);
    string out;
    for (int i = 0; i < n; ++i) out += (i ? " " : "") + to_string(wife[i]);
    out += "\n";
    for (int i = 0; i < n; ++i) out += (i ? " " : "") + to_string(husband[i]);
    out += "\n";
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
