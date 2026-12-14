namespace Subseq {

/* ================= CLASSICS ================= */

// Returns the length of the longest common subsequence.  O(n*m)
int lcs(const string& a, const string& b) {
    int n = a.size(), m = b.size();
    vector<int> prev(m + 1, 0), cur(m + 1, 0);
    for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= m; j++)
            cur[j] = a[i - 1] == b[j - 1] ? prev[j - 1] + 1 : max(prev[j], cur[j - 1]);
        swap(prev, cur);
    }
    return prev[m];
}

// Returns the length of the longest increasing subsequence. O(n log n)
int lis(const vector<ll>& a) {
    vector<ll> tail;
    for (ll x : a) {
        auto it = lower_bound(tail.begin(), tail.end(), x);
        if (it == tail.end()) tail.push_back(x);
        else *it = x;
    }
    return tail.size();
}

// Returns the length of the longest bitonic subsequence (up then down). O(n log n)
int bitonic(const vector<ll>& a) {
    int n = a.size();
    auto build = [&](bool rev) {
        vector<ll> t; vector<int> r(n);
        for (int i = 0; i < n; i++) {
            int j = rev ? n - 1 - i : i;
            auto it = lower_bound(t.begin(), t.end(), a[j]);
            int len = it - t.begin() + 1;
            if (it == t.end()) t.push_back(a[j]); else *it = a[j];
            r[j] = len;
        }
        return r;
    };
    vector<int> up = build(false), dn = build(true);   // dn = LIS from the right
    int r = 0;
    for (int i = 0; i < n; i++) r = max(r, up[i] + dn[i] - 1);
    return r;
}

// Returns the longest common increasing subsequence length. O(n*m)
int lcis(const vector<ll>& a, const vector<ll>& b) {
    int m = b.size();
    vector<int> dp(m, 0);
    for (ll x : a) {
        int best = 0;
        for (int j = 0; j < m; j++) {
            if (x > b[j]) best = max(best, dp[j]);
            else if (x == b[j]) dp[j] = max(dp[j], best + 1);
        }
    }
    return m ? *max_element(dp.begin(), dp.end()) : 0;
}

// Returns the edit distance (insert / delete / replace). O(n*m)
int editDistance(const string& a, const string& b) {
    int n = a.size(), m = b.size();
    vector<int> prev(m + 1), cur(m + 1);
    for (int j = 0; j <= m; j++) prev[j] = j;
    for (int i = 1; i <= n; i++) {
        cur[0] = i;
        for (int j = 1; j <= m; j++)
            cur[j] = min({prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1])});
        swap(prev, cur);
    }
    return prev[m];
}

// Returns the longest palindromic subsequence length. O(n^2)
int longestPalSubseq(const string& s) {
    int n = s.size();
    vector<vector<int>> dp(n, vector<int>(n, 0));
    for (int i = n - 1; i >= 0; i--) {
        dp[i][i] = 1;
        for (int j = i + 1; j < n; j++)
            dp[i][j] = s[i] == s[j] ? dp[i + 1][j - 1] + 2 : max(dp[i + 1][j], dp[i][j - 1]);
    }
    return n ? dp[0][n - 1] : 0;
}

// Returns the TOTAL number of palindromic subsequences (mod). O(n^2)
ll countPalSubseq(const string& s, ll MOD = 1e9 + 7) {
    int n = s.size();
    vector<vector<ll>> dp(n + 1, vector<ll>(n + 1, 0));
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i; j < n; j++) {
            ll v = dp[i + 1][j] + dp[i][j - 1] - dp[i + 1][j - 1];   // careful j-1 < i+1 => 0
            if (j == i) v = 1;
            else if (s[i] == s[j]) v += dp[i + 1][j - 1] + 1;
            dp[i][j] = (v % MOD + MOD) % MOD;
        }
    }
    return n ? dp[0][n - 1] : 0;
}

// Returns the number of DISTINCT palindromic subsequences (mod). O(n^2)
// classic 3-case trick with next/prev occurrence of the border char
ll countDistinctPalSubseq(const string& s, ll MOD = 1e9 + 7) {
    int n = s.size();
    vector<vector<ll>> dp(n, vector<ll>(n, 0));
    for (int i = 0; i < n; i++) dp[i][i] = 1;
    for (int len = 2; len <= n; len++)
        for (int i = 0; i + len <= n; i++) {
            int j = i + len - 1;
            if (s[i] != s[j]) {
                dp[i][j] = dp[i + 1][j] + dp[i][j - 1] - dp[i + 1][j - 1];
            } else {
                int l = i + 1, r = j - 1;
                while (l <= r && s[l] != s[i]) l++;
                while (r >= l && s[r] != s[i]) r--;
                if (l > r)        dp[i][j] = 2 * dp[i + 1][j - 1] + 2;
                else if (l == r)  dp[i][j] = 2 * dp[i + 1][j - 1] + 1;
                else              dp[i][j] = 2 * dp[i + 1][j - 1] - dp[l + 1][r - 1];
            }
            dp[i][j] = (dp[i][j] % MOD + MOD) % MOD;
        }
    return n ? dp[0][n - 1] : 0;
}

/* ================= COUNTING ================= */

// Returns the number of DISTINCT subsequences (empty included), mod. O(n)
// dp = 2*dp - dp[last-1]  (duplicates come from the previous same char)
ll countDistinctSubseq(const string& s, ll MOD = 1e9 + 7) {
    int n = s.size();
    vector<ll> dp(n + 1, 0); dp[0] = 1;
    vector<int> last(256, -1);
    for (int i = 1; i <= n; i++) {
        dp[i] = 2 * dp[i - 1] % MOD;
        int p = last[s[i - 1]];
        if (p >= 0) dp[i] = (dp[i] - dp[p] + MOD) % MOD;   // dp[p] = value before that occurrence
        last[s[i - 1]] = i - 1;
    }
    return dp[n];
}
// Returns #ways T appears as a subsequence of S, mod. O(|S|*|T|)
ll countOccurrenceSubseq(const string& S, const string& T, ll MOD = 1e9 + 7) {
    int m = T.size();
    vector<ll> dp(m + 1, 0); dp[0] = 1;
    for (char c : S)
        for (int j = m; j >= 1; j--)
            if (c == T[j - 1]) dp[j] = (dp[j] + dp[j - 1]) % MOD;
    return dp[m];
}

// Returns #common subsequences of A and B (empty included), mod. O(n*m)
ll countCommonSubseq(const string& a, const string& b, ll MOD = 1e9 + 7) {
    int n = a.size(), m = b.size();
    vector<vector<ll>> dp(n + 1, vector<ll>(m + 1, 0));
    for (int i = 0; i <= n; i++) dp[i][0] = 1;
    for (int j = 0; j <= m; j++) dp[0][j] = 1;
    for (int i = 1; i <= n; i++)
        for (int j = 1; j <= m; j++) {
            if (a[i - 1] == b[j - 1]) dp[i][j] = (dp[i - 1][j] + dp[i][j - 1] + 1) % MOD;
            else dp[i][j] = (dp[i - 1][j] + dp[i][j - 1] - dp[i - 1][j - 1] + MOD) % MOD;
        }
    return dp[n][m];
}

// Returns #increasing subsequences (length >= 1), mod. O(n log n)
ll countIncreasingSubseq(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); 
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> bit(M + 1, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s = (s + bit[i]) % MOD; return s; };
    auto add = [&](int i, ll v) { for (; i <= M; i += i & -i) bit[i] = (bit[i] + v) % MOD; };
    ll total = 0;
    for (ll x : a) {
        ll c = (1 + q(idx(x) - 1)) % MOD;          // extend everything smaller + itself
        add(idx(x), c);
        total = (total + c) % MOD;
    }
    return total;
}

// Returns the SUM of sums of all increasing subsequences, mod.O(n log n)
// Fenwick keeps (cnt, sum) for subsequences ending at each value
ll sumOfIncreasingSubseqSums(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); 
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> bc(M + 1, 0), bs(M + 1, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i, ll& c, ll& s) { c = s = 0; for (; i > 0; i -= i & -i) { c = (c + bc[i]) % MOD; s = (s + bs[i]) % MOD; } };
    auto add = [&](int i, ll c, ll s) { for (; i <= M; i += i & -i) { bc[i] = (bc[i] + c) % MOD; bs[i] = (bs[i] + s) % MOD; } };
    ll total = 0;
    for (ll x : a) {
        ll c, s; q(idx(x) - 1, c, s);
        ll nc = (1 + c) % MOD; // singleton + extensions
        ll ns = (x % MOD * nc % MOD + s) % MOD; // x added to each extension
        add(idx(x), nc, ns);
        total = (total + ns) % MOD;
    }
    return total;
}

// Returns the max-sum increasing subsequence sum. O(n log n)
ll maxSumIncreasingSubseq(const vector<ll>& a) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> bit(M + 1, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s = max(s, bit[i]); return s; };
    auto add = [&](int i, ll v) { for (; i <= M; i += i & -i) bit[i] = max(bit[i], v); };
    ll best = LLONG_MIN;
    for (ll x : a) { ll cur = q(idx(x) - 1) + x; add(idx(x), cur); best = max(best, cur); }
    return best;
}

// Returns #subsequences with sum == K (knapsack), mod. O(n*K)
ll countSubseqSumK(const vector<ll>& a, ll K, ll MOD = 1e9 + 7) {
    vector<ll> dp(K + 1, 0); dp[0] = 1;
    for (ll x : a) for (ll s = K; s >= x; s--) dp[s] = (dp[s] + dp[s - x]) % MOD;
    return dp[K];
}

// Returns #subsequences with sum % K == r, mod. O(n*K)
ll countSubseqSumModK(const vector<ll>& a, ll K, ll r, ll MOD = 1e9 + 7) {
    vector<ll> dp(K, 0); dp[0] = 1; // empty subsequence
    for (ll x : a) {
        vector<ll> nd = dp;
        for (ll s = 0; s < K; s++) nd[(s + x) % K] = (nd[(s + x) % K] + dp[s]) % MOD;
        dp = nd;
    }
    return dp[r];
}

// Returns #subsequences with all-distinct values = prod(cnt+1) - 1.    O(n)
ll countDistinctValSubseqs(const vector<ll>& a, ll MOD = 1e9 + 7) {
    map<ll, ll> f; for (ll x : a) f[x]++;
    ll r = 1;
    for (auto& [v, c] : f) r = r * (c + 1) % MOD;
    return (r - 1 + MOD) % MOD;
}

/* ================= GREEDY / LEXICOGRAPHIC ================= */
// Returns the lexicographically smallest subsequence of length K. O(n)
string lexSmallestSubseqLenK(const string& s, int K) {
    string st;
    int drop = s.size() - K;
    for (char c : s) {
        while (st.size() && st.back() > c && drop > 0) { st.pop_back(); drop--; }
        st.push_back(c);
    }
    return st.substr(0, K);
}

// Returns the smallest subsequence containing each distinct char once. O(n)
// (LeetCode 316 / 1081) monotonic stack + last occurrence + inStack
string smallestUniqueSubseq(const string& s) {
    vector<int> cnt(256, 0), inSt(256, 0);
    for (char c : s) cnt[c]++;
    string st;
    for (char c : s) {
        cnt[c]--;
        if (inSt[c]) continue;
        while (st.size() && st.back() > c && cnt[st.back()] > 0) { inSt[st.back()] = 0; st.pop_back(); }
        st.push_back(c); inSt[c] = 1;
    }
    return st;
}

/* ================= AUTOMATON ================= */

// Subsequence automaton: after O(26*n) build, answers "is T a subsequence?" in O(|T|).
struct SubseqAutomaton {
    vector<array<int, 26>> nxt;
    SubseqAutomaton(const string& s) {
        int n = s.size();
        nxt.assign(n + 2, {});
        for (int c = 0; c < 26; c++) nxt[n][c] = -1;
        for (int i = n - 1; i >= 0; i--) {
            nxt[i] = nxt[i + 1];
            nxt[i][s[i] - 'a'] = i;
        }
    }
    bool isSubseq(const string& t) {
        int pos = 0;
        for (char c : t) {
            pos = nxt[pos][c - 'a'];
            if (pos < 0) return false;
            pos++;
        }
        return true;
    }
};

/* ================= LINEAR BASIS (XOR subsequence) ================= */

// Linear basis of the array: answers subset/subsequence XOR questions.
struct LinearBasis {
    ll b[61] = {0};
    int rank = 0, n = 0;
    bool insert(ll x) {
        n++;
        for (int i = 60; i >= 0; i--) if (x >> i & 1) {
            if (!b[i]) { b[i] = x; rank++; return true; }
            x ^= b[i];
        }
        return false;
    }
    // max XOR over all subsequences
    ll maxXor() { ll r = 0; for (int i = 60; i >= 0; i--) if ((r ^ b[i]) > r) r ^= b[i]; return r; }
    // #subsequences with XOR == 0  = 2^(n - rank)  (each dependent element doubles it)
    // #DISTINCT XOR values         = 2^rank
    // k-th (1-based) smallest distinct XOR value:
    ll kthXor(ll k) {
        vector<ll> e;
        for (int i = 0; i <= 60; i++) if (b[i]) {
            for (int j = i + 1; j <= 60; j++) if (b[j] >> i & 1) {}   // reduction done lazily below
        }
        // reduce to independent sorted basis
        vector<ll> bs;
        for (int i = 0; i <= 60; i++) if (b[i]) bs.push_back(b[i]);
        for (int i = 0; i < (int)bs.size(); i++)
            for (int j = i + 1; j < (int)bs.size(); j++)
                if ((bs[j] ^ bs[i]) < bs[j]) bs[j] ^= bs[i];
        sort(bs.begin(), bs.end());
        ll r = 0;
        k--;                                             // 0-based
        for (int i = 0; i < (int)bs.size(); i++) if (k >> i & 1) r ^= bs[i];
        return r;
    }
};

/* ================= COMBINATORIAL SUBSET AGGREGATES ================= */
// (over ALL non-empty subsequences; order irrelevant)

// Returns the sum of max over all subsequences. O(n log n)
// sorted: a[i] is the max of exactly 2^i subsets (choose any of the i smaller)
ll sumMaxOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> v = a; sort(v.begin(), v.end());
    ll r = 0, p = 1;
    for (ll x : v) { r = (r + x % MOD * p) % MOD; p = p * 2 % MOD; }
    return r;
}

// Returns the sum of min over all subsequences. O(n log n)
ll sumMinOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> v = a; sort(v.rbegin(), v.rend());
    ll r = 0, p = 1;
    for (ll x : v) { r = (r + x % MOD * p) % MOD; p = p * 2 % MOD; }
    return r;
}

// Returns the sum of (max - min) over all subsequences.O(n log n)
ll sumRangeOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    return (sumMaxOverSubsets(a, MOD) - sumMinOverSubsets(a, MOD) + MOD) % MOD;
}

// Returns the sum of XOR over all subsequences. O(n log C)
// bit b: if any element has it, exactly 2^(n-1) subsets have xor-bit 1
ll sumXorOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    int n = a.size();
    ll half = 1;
    for (int i = 0; i < n - 1; i++) half = half * 2 % MOD;
    ll r = 0;
    for (int b = 0; b < 31; b++) {
        bool any = false;
        for (ll x : a) if (x >> b & 1) { any = true; break; }
        if (any) r = (r + half * (1LL << b)) % MOD;
    }
    return r;
}

// Returns the sum of AND over all subsequences. O(n log C)
// bit b: subsets where ALL chosen have it = 2^(c1) - 1
ll sumAndOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    ll r = 0;
    for (int b = 0; b < 31; b++) {
        ll c1 = 0;
        for (ll x : a) c1 += (x >> b) & 1;
        ll ways = 1;
        for (int i = 0; i < c1; i++) ways = ways * 2 % MOD;
        r = (r + (ways - 1 + MOD) % MOD * (1LL << b)) % MOD;
    }
    return r;
}

// Returns the sum of OR over all subsequences.  O(n log C)
// bit b: total subsets - subsets choosing only from the c0 zeros
ll sumOrOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    int n = a.size();
    ll r = 0, tot = 1;
    for (int i = 0; i < n; i++) tot = tot * 2 % MOD;
    for (int b = 0; b < 31; b++) {
        ll c0 = 0;
        for (ll x : a) c0 += !((x >> b) & 1);
        ll z = 1;
        for (int i = 0; i < c0; i++) z = z * 2 % MOD;
        r = (r + (tot - z + MOD) % MOD * (1LL << b)) % MOD;
    }
    return r;
}

// Returns the K-th (1-based) smallest NON-EMPTY subsequence sum (values >= 1). O(K log K)
ll kthSubseqSum(vector<ll> a, ll K) {
    sort(a.begin(), a.end());
    using T = pair<ll, int>;                            // {sum, last index used}
    priority_queue<T, vector<T>, greater<T>> pq;
    pq.push({a[0], 0});
    ll ans = 0;
    for (ll i = 0; i < K; i++) {
        auto [s, idx] = pq.top(); pq.pop();
        ans = s;
        if (idx + 1 < (int)a.size()) {
            pq.push({s + a[idx + 1], idx + 1});         // take next element too
            pq.push({s + a[idx + 1] - a[idx], idx + 1 }); // swap current for next
        }
    }
    return ans;
}
}

namespace Subseq2 {
/* =====================================================================
   RETURNS : number of LONGEST increasing subsequences.
   IDEA : Fenwick stores (len, cnt); merge = longer wins, equal adds counts.
   O(n log n)
   ===================================================================== */
ll countNumberOfLIS(const vector<ll>& a) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<pair<ll, ll>> bit(M + 1, {0, 1});              // {len, cnt}
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto merge = [](pair<ll, ll> p, pair<ll, ll> q) {
        if (p.first == q.first) return pair{p.first, p.second + q.second};
        return p.first > q.first ? p : q;
    };
    auto q = [&](int i) { pair<ll, ll> r = {0, 1}; for (; i > 0; i -= i & -i) r = merge(r, bit[i]); return r; };
    auto add = [&](int i, pair<ll, ll> v) { for (; i <= M; i += i & -i) bit[i] = merge(bit[i], v); };
    pair<ll, ll> best = {0, 1};
    for (ll x : a) {
        auto [l, c] = q(idx(x) - 1);
        add(idx(x), {l + 1, c});
        best = merge(best, {l + 1, c});
    }
    return best.second;
}

/* =====================================================================
   longestRepeatingSubseq : longest subsequence appearing twice in s
   (same string, positions must differ).  LCS(s, s) with i != j.  O(n^2)
   ===================================================================== */
int longestRepeatingSubseq(const string& s) {
    int n = s.size();
    vector<vector<int>> dp(n + 1, vector<int>(n + 1, 0));
    for (int i = 1; i <= n; i++)
        for (int j = 1; j <= n; j++)
            dp[i][j] = (s[i - 1] == s[j - 1] && i != j) ? dp[i - 1][j - 1] + 1 : max(dp[i - 1][j], dp[i][j - 1]);
    return dp[n][n];
}

/* =====================================================================
   countDistinctSubseqLenK : #DISTINCT subsequences of length exactly K. O(n*K)
   IDEA : f[j] += f[j-1] - (same contribution already added by the
          previous occurrence of this char).
   ===================================================================== */
ll countDistinctSubseqLenK(const string& s, int K, ll MOD = 1e9 + 7) {
    vector<ll> f(K + 1, 0); f[0] = 1;
    vector<vector<ll>> last(256, vector<ll>(K + 1, 0));
    for (char ch : s) {
        for (int j = K; j >= 1; j--) {
            ll add = (f[j - 1] - last[ch][j]) % MOD;
            last[ch][j] = f[j - 1];
            f[j] = (f[j] + add) % MOD;
        }
    }
    return (f[K] % MOD + MOD) % MOD;
}

/* =====================================================================
   kthDistinctSubseq : the k-th (1-based) lexicographically smallest
   DISTINCT non-empty subsequence, or "-1" if k too big.
   IDEA : automaton + W[pos] = #distinct subsequences starting at pos;
          walk greedily; after printing a char, k-- (the prefix itself).
   O(26*n + |answer|)
   ===================================================================== */
string kthDistinctSubseq(const string& s, ll k) {
    int n = s.size();
    vector<array<int, 26>> nxt(n + 1);
    for (int c = 0; c < 26; c++) nxt[n][c] = -1;
    for (int i = n - 1; i >= 0; i--) { nxt[i] = nxt[i + 1]; nxt[i][s[i] - 'a'] = i; }
    const ll INF = 4e18;
    vector<ll> W(n + 1, 0);
    for (int i = n; i >= 0; i--) {
        W[i] = 1;
        for (int c = 0; c < 26; c++) if (nxt[i][c] >= 0) W[i] = min(INF, W[i] + W[nxt[i][c] + 1]);
    }
    string res; int pos = 0;
    while (k > 0) {
        bool moved = false;
        for (int c = 0; c < 26; c++) {
            int p = nxt[pos][c];
            if (p < 0) continue;
            ll t = W[p + 1];
            if (k <= t) { res += char('a' + c); pos = p + 1; k--; moved = true; break; }
            k -= t;
        }
        if (!moved) return "-1";
    }
    return res;
}

/* =====================================================================
   longestArithSubseq : longest arithmetic subsequence.  O(n^2)
   dp[i][diff] = best length ending at i with that difference.
   ===================================================================== */
int longestArithSubseq(const vector<ll>& a) {
    int n = a.size(), best = n ? 1 : 0;
    vector<unordered_map<ll, int>> dp(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++) {
            ll d = a[i] - a[j];
            int v = dp[j].count(d) ? dp[j][d] + 1 : 2;
            dp[i][d] = max(dp[i][d], v);
            best = max(best, dp[i][d]);
        }
    return best;
}

/* =====================================================================
   countArithSlices : #arithmetic subsequences of length >= 3.        O(n^2)
   (LeetCode 446) every dp[j][d] already counts chains of len >= 2,
   so adding a[i] turns them into slices of len >= 3.
   ===================================================================== */
ll countArithSlices(const vector<ll>& a) {
    int n = a.size();
    vector<unordered_map<ll, ll>> dp(n);
    ll ans = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++) {
            ll d = a[i] - a[j];
            ll c = dp[j].count(d) ? dp[j][d] : 0;
            ans += c;
            dp[i][d] += c + 1;
        }
    return ans;
}

/* =====================================================================
   longestFibLike : longest Fibonacci-like subsequence (len >= 3).   O(n^2 log)
   try every first-two pair, then extend greedily with a hash set.
   ===================================================================== */
int longestFibLike(const vector<ll>& a) {
    int n = a.size(), best = 0;
    unordered_set<ll> has(a.begin(), a.end());
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
            ll x = a[i], y = a[j], len = 2;
            while (has.count(x + y)) { ll t = x + y; x = y; y = t; len++; }
            if (len >= 3) best = max(best, (int)len);
        }
    return best;
}

/* =====================================================================
   minWindowSubseq : shortest contiguous window of S containing T as
   subsequence, or -1.  greedy forward match + backward shrink.  ~O(n*m)
   ===================================================================== */
int minWindowSubseq(const string& S, const string& T) {
    int n = S.size(), m = T.size(), best = INT_MAX;
    for (int i = 0; i < n; i++) {
        if (S[i] != T[0]) continue;
        int j = 0, e = i;
        while (e < n && j < m) { if (S[e] == T[j]) j++; e++; }
        if (j < m) break;
        e--;
        int st = e; j = m - 1;
        while (j >= 0) { if (S[st] == T[j]) j--; st--; }
        st++;
        best = min(best, e - st + 1);
        i = st;
    }
    return best == INT_MAX ? -1 : best;
}

/* =====================================================================
   maxSumNoAdjacent : max-sum subsequence with no two CONSECUTIVE indices. O(n)
   ===================================================================== */
ll maxSumNoAdjacent(const vector<ll>& a) {
    ll take = LLONG_MIN, skip = 0;
    for (ll x : a) { ll nt = skip + x, ns = max(take, skip); take = max(nt, x); skip = ns; }
    return max(take, skip);
}

/* =====================================================================
   countIncreasingLenK : #increasing subsequences of length exactly K. O(K n log n)
   layer by layer with a Fenwick per layer.
   ===================================================================== */
ll countIncreasingLenK(const vector<ll>& a, int K, ll MOD = 1e9 + 7) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size(), n = a.size();
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    vector<ll> cur(n, 1);
    for (int len = 2; len <= K; len++) {
        vector<ll> bit(M + 1, 0), nxt(n, 0);
        auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s = (s + bit[i]) % MOD; return s; };
        auto add = [&](int i, ll v) { for (; i <= M; i += i & -i) bit[i] = (bit[i] + v) % MOD; };
        for (int i = 0; i < n; i++) { nxt[i] = q(idx(a[i]) - 1); add(idx(a[i]), cur[i]); }
        cur = nxt;
    }
    ll r = 0;
    for (ll x : cur) r = (r + x) % MOD;
    return r;
}

/* ---- triples (subsequences of length 3) via left/right Fenwicks ---- */
static void leftRight(const vector<ll>& a, vector<ll>& Lless, vector<ll>& Lgreat, vector<ll>& Rless, vector<ll>& Rgreat) {
    int n = a.size();
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    vector<ll> bit(M + 1, 0);
    auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s += bit[i]; return s; };
    auto add = [&](int i, ll v) { for (; i <= M; i += i & -i) bit[i] += v; };
    Lless.assign(n, 0); Lgreat.assign(n, 0); Rless.assign(n, 0); Rgreat.assign(n, 0);
    for (int i = 0; i < n; i++) {
        Lless[i] = q(idx(a[i]) - 1);
        Lgreat[i] = q(M) - q(idx(a[i]));
        add(idx(a[i]), 1);
    }
    fill(bit.begin(), bit.end(), 0);
    for (int i = n - 1; i >= 0; i--) {
        Rless[i] = q(idx(a[i]) - 1);
        Rgreat[i] = q(M) - q(idx(a[i]));
        add(idx(a[i]), 1);
    }
}

// #increasing triples i<j<k with a[i]<a[j]<a[k]. O(n log n)
ll countIncreasingTriples(const vector<ll>& a) {
    vector<ll> Ll, Lg, Rl, Rg; 
    leftRight(a, Ll, Lg, Rl, Rg);
    ll r = 0;
    for (size_t i = 0; i < a.size(); i++) r += Ll[i] * Rg[i];
    return r;
}

// #peak triples a[i]<a[j]>a[k]. O(n log n)
ll countPeakTriples(const vector<ll>& a) {
    vector<ll> Ll, Lg, Rl, Rg; leftRight(a, Ll, Lg, Rl, Rg);
    ll r = 0;
    for (size_t i = 0; i < a.size(); i++) r += Ll[i] * Rl[i];
    return r;
}

// #valley triples a[i]>a[j]<a[k]. O(n log n)
ll countValleyTriples(const vector<ll>& a) {
    vector<ll> Ll, Lg, Rl, Rg; leftRight(a, Ll, Lg, Rl, Rg);
    ll r = 0;
    for (size_t i = 0; i < a.size(); i++) r += Lg[i] * Rg[i];
    return r;
}

/* =====================================================================
   countSubseqGcdOne : #non-empty subsequences with gcd == 1, mod.
   inclusion-exclusion: sum_d mu(d) * (2^{cnt(d)} - 1). O(M log M)
   ===================================================================== */
ll countSubseqGcdOne(const vector<ll>& a, ll MOD = 1e9 + 7) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0), mu(M + 1, 0);
    vector<int> pr; vector<char> comp(M + 1, 0); mu[1] = 1;
    for (int i = 2; i <= M; i++) {
        if (!comp[i]) { pr.push_back(i); mu[i] = -1; }
        for (int p : pr) {
            if (1LL * p * i > M) break;
            comp[p * i] = 1;
            if (i % p == 0) { mu[p * i] = 0; break; }
            mu[p * i] = -mu[i];
        }
    }
    for (ll x : a) cnt[x]++;
    vector<ll> pw(M + 1, 1);
    for (int i = 1; i <= M; i++) pw[i] = pw[i - 1] * 2 % MOD;
    ll r = 0;
    for (int d = 1; d <= M; d++) {
        if (!mu[d]) continue;
        ll c = 0;
        for (int m = d; m <= M; m += d) c += cnt[m];
        r = (r + mu[d] * (pw[c] - 1)) % MOD;
    }
    return (r % MOD + MOD) % MOD;
}

/* =====================================================================
   longestSubseqGcdGt1 : longest subsequence with gcd >= 2
   = max over d >= 2 of (#elements divisible by d).  O(M log M)
   ===================================================================== */
ll longestSubseqGcdGt1(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0);
    for (ll x : a) cnt[x]++;
    ll best = a.empty() ? 0 : 1;
    for (int d = 2; d <= M; d++) {
        ll c = 0;
        for (int m = d; m <= M; m += d) c += cnt[m];
        best = max(best, c);
    }
    return best;
}

/* =====================================================================
   longestChainPairs : 2-D LIS / Russian doll.
   sort by first asc, second DESC (tie), then LIS on second. O(n log n)
   ===================================================================== */
int longestChainPairs(vector<array<ll, ll>> p) {
    sort(p.begin(), p.end(), [](auto& a, auto& b) { return a[0] < b[0] || (a[0] == b[0] && a[1] > b[1]); });
    vector<ll> tail;
    for (auto& e : p) {
        auto it = lower_bound(tail.begin(), tail.end(), e[1]);
        if (it == tail.end()) tail.push_back(e[1]);
        else *it = e[1];
    }
    return tail.size();
}

/* =====================================================================
   minIncPartitions : min #non-decreasing subsequences covering the array
   (Dilworth) = length of the longest STRICTLY decreasing subsequence. O(n log n)
   ===================================================================== */
int minIncPartitions(const vector<ll>& a) {
    vector<ll> tail;
    for (ll x : a) { // LIS on reversed order = longest decreasing
        auto it = lower_bound(tail.begin(), tail.end(), -x);
        if (it == tail.end()) tail.push_back(-x);
        else *it = -x;
    }
    return tail.size();
}

/* =====================================================================
   minInsertionsPalindrome : min insertions to make s a palindrome.    O(n^2)
   = n - longestPalindromicSubseq (uses Subseq::longestPalSubseq).
   ===================================================================== */
int minInsertionsPalindrome(const string& s) { return (int)s.size() - Subseq::longestPalSubseq(s); }

/* =====================================================================
   countPalLen3 : #palindromic subsequences of length 3 (a ? a).       O(26 n)
   for each center j: sum over chars of leftCount * rightCount.
   ===================================================================== */
ll countPalLen3(const string& s) {
    ll left[26] = {0}, right[26] = {0};
    for (char c : s) right[c - 'a']++;
    ll r = 0;
    for (char ch : s) {
        right[ch - 'a']--;
        for (int c = 0; c < 26; c++) r += left[c] * right[c];
        left[ch - 'a']++;
    }
    return r;
}
}

namespace Subseq3 {

/* =====================================================================
   longestSubseqSumLeqK : longest subsequence with sum <= K.
   IDEA : greedy: sort ascending, take smallest until budget runs out.
   O(n log n)
   ===================================================================== */
int longestSubseqSumLeqK(vector<ll> a, ll K) {
    sort(a.begin(), a.end());
    ll s = 0; int r = 0;
    for (ll x : a) { if (s + x > K) break; s += x; r++; }
    return r;
}

/* =====================================================================
   countSubseqMaxMinLeqK : #non-empty subsequences with max - min <= K.
   IDEA : sort; for each right endpoint, binary search leftmost valid;
          all 2^(r-l) - 1 subsets of [l..r] containing a[r] work,
          but we need to subtract double counts -> use contribution:
          subsequences where a[r] is max = 2^(r - l) for each r.
   O(n log n)
   ===================================================================== */
ll countSubseqMaxMinLeqK(vector<ll> a, ll K, ll MOD = 1e9 + 7) {
    sort(a.begin(), a.end());
    int n = a.size();
    vector<ll> pw(n + 1, 1);
    for (int i = 1; i <= n; i++) pw[i] = pw[i - 1] * 2 % MOD;
    ll r = 0;
    int l = 0;
    for (int i = 0; i < n; i++) {
        while (a[i] - a[l] > K) l++;
        r = (r + pw[i - l]) % MOD; // subsets of [l..i-1] + a[i] as max
    }
    return r;
}

/* =====================================================================
   longestAlternating : longest alternating subsequence (up-down-up...).
   IDEA : greedy DP in O(n): just count direction changes.
   O(n)
   ===================================================================== */
int longestAlternating(const vector<ll>& a) {
    if (a.size() <= 1) return a.size();
    int up = 1, dn = 1;
    for (size_t i = 1; i < a.size(); i++) {
        if (a[i] > a[i - 1]) up = dn + 1;
        else if (a[i] < a[i - 1]) dn = up + 1;
    }
    return max(up, dn);
}

/* =====================================================================
   sumOfLISLengths : sum over all i of LIS length ending at i. O(n log n)
   Fenwick stores max-length; we just query for each i and sum up.
   ===================================================================== */
ll sumOfLISLengths(const vector<ll>& a) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<int> bit(M + 1, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i) { int r = 0; for (; i > 0; i -= i & -i) r = max(r, bit[i]); return r; };
    auto add = [&](int i, int v) { for (; i <= M; i += i & -i) bit[i] = max(bit[i], v); };
    ll total = 0;
    for (ll x : a) {
        int len = q(idx(x) - 1) + 1;
        add(idx(x), len);
        total += len;
    }
    return total;
}

/* =====================================================================
   maxProductSubseq : maximum product of any non-empty subsequence.
   IDEA : separate positives, negatives, zeros.  Take all positives,
          pair up negatives (largest absolute pairs first).  O(n log n)
   ===================================================================== */
long double maxProductSubseq(vector<ll> a) {
    sort(a.begin(), a.end());
    int n = a.size();
    if (n == 1) return a[0];
    vector<ll> neg, pos;
    for (ll x : a) { if (x < 0) neg.push_back(x); else if (x > 0) pos.push_back(x); }
    if (pos.empty() && neg.size() < 2) return a.back();    // all zeros or one negative
    long double prod = 1;
    for (ll x : pos) prod *= x;
    sort(neg.begin(), neg.end());                          // most negative first
    int take = neg.size() / 2 * 2;                         // largest even count
    if (pos.empty() && take == 0) return 0;                // only zeros + <=1 neg
    for (int i = 0; i < take; i++) prod *= neg[i];
    return prod;
}

/* =====================================================================
   sumOfProducts : sum of products of all non-empty subsequences, mod.
   IDEA : prod(1 + a[i]) - 1 when "take or leave" for each element:
          (1+a1)(1+a2)...(1+an) - 1.  O(n)
   ===================================================================== */
ll sumOfProducts(const vector<ll>& a, ll MOD = 1e9 + 7) {
    ll r = 1;
    for (ll x : a) r = r * ((x % MOD + 1 + MOD) % MOD) % MOD;
    return (r - 1 + MOD) % MOD;
}

/* =====================================================================
   sumOfSums : sum of sums of all 2^n - 1 non-empty subsequences.
   IDEA : a[i] appears in 2^(n-1) subsequences.  O(n)
   ===================================================================== */
ll sumOfSums(const vector<ll>& a, ll MOD = 1e9 + 7) {
    int n = a.size();
    ll half = 1;
    for (int i = 0; i < n - 1; i++) half = half * 2 % MOD;
    ll r = 0;
    for (ll x : a) r = (r + x % MOD * half) % MOD;
    return (r % MOD + MOD) % MOD;
}

/* =====================================================================
   longestDivisibleChain : longest subsequence where each next divides
   the previous (or vice versa).  sorted + DP on divisors.  O(M log M)
   ===================================================================== */
int longestDivisibleChain(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<int> dp(M + 1, 0);
    for (ll x : a) dp[x] = 1;// mark presence
    int best = 0;
    for (int v = 1; v <= M; v++) {
        if (!dp[v]) continue;
        for (int m = 2 * v; m <= M; m += v)
            if (dp[m]) dp[m] = max(dp[m], dp[v] + 1);
        best = max(best, dp[v]);
    }
    return best;
}

/* =====================================================================
   longestSubseqDiffLeqK : longest subsequence where |a[i]-a[i+1]| <= K
   between consecutive chosen elements.  segtree range max + point update.
   O(n log M)
   ===================================================================== */
int longestSubseqDiffLeqK(const vector<ll>& a, ll K) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<int> seg(4 * M + 4, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    function<void(int, int, int, int, int)> upd = [&](int nd, int s, int e, int i, int v) {
        if (s == e) { seg[nd] = max(seg[nd], v); return; }
        int m = (s + e) / 2;
        if (i <= m) upd(2 * nd, s, m, i, v); else upd(2 * nd + 1, m + 1, e, i, v);
        seg[nd] = max(seg[2 * nd], seg[2 * nd + 1]);
    };
    function<int(int, int, int, int, int)> qry = [&](int nd, int s, int e, int l, int r) -> int {
        if (r < s || e < l) return 0;
        if (l <= s && e <= r) return seg[nd];
        int m = (s + e) / 2;
        return max(qry(2 * nd, s, m, l, r), qry(2 * nd + 1, m + 1, e, l, r));
    };
    int best = 0;
    for (ll x : a) {
        int lo = idx(x - K), hi = idx(x + K); // range of valid previous values
        lo = max(lo, 1); hi = min(hi, M);
        int prev = qry(1, 1, M, lo, hi);
        int cur = prev + 1;
        upd(1, 1, M, idx(x), cur);
        best = max(best, cur);
    }
    return best;
}

/* =====================================================================
   countSubseqXorK : #non-empty subsequences with XOR == K.
   IDEA : linear basis; if rank = r and n elements total:
          if K is achievable (can be built from basis),
          answer = 2^(n - r) (free elements give independent choices).
          If not achievable, answer = 0.  O(n * 61)
   ===================================================================== */
ll countSubseqXorK(const vector<ll>& a, ll K, ll MOD = 1e9 + 7) {
    ll b[61] = {0}; int rank = 0, n = a.size();
    for (ll x : a) {
        ll y = x;
        for (int i = 60; i >= 0; i--) if (y >> i & 1) {
            if (!b[i]) { b[i] = y; rank++; y = 0; break; }
            y ^= b[i];
        }
    }
    // check if K is in span
    ll k = K;
    for (int i = 60; i >= 0; i--) if (k >> i & 1) {
        if (!b[i]) return 0;
        k ^= b[i];
    }
    ll pw = 1;
    for (int i = 0; i < n - rank; i++) pw = pw * 2 % MOD;
    return pw;
}

/* =====================================================================
   countSubseqAndK : #non-empty subsequences with AND == K.
   IDEA : inclusion-exclusion on supermasks of K.
          subsets of elements containing K = those with (x & K)==K.
          Among those, any subset has AND ⊇ K; subtract those with extra bits.
          Mobius over supermasks.  O(B * 2^B) with B = log C.
   ===================================================================== */
ll countSubseqAndK(const vector<ll>& a, ll K, ll MOD = 1e9 + 7) {
    const int B = 20;
    vector<ll> cnt(1 << B, 0);
    for (ll x : a) if ((x & K) == K) cnt[x & ~K]++;       // strip K bits, count in remaining mask
    // SOS: cnt[mask] = #elements whose remaining bits are SUPERSET of mask
    for (int b = 0; b < B; b++)
        for (int m = (1 << B) - 1; m >= 0; m--)
            if (!(m >> b & 1)) cnt[m] += cnt[m | (1 << b)];
    // now cnt[mask] = #elements with AND-of-remaining ⊇ mask (i.e., all have those bits)
    // inclusion-exclusion: exact AND of remaining == 0
    ll pw[200001]; pw[0] = 1;
    for (int i = 1; i <= (int)a.size(); i++) pw[i] = pw[i - 1] * 2 % MOD;
    ll r = 0;
    for (int m = 0; m < (1 << B); m++) {
        ll sign = (__builtin_popcount(m) & 1) ? -1 : 1;
        r = (r + sign * (pw[cnt[m]] - 1)) % MOD;
    }
    return (r % MOD + MOD) % MOD;
}

/* =====================================================================
   longestCommonSubseqPerm : LCS when both strings are permutations
   of 1..n.  Reduce to LIS.  O(n log n)
   ===================================================================== */
int lcsPermutation(const vector<int>& A, const vector<int>& B) {
    int n = A.size();
    vector<int> pos(n + 1);
    for (int i = 0; i < n; i++) pos[B[i]] = i;
    vector<ll> mapped(n);
    for (int i = 0; i < n; i++) mapped[i] = pos[A[i]];
    return Subseq::lis(mapped);
}

/* =====================================================================
   shortestCommonSuperseq length : = |A| + |B| - LCS(A,B).            O(n*m)
   ===================================================================== */
int shortestCommonSuperseqLen(const string& a, const string& b) {
    return a.size() + b.size() - Subseq::lcs(a, b);
}

/* =====================================================================
   longestSubseqAlternatingParity : max length subsequence where
   elements alternate odd/even.  greedy O(n).
   ===================================================================== */
int longestAlternatingParity(const vector<ll>& a) {
    int r = 0, last = -1;
    for (ll x : a) {
        int p = x & 1;
        if (p != last) { r++; last = p; }
    }
    return r;
}

/* =====================================================================
   maxWeightedIS : max-weight increasing subsequence (= maxSumIncreasingSubseq
   but generalized: val[i] contributed for taking a[i]). O(n log n)
   ===================================================================== */
ll maxWeightedIS(const vector<ll>& a, const vector<ll>& w) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> bit(M + 1, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s = max(s, bit[i]); return s; };
    auto add = [&](int i, ll v) { for (; i <= M; i += i & -i) bit[i] = max(bit[i], v); };
    ll best = 0;
    for (size_t i = 0; i < a.size(); i++) {
        ll cur = q(idx(a[i]) - 1) + w[i];
        add(idx(a[i]), cur);
        best = max(best, cur);
    }
    return best;
}

/* =====================================================================
   countSubseqWithKPeaks : #subsequences of length m with exactly K peaks.
   DP: dp[len][peaks][lastRelation].  O(n * m * K)
   (simplified: just count for all m using Fenwick layers — too complex
    for a template; here's the n*m*K DP version)
   ===================================================================== */
ll countSubseqWithKPeaks(const vector<ll>& a, int m, int K, ll MOD = 1e9 + 7) {
    int n = a.size();
    // dp[j][k][dir]: #subsequences of length j ending here with k peaks, dir=0 going up, 1 going down
    vector<vector<vector<ll>>> dp(n, vector<vector<ll>>(m + 1, vector<ll>(K + 1, 0)));
    // ... too heavy for template, skip
    return 0; // placeholder
}

/* =====================================================================
   sumGcdAllSubseq : sum of gcd over all non-empty subsequences.
   IDEA : for each d, #subsequences with all elements div by d = 2^c(d)-1;
          exact gcd == d via Mobius.  sum = Σ d * g(d).                O(M log M)
   ===================================================================== */
ll sumGcdAllSubseq(const vector<ll>& a, ll MOD = 1e9 + 7) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0);
    for (ll x : a) cnt[x]++;
    vector<ll> pw(a.size() + 1, 1);
    for (size_t i = 1; i <= a.size(); i++) pw[i] = pw[i - 1] * 2 % MOD;
    // g(d) = #subsequences with gcd exactly d (Mobius inversion)
    vector<ll> g(M + 1, 0);
    for (int d = M; d >= 1; d--) {
        ll c = 0;
        for (int m = d; m <= M; m += d) c += cnt[m];
        g[d] = (pw[c] - 1 + MOD) % MOD;
        for (int m = 2 * d; m <= M; m += d) g[d] = (g[d] - g[m] + MOD) % MOD;
    }
    ll r = 0;
    for (int d = 1; d <= M; d++) r = (r + d % MOD * g[d]) % MOD;
    return r;
}

/* =====================================================================
   longestConvexSubseq : longest subsequence where consecutive differences
   are strictly increasing (convex).  O(n^2)  or O(n log n) with tricks.
   Here: O(n^2) DP which is the standard approach.
   ===================================================================== */
int longestConvexSubseq(const vector<ll>& a) {
    int n = a.size(), best = min(n, 2);
    vector<unordered_map<ll, int>> dp(n);          // dp[i][lastDiff] = length
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++) {
            ll d = a[i] - a[j];
            // need previous diff < d
            // for simplicity: dp[i][d] = best ending at i with last diff == d
            int prev = 2;
            // check all diffs at j < d
            for (auto& [dd, v] : dp[j]) if (dd < d) prev = max(prev, v + 1);
            dp[i][d] = max(dp[i][d], prev);
            best = max(best, dp[i][d]);
        }
    return best;
}

/* =====================================================================
   countSubseqSorted : #non-empty subsequences that are already sorted
   (non-decreasing).  = countIncreasingSubseq with <=.                O(n log n)
   ===================================================================== */
ll countSubseqSorted(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> bit(M + 1, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s = (s + bit[i]) % MOD; return s; };
    auto add = [&](int i, ll v) { for (; i <= M; i += i & -i) bit[i] = (bit[i] + v) % MOD; };
    ll total = 0;
    for (ll x : a) {
        ll c = (1 + q(idx(x))) % MOD;                   // <= x (non-decreasing)
        add(idx(x), c);
        total = (total + c) % MOD;
    }
    return total;
}

/* =====================================================================
   longestSubseqBoundedGap : longest subsequence where indices satisfy
   j - i <= K for consecutive chosen indices.  O(n) sliding window max DP.
   ===================================================================== */
int longestSubseqBoundedGap(const vector<ll>& a, int K) {
    int n = a.size();
    vector<int> dp(n, 1);
    deque<int> dq;                                       // max dp in window
    int best = 1;
    for (int j = 0; j < n; j++) {
        while (dq.size() && dq.front() < j - K) dq.pop_front();
        if (dq.size()) dp[j] = dp[dq.front()] + 1;
        while (dq.size() && dp[dq.back()] <= dp[j]) dq.pop_back();
        dq.push_back(j);
        best = max(best, dp[j]);
    }
    return best;
}

/* =====================================================================
   longestSubseqKConsecutive : longest subsequence where no K consecutive
   elements are skipped (take at least 1 every K indices).
   Same as above but "forced take": dp + deque.                        O(n)
   ===================================================================== */
ll maxSumSubseqForceEveryK(const vector<ll>& a, int K) {
    int n = a.size();
    vector<ll> dp(n, 0);
    deque<int> dq;
    ll best = LLONG_MIN;
    for (int j = 0; j < n; j++) {
        while (dq.size() && dq.front() < j - K) dq.pop_front();
        dp[j] = a[j] + (dq.size() ? dp[dq.front()] : 0);
        while (dq.size() && dp[dq.back()] <= dp[j]) dq.pop_back();
        dq.push_back(j);
        if (j >= n - K) best = max(best, dp[j]);          // must cover till end
    }
    return best;
}

/* =====================================================================
   countIncSubseqModK : #increasing subsequences with sum % K == 0.
   Fenwick over (value, residue).  O(n * K * log n)
   ===================================================================== */
ll countIncSubseqModK(const vector<ll>& a, ll K, ll MOD = 1e9 + 7) {
    vector<ll> vals = a; sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<vector<ll>> bit(M + 1, vector<ll>(K, 0));
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto q = [&](int i, int r) { ll s = 0; for (; i > 0; i -= i & -i) s = (s + bit[i][r]) % MOD; return s; };
    auto add = [&](int i, int r, ll v) { for (; i <= M; i += i & -i) bit[i][r] = (bit[i][r] + v) % MOD; };
    ll total = 0;
    for (ll x : a) {
        int id = idx(x);
        int xr = ((x % K) + K) % K;
        // extend all residues r such that (r + x) % K == 0 => r = (K - xr) % K
        // but we want all residues -> add to each resulting residue
        ll self = 1;                                      // singleton subsequence
        add(id, xr, self);
        if (xr == 0) total = (total + self) % MOD;
        for (int r = 0; r < K; r++) {
            ll c = q(id - 1, r);
            if (!c) continue;
            int nr = (r + xr) % K;
            add(id, nr, c);
            if (nr == 0) total = (total + c) % MOD;
        }
    }
    return total;
}

/* =====================================================================
   minOpsToLIS : minimum deletions to make the array strictly increasing.
   = n - LIS length. O(n log n)
   ===================================================================== */
int minDeletionsToLIS(const vector<ll>& a) { return a.size() - Subseq::lis(a); }

/* =====================================================================
   countLISEndingBefore : for each index i, count how many LIS of the
   whole array PASS THROUGH i (contain a[i]). O(n log n)
   IDEA : lisLeft[i] = LIS ending at i;  lisRight[i] = LIS starting at i;
          if lisLeft[i] + lisRight[i] - 1 == globalLIS, then i is on some LIS.
          #LIS through i = cntLeft[i] * cntRight[i] / totalLIS.
   ===================================================================== */
vector<ll>countLISThroughIndex(const vector<ll>& a) {
    int n = a.size();
    // forward: len[i], cnt[i]
    vector<int> lenL(n), lenR(n);
    vector<ll> cntL(n), cntR(n);
    {
        vector<ll> vals = a; sort(vals.begin(), vals.end()); 
        vals.erase(unique(vals.begin(), vals.end()), vals.end());
        int M = vals.size();
        vector<pair<int, ll>> bit(M + 1, {0, 1});
        auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
        auto merge = [](pair<int, ll> p, pair<int, ll> q) -> pair<int, ll> {
            if (p.first == q.first) return {p.first, p.second + q.second};
            return p.first > q.first ? p : q;
        };
        auto q = [&](int i) { pair<int, ll> r = {0, 1}; for (; i > 0; i -= i & -i) r = merge(r, bit[i]); return r; };
        auto add = [&](int i, pair<int, ll> v) { for (; i <= M; i += i & -i) bit[i] = merge(bit[i], v); };
        for (int i = 0; i < n; i++) {
            auto [l, c] = q(idx(a[i]) - 1);
            lenL[i] = l + 1; cntL[i] = c;
            add(idx(a[i]), {l + 1, c});
        }
    }
    {
        vector<ll> vals = a; for (auto& v : vals) v = -v;
        sort(vals.begin(), vals.end()); vals.erase(unique(vals.begin(), vals.end()), vals.end());
        int M = vals.size();
        vector<pair<int, ll>> bit(M + 1, {0, 1});
        auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), -v) - vals.begin()) + 1; };
        auto merge = [](pair<int, ll> p, pair<int, ll> q) -> pair<int, ll> {
            if (p.first == q.first) return {p.first, p.second + q.second};
            return p.first > q.first ? p : q;
        };
        auto q = [&](int i) { pair<int, ll> r = {0, 1}; for (; i > 0; i -= i & -i) r = merge(r, bit[i]); return r; };
        auto add = [&](int i, pair<int, ll> v) { for (; i <= M; i += i & -i) bit[i] = merge(bit[i], v); };
        for (int i = n - 1; i >= 0; i--) {
            auto [l, c] = q(idx(a[i]) - 1);
            lenR[i] = l + 1; cntR[i] = c;
            add(idx(a[i]), {l + 1, c});
        }
    }
    int L = *max_element(lenL.begin(), lenL.end());
    vector<ll> res(n, 0);
    for (int i = 0; i < n; i++)
        if (lenL[i] + lenR[i] - 1 == L) res[i] = cntL[i] * cntR[i];
    return res;
}

/* =====================================================================
   longestZigZagSubseq : longest subsequence where signs of consecutive
   differences alternate (+, -, +, ...).  O(n)
   Same as longestAlternating but on DIFFERENCES (more strict).
   ===================================================================== */
int longestZigZag(const vector<ll>& a) {
    if (a.size() <= 1) return a.size();
    int up = 1, dn = 1;
    for (size_t i = 1; i < a.size(); i++) {
        if (a[i] > a[i - 1]) up = dn + 1;
        else if (a[i] < a[i - 1]) dn = up + 1;
    }
    return max(up, dn);
}

/* =====================================================================
   maxSumSubseqNoThreeConsec : max-sum subsequence where no 3 CONSECUTIVE
   indices are all chosen.  DP O(n).
   ===================================================================== */
ll maxSumNoThreeConsec(const vector<ll>& a) {
    int n = a.size();
    if (n <= 2) { ll s = 0; for (ll x : a) s += max(0LL, x); return s; }
    // dp[i][0] = i not taken, dp[i][1] = i taken (prev not), dp[i][2] = i taken (prev taken)
    vector<array<ll, 3>> dp(n);
    dp[0] = {0, a[0], LLONG_MIN};
    dp[1] = {max(a[0], 0LL), a[1] + max(0LL, dp[0][0]), a[0] + a[1]};
    for (int i = 2; i < n; i++) {
        dp[i][0] = max({dp[i - 1][0], dp[i - 1][1], dp[i - 1][2]});
        dp[i][1] = dp[i][0] + a[i];                     // prev not taken
        dp[i][2] = dp[i - 1][1] + a[i];                  // prev taken but prev-prev not
    }
    return max({dp[n - 1][0], dp[n - 1][1], dp[n - 1][2]});
}
}

namespace Subseq4 {

/* =====================================================================
   huntSzymanskiLCS : LCS in O((n + r) log n), r = #matching pairs.
   IDEA : for each char of A, walk its match positions in B (descending)
          and do patience on B-indices.  FAST when strings are similar
          or alphabet is large (r small).
   ===================================================================== */
int huntSzymanskiLCS(const string& a, const string& b) {
    vector<vector<int>> pos(256);
    for (int j = (int)b.size() - 1; j >= 0; j--) pos[(unsigned char)b[j]].push_back(j);  // descending
    vector<int> tail;
    for (char ch : a)
        for (int j : pos[(unsigned char)ch]) {
            auto it = lower_bound(tail.begin(), tail.end(), j);
            if (it == tail.end()) tail.push_back(j);
            else *it = j;
        }
    return tail.size();
}

/* =====================================================================
   longestChain3D : longest strict chain x<x', y<y', z<z'.
   CDQ divide & conquer on x + merge on y + Fenwick(max) on z.
   O(n log^2 n)  — the classic "3D LIS" boss fight.
   ===================================================================== */
int longestChain3D(vector<array<ll, ll>> p) {   // {x, y, z}
    int n = p.size();
    sort(p.begin(), p.end());
    vector<ll> zs;
    for (auto& e : p) zs.push_back(e[2]);
    sort(zs.begin(), zs.end()); zs.erase(unique(zs.begin(), zs.end()), zs.end());
    int M = zs.size();
    auto idx = [&](ll z) { return (int)(lower_bound(zs.begin(), zs.end(), z) - zs.begin()) + 1; };
    vector<int> len(n, 1), bit(M + 1, 0);
    auto add = [&](int i, int v) { for (; i <= M; i += i & -i) bit[i] = max(bit[i], v); };
    auto clr = [&](int i) { for (; i <= M; i += i & -i) bit[i] = 0; };
    auto q = [&](int i) { int r = 0; for (; i > 0; i -= i & -i) r = max(r, bit[i]); return r; };
    vector<int> id(n);
    function<void(int, int)> cdq = [&](int l, int r) {
        if (l == r) return;
        int m = (l + r) / 2;
        cdq(l, m);
        iota(id.begin(), id.end(), 0);
        sort(id.begin() + l, id.begin() + r + 1, [&](int a, int b) {
            if (p[a][1] != p[b][1]) return p[a][1] < p[b][1];
            return (a > m) && (b <= m);              // equal y: right side first (strict)
        });
        for (int k = l; k <= r; k++) {
            int i = id[k];
            if (i <= m) add(idx(p[i][2]), len[i]);
            else len[i] = max(len[i], q(idx(p[i][2]) - 1) + 1);
        }
        for (int k = l; k <= r; k++) if (id[k] <= m) clr(idx(p[id[k]][2]));
        cdq(m + 1, r);
    };
    cdq(0, n - 1);
    return *max_element(len.begin(), len.end());
}

/* =====================================================================
   longestConsecutiveChain : longest subsequence of consecutive values
   (v, v+1, v+2, ...).  dp[v] = dp[v-1] + 1. O(n)
   ===================================================================== */
int longestConsecutiveChain(const vector<ll>& a) {
    unordered_map<ll, int> dp;
    int best = 0;
    for (ll x : a) {
        if (dp.count(x)) continue; // duplicates don't extend
        dp[x] = dp.count(x - 1) ? dp[x - 1] + 1 : 1;
        best = max(best, dp[x]);
    }
    return best;
}

/* =====================================================================
   longestArithDiff / countArithDiff : arithmetic subsequence with a
   FIXED difference d.  dp[v] = dp[v-d] + 1. O(n)
   ===================================================================== */
int longestArithDiff(const vector<ll>& a, ll d) {
    unordered_map<ll, int> dp;
    int best = 0;
    for (ll x : a) { dp[x] = dp.count(x - d) ? dp[x - d] + 1 : 1; best = max(best, dp[x]); }
    return best;
}
ll countArithDiff(const vector<ll>& a, ll d, ll MOD = 1e9 + 7) {
    unordered_map<ll, ll> dp;
    ll total = 0;
    for (ll x : a) { ll c = (dp.count(x - d) ? dp[x - d] : 0) + 1; dp[x] = (dp[x] + c) % MOD; total = (total + c) % MOD; }
    return total;
}

/* =====================================================================
   longestSpacedSubseq : longest subsequence with pairwise gap >= D
   (|chosen - chosen| >= D).  greedy on sorted values. O(n log n)
   ===================================================================== */
int longestSpacedSubseq(vector<ll> a, ll D) {
    sort(a.begin(), a.end());
    int r = 0;
    ll last = LLONG_MIN;
    for (ll x : a) if (x - last >= D) { r++; last = x; }
    return r;
}

/* =====================================================================
   longestMountain : longest subsequence strictly up then strictly down
   (peak needs both sides >= 2).O(n log n)
   ===================================================================== */
int longestMountain(const vector<ll>& a) {
    int n = a.size();
    vector<int> up(n, 1), dn(n, 1);
    vector<ll> t;
    for (int i = 0; i < n; i++) {
        auto it = lower_bound(t.begin(), t.end(), a[i]);
        int l = it - t.begin() + 1;
        if (it == t.end()) t.push_back(a[i]); else *it = a[i];
        up[i] = l;
    }
    t.clear();
    for (int i = n - 1; i >= 0; i--) {
        auto it = lower_bound(t.begin(), t.end(), a[i]);
        int l = it - t.begin() + 1;
        if (it == t.end()) t.push_back(a[i]); else *it = a[i];
        dn[i] = l;
    }
    int best = 0;
    for (int i = 0; i < n; i++) if (up[i] >= 2 && dn[i] >= 2) best = max(best, up[i] + dn[i] - 1);
    return best;
}

/* =====================================================================
   sumOfDistinctOverSubsets : sum over non-empty subsequences of the sum
   of their DISTINCT values. O(n)
   value v contributes to (2^n - 2^{n - cnt(v)}) subsequences.
   ===================================================================== */
ll sumOfDistinctOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    int n = a.size();
    map<ll, ll> f;
    for (ll x : a) f[x]++;
    vector<ll> pw(n + 1, 1);
    for (int i = 1; i <= n; i++) pw[i] = pw[i - 1] * 2 % MOD;
    ll r = 0;
    for (auto& [v, c] : f) r = (r + v % MOD * (pw[n] - pw[n - c] + MOD)) % MOD;
    return r;
}

/* =====================================================================
   sumMinMaxOverSubsets : sum over non-empty subsequences of min*max.
   sorted: pairs i<=j contribute v[i]*v[j]*2^{j-i-1} (middle free),
   plus v[i]^2 for singletons.  O(n) with a running accumulator.
   ===================================================================== */
ll sumMinMaxOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> v = a; sort(v.begin(), v.end());
    ll inv2 = (MOD + 1) / 2;                          // 2^{-1} mod
    ll r = 0, acc = 0, p2 = 1, invAcc = 1;            // invAcc = 2^{-(i+1)} running
    ll runPow = 1;                                    // 2^{j}
    ll acc2 = 0;                                      // sum v[i] * 2^{-(i+1)}
    for (int j = 0; j < (int)v.size(); j++) {
        ll single = v[j] % MOD * (v[j] % MOD) % MOD;
        ll pair = v[j] % MOD * runPow % MOD * acc2 % MOD;
        r = (r + single + pair) % MOD;
        acc2 = (acc2 + v[j] % MOD * invAcc % MOD) % MOD;
        invAcc = invAcc * inv2 % MOD;
        runPow = runPow * 2 % MOD;
    }
    return r;
}

/* =====================================================================
   sumSecondMaxOverSubsets : sum of the SECOND largest over all
   non-empty subsequences (need size >= 2). O(n log n)
   sorted: v[i] is 2nd max when max chosen from the (n-1-i) larger:
   (2^{n-1-i} - 1) ways, any subset of the i smaller: 2^i.
   ===================================================================== */
ll sumSecondMaxOverSubsets(const vector<ll>& a, ll MOD = 1e9 + 7) {
    vector<ll> v = a; sort(v.begin(), v.end());
    int n = v.size();
    vector<ll> pw(n + 1, 1);
    for (int i = 1; i <= n; i++) pw[i] = pw[i - 1] * 2 % MOD;
    ll r = 0;
    for (int i = 0; i < n; i++)
        r = (r + v[i] % MOD * pw[i] % MOD * (pw[n - 1 - i] - 1 + MOD)) % MOD;
    return r;
}

/* =====================================================================
   countSubseqOrFull : #non-empty subsequences whose OR covers ALL bits
   of mask F. Inclusion-exclusion over the missing-bit set S:
   sum_S (-1)^|S| (2^{g[S]} - 1), g[S] = #elements with (x & S) == 0.
   O(B * 2^B + n)
   ===================================================================== */
ll countSubseqOrFull(const vector<ll>& a, ll F, ll MOD = 1e9 + 7) {
    const int B = 20;
    vector<ll> h(1 << B, 0); // h[mask] = #x with x subset of mask
    for (ll x : a) h[x & F]++;
    for (int b = 0; b < B; b++)
        for (int m = 0; m < (1 << B); m++)
            if (m >> b & 1) h[m] += h[m ^ (1 << b)];
    vector<ll> pw(a.size() + 1, 1);
    for (size_t i = 1; i <= a.size(); i++) pw[i] = pw[i - 1] * 2 % MOD;
    ll r = 0;
    int full = (1 << B) - 1;
    for (int S = 0; S < (1 << B); S++) {
        ll g = h[full ^ S]; // elements avoiding all bits of S
        ll term = (pw[g] - 1 + MOD) % MOD;
        r = (r + ((__builtin_popcount(S) & 1) ? MOD - term : term)) % MOD;
    }
    return r;
}

/* =====================================================================
   longestAndNonZero : longest subsequence with AND != 0
   = max over bits of (#elements having that bit). O(n log C)
   ===================================================================== */
int longestAndNonZero(const vector<ll>& a) {
    int best = a.empty() ? 0 : 1;
    for (int b = 0; b < 31; b++) {
        int c = 0;
        for (ll x : a) c += (x >> b) & 1;
        best = max(best, c);
    }
    return best;
}

/* =====================================================================
   minSwapsToSort : min swaps to sort a permutation = n - #cycles. O(n)
   ===================================================================== */
ll minSwapsToSort(vector<int> p) {
    int n = p.size();
    vector<char> vis(n, 0);
    ll swaps = 0;
    for (int i = 0; i < n; i++) {
        if (vis[i]) continue;
        int len = 0, u = i;
        while (!vis[u]) { vis[u] = 1; u = p[u]; len++; }
        swaps += len - 1;
    }
    return swaps;
}

/* =====================================================================
   maxLenSubseqSumDivK : longest subsequence with sum % K == 0.
   dp[r] = best length reaching residue r. O(n*K)
   ===================================================================== */
int maxLenSubseqSumDivK(const vector<ll>& a, int K) {
    vector<int> dp(K, -1);
    dp[0] = 0;
    for (ll x : a) {
        vector<int> nd = dp;
        int xr = ((x % K) + K) % K;
        for (int r = 0; r < K; r++) if (dp[r] >= 0)
            nd[(r + xr) % K] = max(nd[(r + xr) % K], dp[r] + 1);
        nd[xr] = max(nd[xr], 1);
        dp = nd;
    }
    return max(0, dp[0]);
}

/* =====================================================================
   longestSubseqNoAdjacentValues : longest subsequence with no two
   CONSECUTIVE VALUES equal (a[i] != a[i+1] inside the subsequence).
   greedy DP per value. O(n)
   ===================================================================== */
int longestNoAdjacentEqual(const vector<ll>& a) {
    unordered_map<ll, ll> dp, total;
    ll bestAll = 0, bestVal = 0;
    for (ll x : a) {
        ll cur = bestAll + 1;                          // extend anything not ending in x
        if (total.count(x)) cur = max(cur, total[x]);  // or keep old dp[x]
        // dp[x] should be best ending in x:
        ll oldX = dp.count(x) ? dp[x] : 0;
        ll nx = max(oldX, bestAll - (dp.count(x) ? dp[x] : 0) + 1);
        // simpler correct: nx = max(oldX, (bestAll excluding x) + 1)
        nx = max(oldX, (bestAll - oldX) + 1);
        total[x] = nx; dp[x] = nx;
        bestAll = max(bestAll, nx);
    }
    return bestAll;
}
}
