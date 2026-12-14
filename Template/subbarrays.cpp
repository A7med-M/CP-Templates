#pragma GCC optimize("O3,unroll-loops")
#pragma GCC target("avx2,bmi,bmi2,lzcnt,popcnt")

#include <bits/stdc++.h>
using namespace std;

using ll = long long;
const ll MOD = 998244353; // NTT-friendly prime

/* ==================================================================
 * 1. SUBARRAY — BITWISE (OR / AND / XOR)
 *    Key insight: for fixed right endpoint, O(log C) distinct values
 * ================================================================== */

// Sum of OR over all subarrays. O(n log C)
ll subarrayOrSum(const vector<ll>& a) {
    ll ans = 0;
    vector<pair<ll, ll>> prev; // {value, count}
    for (ll x : a) {
        vector<pair<ll, ll>> curr = {{x, 1}};
        for (auto& [v, c] : prev) {
            ll nv = v | x;
            if (curr.back().first == nv) curr.back().second += c;
            else curr.push_back({nv, c});
        }
        for (auto& [v, c] : curr) ans += v * c;
        prev = curr;
    }
    return ans;
}

// Sum of AND over all subarrays. O(n log C)
ll subarrayAndSum(const vector<ll>& a) {
    ll ans = 0;
    vector<pair<ll, ll>> prev;
    for (ll x : a) {
        vector<pair<ll, ll>> curr = {{x, 1}};
        for (auto& [v, c] : prev) {
            ll nv = v & x;
            if (curr.back().first == nv) curr.back().second += c;
            else curr.push_back({nv, c});
        }
        for (auto& [v, c] : curr) ans += v * c;
        prev = curr;
    }
    return ans;
}

// Sum of XOR over all subarrays. O(n log C)
ll subarrayXorSum(const vector<ll>& a) {
    ll ans = 0;
    for (int b = 0; b < 60; b++) {
        ll cnt[2] = {1, 0}; // prefix XOR parity counts, start with 0
        ll pref = 0;
        for (ll x : a) {
            pref ^= ((x >> b) & 1);
            ans += (1LL << b) * cnt[1 - pref];
            cnt[pref]++;
        }
    }
    return ans;
}

/* ==================================================================
 * 2. SUBARRAY — MIN/MAX CONTRIBUTION (Monotonic Stack)
 * ================================================================== */

// Sum of (max * min) over all subarrays. O(n)
// Uses the fact that we can compute contribution of each element
// as max and as min independently, then combine via Cartesian tree
ll subarrayMaxTimesMin(const vector<ll>& a) {
    int n = a.size();
    // For each element, find range where it is the max and range where it is the min
    // Then use inclusion. Full O(n) requires divide-and-conquer on Cartesian tree.
    // Simpler O(n log n) approach using D&C:
    auto solve = [&](auto& self, int l, int r) -> ll {
        if (l > r) return 0;
        if (l == r) return a[l] * a[l];
        int mid = l;
        for (int i = l + 1; i <= r; i++) if (a[i] > a[mid]) mid = i;
        ll ans = self(self, l, mid - 1) + self(self, mid + 1, r);
        // Process subarrays crossing mid where a[mid] is the max
        // For each such subarray, max = a[mid], need sum of mins
        // Left side
        vector<ll> lmin, rmin;
        ll mn = a[mid];
        for (int i = mid; i >= l; i--) { mn = min(mn, a[i]); lmin.push_back(mn); }
        mn = a[mid];
        for (int i = mid; i <= r; i++) { mn = min(mn, a[i]); rmin.push_back(mn); }
        // Two pointers to compute sum of min for crossing subarrays
        ll pref_r = 0;
        int pr = 0;
        for (int pl = 0; pl < (int)lmin.size(); pl++) {
            while (pr + 1 < (int)rmin.size() && rmin[pr + 1] >= lmin[pl]) {
                pr++;
                pref_r += rmin[pr];
            }
            ans += a[mid] * (lmin[pl] * (pr + 1) + pref_r);
        }
        // Correction: subtract double-counted mid-only subarray
        // (already counted in recursive calls? No, mid is excluded from both halves)
        return ans;
    };
    return solve(solve, 0, n - 1);
}

// Sum of distinct elements over all subarrays. O(n)
// Each element a[i] contributes to subarrays starting after its previous occurrence
ll subarrayDistinctSum(const vector<ll>& a) {
    int n = a.size();
    map<ll, int> last;
    ll ans = 0;
    for (int i = 0; i < n; i++) {
        int prev = last.count(a[i]) ? last[a[i]] : -1;
        ans += a[i] * (ll)(i - prev) * (n - i);
        last[a[i]] = i;
    }
    return ans;
}

// Count subarrays where all elements are distinct. O(n)
ll countSubarraysAllDistinct(const vector<ll>& a) {
    int n = a.size();
    map<ll, int> last;
    ll ans = 0;
    int left = 0;
    for (int i = 0; i < n; i++) {
        if (last.count(a[i]) && last[a[i]] >= left)
            left = last[a[i]] + 1;
        ans += i - left + 1;
        last[a[i]] = i;
    }
    return ans;
}

// Sum of (number of inversions) over all subarrays. O(n log n)
// Contribution of pair (i, j) with i < j and a[i] > a[j]:
// it appears in (i + 1) * (n - j) subarrays
ll sumOfInversionsInAllSubarrays(const vector<ll>& a) {
    int n = a.size();
    // Coordinate compression
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int m = vals.size();

    // We need sum over all pairs (i < j, a[i] > a[j]) of (i+1)*(n-j)
    // = sum over j of (n-j) * sum over i<j,a[i]>a[j] of (i+1)
    // Use Fenwick tree storing sum of (i+1)
    vector<ll> bit(m + 1, 0);
    auto add = [&](int idx, ll val) {
        for (; idx <= m; idx += idx & -idx) bit[idx] += val;
    };
    auto query = [&](int idx) -> ll {
        ll s = 0;
        for (; idx > 0; idx -= idx & -idx) s += bit[idx];
        return s;
    };

    ll ans = 0;
    for (int j = 0; j < n; j++) {
        int pos = lower_bound(vals.begin(), vals.end(), a[j]) - vals.begin() + 1;
        ll greater_sum = query(m) - query(pos);
        ans += (ll)(n - j) * greater_sum;
        add(pos, j + 1);
    }
    return ans;
}

/* ==================================================================
 * 3. SUBSEQUENCE — ADVANCED
 * ================================================================== */

// Count strictly increasing subsequences (including singletons). O(n log n)
// Uses Fenwick tree on compressed values
ll countIncreasingSubsequences(const vector<ll>& a, ll mod = MOD) {
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int m = vals.size();
    vector<ll> bit(m + 1, 0);
    auto add = [&](int idx, ll val) {
        for (; idx <= m; idx += idx & -idx) bit[idx] = (bit[idx] + val) % mod;
    };
    auto query = [&](int idx) -> ll {
        ll s = 0;
        for (; idx > 0; idx -= idx & -idx) s = (s + bit[idx]) % mod;
        return s;
    };
    ll ans = 0;
    for (ll x : a) {
        int pos = lower_bound(vals.begin(), vals.end(), x) - vals.begin() + 1;
        ll cnt = (query(pos - 1) + 1) % mod; // +1 for the subsequence {x} itself
        ans = (ans + cnt) % mod;
        add(pos, cnt);
    }
    return ans;
}

// Number of distinct subsequences (including empty). O(n)
// dp[i] = 2 * dp[i-1] - dp[last[a[i]] - 1]
ll countDistinctSubsequences(const vector<ll>& a, ll mod = MOD) {
    map<ll, ll> last_dp;
    ll dp = 1; // empty subsequence
    for (ll x : a) {
        ll new_dp = (2 * dp % mod - last_dp[x] + mod) % mod;
        last_dp[x] = dp;
        dp = new_dp;
    }
    return dp; // includes empty; subtract 1 if non-empty only
}

// Count subsequences with GCD == 1. O(M log M) using Mobius
ll countSubsequencesGcd1(const vector<ll>& a, ll mod = MOD) {
    if (a.empty()) return 0;
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0);
    for (ll x : a) cnt[x]++;

    // Mobius function via linear sieve
    vector<int> mu(M + 1, 0), pr;
    vector<bool> comp(M + 1, false);
    mu[1] = 1;
    for (int i = 2; i <= M; i++) {
        if (!comp[i]) { pr.push_back(i); mu[i] = -1; }
        for (int p : pr) {
            if (i * p > M) break;
            comp[i * p] = true;
            if (i % p == 0) { mu[i * p] = 0; break; }
            mu[i * p] = -mu[i];
        }
    }

    // For each d, count subsequences where all elements are divisible by d
    // = 2^(count of multiples of d) - 1
    auto power = [&](ll base, ll exp) -> ll {
        ll res = 1; base %= mod;
        while (exp > 0) {
            if (exp & 1) res = res * base % mod;
            base = base * base % mod;
            exp >>= 1;
        }
        return res;
    };

    ll ans = 0;
    for (int d = 1; d <= M; d++) {
        if (!mu[d]) continue;
        ll c = 0;
        for (int k = d; k <= M; k += d) c += cnt[k];
        if (c == 0) continue;
        ll ways = (power(2, c) - 1 + mod) % mod;
        ans = (ans + mu[d] * ways % mod + mod) % mod;
    }
    return ans;
}

/* ==================================================================
 * 4. PAIRWISE — ADVANCED NUMBER THEORY
 * ================================================================== */

// Sum of floor(a[i] / a[j]) over all ORDERED pairs. O(M log M)
ll sumFloorDivision(const vector<ll>& a) {
    if (a.empty()) return 0;
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0);
    for (ll x : a) cnt[x]++;
    vector<ll> pref(M + 1, 0);
    for (int i = 1; i <= M; i++) pref[i] = pref[i - 1] + cnt[i];

    ll ans = 0;
    for (int d = 1; d <= M; d++) {
        if (!cnt[d]) continue;
        for (int q = 1; q * d <= M; q++) {
            int lo = q * d, hi = min((ll)M, (ll)(q + 1) * d - 1);
            ll c = pref[hi] - pref[lo - 1];
            ans += cnt[d] * q * c;
        }
    }
    return ans;
}

// Count pairs with a[i] * a[j] <= K. O(n log n) after sorting
ll countPairsProductLeqK(vector<ll> a, ll K) {
    sort(a.begin(), a.end());
    int n = a.size();
    ll ans = 0;
    for (int i = 0; i < n; i++) {
        if (a[i] == 0) { ans += n - i - 1; continue; }
        ll target = K / a[i];
        int j = upper_bound(a.begin() + i + 1, a.end(), target) - a.begin();
        ans += j - i - 1;
    }
    return ans;
}

// Sum of phi(gcd(a[i], a[j])) over all pairs. O(M log M)
ll sumPhiGcd(const vector<ll>& a) {
    if (a.empty()) return 0;
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0);
    for (ll x : a) cnt[x]++;

    // Euler's totient via linear sieve
    vector<ll> phi(M + 1, 0);
    vector<int> pr;
    vector<bool> comp(M + 1, false);
    phi[1] = 1;
    for (int i = 2; i <= M; i++) {
        if (!comp[i]) { pr.push_back(i); phi[i] = i - 1; }
        for (int p : pr) {
            if (i * p > M) break;
            comp[i * p] = true;
            if (i % p == 0) { phi[i * p] = phi[i] * p; break; }
            phi[i * p] = phi[i] * (p - 1);
        }
    }

    // For each d, count pairs with gcd = d, then multiply by phi(d)
    // pairs with gcd = d: g[d] = C(cnt_multiples(d), 2) - sum g[k*d]
    vector<ll> g(M + 1, 0);
    for (int d = M; d >= 1; d--) {
        ll c = 0;
        for (int k = d; k <= M; k += d) c += cnt[k];
        g[d] = c * (c - 1) / 2;
        for (int k = 2 * d; k <= M; k += d) g[d] -= g[k];
    }
    ll ans = 0;
    for (int d = 1; d <= M; d++) ans += g[d] * phi[d];
    return ans;
}

/* ==================================================================
 * 5. NTT (Number Theoretic Transform) — Polynomial Multiplication
 *    O(n log n). Use for convolution, subset sum, etc.
 * ================================================================== */

namespace NTT {
    const ll MOD = 998244353, G = 3;

    ll power(ll a, ll b) {
        ll r = 1; a %= MOD;
        while (b > 0) { if (b & 1) r = r * a % MOD; a = a * a % MOD; b >>= 1; }
        return r;
    }

    void ntt(vector<ll>& a, bool inv) {
        int n = a.size();
        for (int i = 1, j = 0; i < n; i++) {
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) swap(a[i], a[j]);
        }
        for (int len = 2; len <= n; len <<= 1) {
            ll w = power(G, (MOD - 1) / len);
            if (inv) w = power(w, MOD - 2);
            for (int i = 0; i < n; i += len) {
                ll wn = 1;
                for (int j = 0; j < len / 2; j++) {
                    ll u = a[i + j], v = a[i + j + len / 2] * wn % MOD;
                    a[i + j] = (u + v) % MOD;
                    a[i + j + len / 2] = (u - v + MOD) % MOD;
                    wn = wn * w % MOD;
                }
            }
        }
        if (inv) {
            ll ni = power(n, MOD - 2);
            for (auto& x : a) x = x * ni % MOD;
        }
    }

    // Multiply two polynomials. O(n log n)
    vector<ll> multiply(vector<ll> a, vector<ll> b) {
        int n = 1;
        while (n < (int)(a.size() + b.size())) n <<= 1;
        a.resize(n); b.resize(n);
        ntt(a, false); ntt(b, false);
        for (int i = 0; i < n; i++) a[i] = a[i] * b[i] % MOD;
        ntt(a, true);
        return a;
    }
}

/* ==================================================================
 * 6. LI CHAO TREE — Dynamic Convex Hull Trick
 *    Insert lines y = mx + c, query min/max at point x. O(log C) per op
 * ================================================================== */

struct LiChaoTree {
    struct Line { ll m, c; ll eval(ll x) { return m * x + c; } };
    struct Node { Line line; int l, r; };
    vector<Node> tree;
    ll XLO, XHI;

    LiChaoTree(ll xlo, ll xhi) : XLO(xlo), XHI(xhi) {
        tree.push_back({{0, (ll)4e18}, -1, -1});
    }

    void add_line(Line nw, int u = 0, ll lo = -1, ll hi = -1) {
        if (lo == -1) { lo = XLO; hi = XHI; }
        ll mid = lo + (hi - lo) / 2;
        bool left_better = nw.eval(lo) < tree[u].line.eval(lo);
        bool mid_better = nw.eval(mid) < tree[u].line.eval(mid);
        if (mid_better) swap(tree[u].line, nw);
        if (hi - lo == 0) return;
        if (left_better != mid_better) {
            if (tree[u].l == -1) { tree[u].l = tree.size(); tree.push_back({{0, (ll)4e18}, -1, -1}); }
            add_line(nw, tree[u].l, lo, mid);
        } else {
            if (tree[u].r == -1) { tree[u].r = tree.size(); tree.push_back({{0, (ll)4e18}, -1, -1}); }
            add_line(nw, tree[u].r, mid + 1, hi);
        }
    }

    ll query(ll x, int u = 0, ll lo = -1, ll hi = -1) {
        if (u == -1) return (ll)4e18;
        if (lo == -1) { lo = XLO; hi = XHI; }
        ll mid = lo + (hi - lo) / 2;
        ll res = tree[u].line.eval(x);
        if (x <= mid) res = min(res, query(x, tree[u].l, lo, mid));
        else res = min(res, query(x, tree[u].r, mid + 1, hi));
        return res;
    }
};

/* ==================================================================
 * 7. PERSISTENT SEGMENT TREE — K-th smallest in range, etc.
 *    O(n log n) build, O(log n) per query
 * ================================================================== */

struct PersistentSegTree {
    struct Node { int l, r; ll sum; };
    vector<Node> tree;
    vector<int> roots;
    int n;

    PersistentSegTree() {}

    int build(int lo, int hi) {
        int u = tree.size();
        tree.push_back({-1, -1, 0});
        if (lo == hi) return u;
        int mid = (lo + hi) / 2;
        tree[u].l = build(lo, mid);
        tree[u].r = build(mid + 1, hi);
        return u;
    }

    int update(int prev, int lo, int hi, int pos, ll val) {
        int u = tree.size();
        tree.push_back(tree[prev]);
        tree[u].sum += val;
        if (lo == hi) return u;
        int mid = (lo + hi) / 2;
        if (pos <= mid) tree[u].l = update(tree[prev].l, lo, mid, pos, val);
        else tree[u].r = update(tree[prev].r, mid + 1, hi, pos, val);
        return u;
    }

    // K-th smallest in [ql, qr] (1-indexed versions)
    int kth(int u, int v, int lo, int hi, int k) {
        if (lo == hi) return lo;
        int mid = (lo + hi) / 2;
        ll left_count = tree[tree[v].l].sum - tree[tree[u].l].sum;
        if (k <= left_count) return kth(tree[u].l, tree[v].l, lo, mid, k);
        return kth(tree[u].r, tree[v].r, mid + 1, hi, k - left_count);
    }

    void init(const vector<ll>& a) {
        n = a.size();
        vector<ll> vals = a;
        sort(vals.begin(), vals.end());
        vals.erase(unique(vals.begin(), vals.end()), vals.end());
        int m = vals.size();
        tree.clear();
        roots.assign(n + 1, 0);
        roots[0] = build(0, m - 1);
        for (int i = 0; i < n; i++) {
            int pos = lower_bound(vals.begin(), vals.end(), a[i]) - vals.begin();
            roots[i + 1] = update(roots[i], 0, m - 1, pos, 1);
        }
    }
};

/* ==================================================================
 * 8. DSU ON TREE (SACK) — Answer subtree queries in O(n log n)
 *    Template: compute answer for each subtree efficiently
 * ================================================================== */

struct DSUOnTree {
    int n;
    vector<vector<int>> adj;
    vector<int> sz, heavy, tin, tout, euler;
    int timer = 0;

    DSUOnTree(int n) : n(n), adj(n), sz(n), heavy(n, -1), tin(n), tout(n), euler(n) {}

    void add_edge(int u, int v) { adj[u].push_back(v); adj[v].push_back(u); }

    void dfs_sz(int u, int p) {
        sz[u] = 1;
        int max_sub = 0;
        for (int v : adj[u]) if (v != p) {
            dfs_sz(v, u);
            sz[u] += sz[v];
            if (sz[v] > max_sub) { max_sub = sz[v]; heavy[u] = v; }
        }
    }

    void dfs_euler(int u, int p) {
        tin[u] = timer;
        euler[timer++] = u;
        for (int v : adj[u]) if (v != p) dfs_euler(v, u);
        tout[u] = timer - 1;
    }

    void init(int root = 0) {
        dfs_sz(root, -1);
        dfs_euler(root, -1);
    }

    // Example usage pattern:
    // After init(), for each node u, its subtree is euler[tin[u]..tout[u]]
    // Process heavy child first (keep its data), then light children (clear after)
};

/* ==================================================================
 * 9. CENTROID DECOMPOSITION — Path queries on trees. O(n log n)
 * ================================================================== */

struct CentroidDecomp {
    int n;
    vector<vector<int>> adj;
    vector<int> sz, parent_centroid;
    vector<bool> removed;

    CentroidDecomp(int n) : n(n), adj(n), sz(n), parent_centroid(n, -1), removed(n, false) {}

    void add_edge(int u, int v) { adj[u].push_back(v); adj[v].push_back(u); }

    int get_sz(int u, int p) {
        sz[u] = 1;
        for (int v : adj[u]) if (v != p && !removed[v]) sz[u] += get_sz(v, u);
        return sz[u];
    }

    int get_centroid(int u, int p, int tree_sz) {
        for (int v : adj[u])
            if (v != p && !removed[v] && sz[v] > tree_sz / 2)
                return get_centroid(v, u, tree_sz);
        return u;
    }

    void build(int u = 0, int p = -1) {
        int tree_sz = get_sz(u, -1);
        int c = get_centroid(u, -1, tree_sz);
        removed[c] = true;
        parent_centroid[c] = p;
        for (int v : adj[c]) if (!removed[v]) build(v, c);
    }
};

/* ==================================================================
 * 10. SUFFIX AUTOMATON — Count distinct substrings, etc. O(n)
 * ================================================================== */

struct SuffixAutomaton {
    struct State { int len, link; map<char, int> next; };
    vector<State> st;
    int last;

    SuffixAutomaton() { st.push_back({0, -1, {}}); last = 0; }

    void extend(char c) {
        int cur = st.size();
        st.push_back({st[last].len + 1, -1, {}});
        int p = last;
        while (p != -1 && !st[p].next.count(c)) { st[p].next[c] = cur; p = st[p].link; }
        if (p == -1) { st[cur].link = 0; }
        else {
            int q = st[p].next[c];
            if (st[p].len + 1 == st[q].len) { st[cur].link = q; }
            else {
                int clone = st.size();
                st.push_back({st[p].len + 1, st[q].link, st[q].next});
                while (p != -1 && st[p].next[c] == q) { st[p].next[c] = clone; p = st[p].link; }
                st[q].link = st[cur].link = clone;
            }
        }
        last = cur;
    }

    // Number of distinct substrings
    ll countDistinctSubstrings() {
        ll ans = 0;
        for (int i = 1; i < (int)st.size(); i++)
            ans += st[i].len - st[st[i].link].len;
        return ans;
    }
};

/* ==================================================================
 * 11. AHO-CORASICK — Multi-pattern matching. O(sum|patterns| + |text|)
 * ================================================================== */

struct AhoCorasick {
    struct Node { int next[26], fail, cnt; };
    vector<Node> trie;

    AhoCorasick() { trie.push_back({}); memset(trie[0].next, -1, sizeof trie[0].next); trie[0].cnt = 0; }

    void insert(const string& s) {
        int u = 0;
        for (char c : s) {
            int d = c - 'a';
            if (trie[u].next[d] == -1) {
                trie[u].next[d] = trie.size();
                trie.push_back({});
                memset(trie.back().next, -1, sizeof trie.back().next);
                trie.back().cnt = 0;
            }
            u = trie[u].next[d];
        }
        trie[u].cnt++;
    }

    void build() {
        queue<int> q;
        for (int c = 0; c < 26; c++) {
            if (trie[0].next[c] == -1) trie[0].next[c] = 0;
            else { trie[trie[0].next[c]].fail = 0; q.push(trie[0].next[c]); }
        }
        while (!q.empty()) {
            int u = q.front(); q.pop();
            trie[u].cnt += trie[trie[u].fail].cnt;
            for (int c = 0; c < 26; c++) {
                if (trie[u].next[c] == -1) trie[u].next[c] = trie[trie[u].fail].next[c];
                else { trie[trie[u].next[c]].fail = trie[trie[u].fail].next[c]; q.push(trie[u].next[c]); }
            }
        }
    }

    // Count total occurrences of all patterns in text
    ll countOccurrences(const string& text) {
        ll ans = 0;
        int u = 0;
        for (char c : text) {
            u = trie[u].next[c - 'a'];
            ans += trie[u].cnt;
        }
        return ans;
    }
};

/* ==================================================================
 * 12. MO'S ALGORITHM — Offline range queries. O((n + q) * sqrt(n))
 * ================================================================== */

struct MoQuery {
    int l, r, idx, block;
    bool operator<(const MoQuery& o) const {
        if (block != o.block) return block < o.block;
        return (block & 1) ? r < o.r : r > o.r; // Hilbert-like optimization
    }
};

// Generic Mo's algorithm template
// Usage: define add(i), remove(i), and get_answer() for your problem
vector<ll> moAlgorithm(int n, const vector<ll>& a, vector<MoQuery>& queries) {
    int B = max(1, (int)(n / sqrt(max(1, (int)queries.size()))));
    for (auto& q : queries) q.block = q.l / B;
    sort(queries.begin(), queries.end());

    vector<ll> answers(queries.size());
    int curL = 0, curR = -1;
    ll curAns = 0;

    // Example: count distinct elements in range
    vector<int> freq(1000001, 0);
    int distinct = 0;

    auto add = [&](int i) {
        if (++freq[a[i]] == 1) distinct++;
    };
    auto remove = [&](int i) {
        if (--freq[a[i]] == 0) distinct--;
    };

    for (auto& q : queries) {
        while (curR < q.r) add(++curR);
        while (curL > q.l) add(--curL);
        while (curR > q.r) remove(curR--);
        while (curL < q.l) remove(curL++);
        answers[q.idx] = distinct; // Replace with your answer
    }
    return answers;
}
