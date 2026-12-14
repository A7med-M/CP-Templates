#pragma GCC optimize("O3,unroll-loops")
#pragma GCC target("avx2,bmi,bmi2,lzcnt,popcnt")

#include <bits/stdc++.h>
using namespace std;

using ll = long long;
using ull = unsigned long long;
// using i128 = __int128_t; // Uncomment if you need to use it explicitly

const ll MOD = 1e9 + 7;

/* ==================================================================
 * 1. PAIRWISE SUMS & OPERATIONS
 * ================================================================== */

// Sum of (a[i] + a[j]) over all pairs. O(n)
ll sumAdd(const vector<ll>& a) {
    ll S = accumulate(a.begin(), a.end(), 0LL);
    return S * ((ll)a.size() - 1);
}

// Sum of (a[i] * a[j]) over all pairs. O(n)
// ⚠️ Uses __int128 internally to prevent overflow before division
ll sumMul(const vector<ll>& a) {
    __int128 S = 0, S2 = 0;
    for (ll x : a) { S += x; S2 += (__int128)x * x; }
    return (long long)((S * S - S2) / 2);
}

// Sum of |a[i] - a[j]| over all pairs. O(n log n)
ll sumAbsDiff(vector<ll> a) {
    sort(a.begin(), a.end());
    ll ans = 0, pref = 0;
    for (ll i = 0; i < (ll)a.size(); i++) {
        ans += a[i] * i - pref;
        pref += a[i];
    }
    return ans;
}

// Sum of (a[i] - a[j]) over all pairs (signed). O(n)
ll sumSub(const vector<ll>& a) {
    ll n = a.size(), ans = 0;
    for (ll i = 0; i < n; i++) ans += a[i] * (n - 1 - 2 * i);
    return ans;
}

// Sum of (a[i] - a[j])^2 over all pairs. O(n)
ll sumSqDiff(const vector<ll>& a) {
    __int128 S = 0, S2 = 0, n = a.size();
    for (ll x : a) { S += x; S2 += (__int128)x * x; }
    return (long long)(n * S2 - S * S);
}

// Sum of max(a[i], a[j]) over all pairs. O(n log n)
ll sumMax(const vector<ll>& a) {
    vector<ll> sorted_a = a;
    sort(sorted_a.begin(), sorted_a.end());
    ll r = 0;
    for (ll i = 0; i < (ll)sorted_a.size(); i++) r += sorted_a[i] * i;
    return r;
}

// Sum of min(a[i], a[j]) over all pairs. O(n log n)
ll sumMin(const vector<ll>& a) {
    vector<ll> sorted_a = a;
    sort(sorted_a.begin(), sorted_a.end());
    ll n = a.size(), r = 0;
    for (ll i = 0; i < n; i++) r += sorted_a[i] * (n - 1 - i);
    return r;
}

// Sum of (a[i] XOR a[j]) over all pairs. O(n log C) where C is max value (up to 60 bits)
ll sumXor(const vector<ll>& a) {
    ll r = 0, n = a.size();
    for (int b = 0; b < 60; b++) {
        ll c1 = 0;
        for (ll x : a) c1 += (x >> b) & 1;
        r += (long long)((__int128)(1LL << b) * c1 * (n - c1));
    }
    return r;
}

// Sum of (a[i] AND a[j]) over all pairs. O(n log C)
ll sumAnd(const vector<ll>& a) {
    ll r = 0, n = a.size();
    for (int b = 0; b < 60; b++) {
        ll c1 = 0;
        for (ll x : a) c1 += (x >> b) & 1;
        r += (long long)((__int128)(1LL << b) * c1 * (c1 - 1) / 2);
    }
    return r;
}

// Sum of (a[i] OR a[j]) over all pairs. O(n log C)
ll sumOr(const vector<ll>& a) {
    ll n = a.size(), r = 0;
    for (int b = 0; b < 60; b++) {
        ll c0 = 0;
        for (ll x : a) c0 += !((x >> b) & 1);
        r += (long long)((__int128)(1LL << b) * (n * (n - 1) / 2 - c0 * (c0 - 1) / 2));
    }
    return r;
}

// Sum of gcd(a[i], a[j]) over all pairs. O(M log M) where M is max value
ll sumGcd(const vector<ll>& a) {
    if (a.empty()) return 0;
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0), g(M + 1, 0);
    for (ll x : a) cnt[x]++;
    for (int m = M; m >= 1; m--) {
        ll c = 0;
        for (int k = m; k <= M; k += m) c += cnt[k];
        g[m] = c * (c - 1) / 2;
        for (int k = 2 * m; k <= M; k += m) g[m] -= g[k];
    }
    ll ans = 0;
    for (int m = 1; m <= M; m++) ans += g[m] * m;
    return ans;
}

// Sum of lcm(a[i], a[j]) over all pairs. O(M log^2 M)
ll sumLcm(const vector<ll>& a) {
    if (a.empty()) return 0;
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
    ll ans = 0;
    for (int g = 1; g <= M; g++) {
        for (int d = 1; 1LL * d * g <= M; d++) {
            if (!mu[d]) continue;
            ll S1 = 0, S2 = 0;
            for (int m = d * g; m <= M; m += d * g) {
                ll x = m / g;
                S1 += x * cnt[m];
                S2 += x * x * cnt[m];
            }
            ans += mu[d] * g * ((S1 * S1 - S2) / 2);
        }
    }
    return ans;
}

// Sum of (a[i] % a[j]) over all ORDERED pairs (i, j). O(M log M)
ll sumMod(const vector<ll>& a) {
    if (a.empty()) return 0;
    int M = *max_element(a.begin(), a.end());
    ll n = a.size();
    vector<ll> c(M + 2, 0), cc(M + 2, 0), vs(M + 2, 0);
    for (ll x : a) c[x]++;
    for (int v = 1; v <= M; v++) {
        cc[v] = cc[v - 1] + c[v];
        vs[v] = vs[v - 1] + c[v] * v;
    }
    ll S = vs[M], ans = 0;
    for (int b = 1; b <= M; b++) {
        if (!c[b]) continue;
        ll floors = 0;
        for (int q = 1; q * b <= M; q++) floors += n - cc[q * b - 1];
        ans += c[b] * (S - b * floors);
    }
    return ans;
}

/* ==================================================================
 * 2. PAIRWISE COUNTING
 * ================================================================== */

// Counts pairs with a[i] == a[j]. O(n)
ll countEqual(const vector<ll>& a) {
    map<ll, ll> f;
    for (ll x : a) f[x]++;
    ll r = 0;
    for (auto& [v, c] : f) r += c * (c - 1) / 2;
    return r;
}

// Counts pairs with gcd(a[i], a[j]) == 1. O(M log M)
ll countCoprime(const vector<ll>& a) {
    if (a.empty()) return 0;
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
    ll r = 0;
    for (int d = 1; d <= M; d++) {
        ll c = 0;
        for (int k = d; k <= M; k += d) c += cnt[k];
        r += mu[d] * c * (c - 1) / 2;
    }
    return r;
}

// 🆕 Counts pairs with gcd(a[i], a[j]) == K. O(M log M)
ll countGcdK(const vector<ll>& a, ll K) {
    vector<ll> filtered;
    for (ll x : a) if (x % K == 0) filtered.push_back(x / K);
    if (filtered.size() < 2) return 0;
    int M = *max_element(filtered.begin(), filtered.end());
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
    for (ll x : filtered) cnt[x]++;
    ll r = 0;
    for (int d = 1; d <= M; d++) {
        ll c = 0;
        for (int k = d; k <= M; k += d) c += cnt[k];
        r += mu[d] * c * (c - 1) / 2;
    }
    return r;
}

// 🆕 Counts pairs where a[j] is divisible by a[i] (a[j] % a[i] == 0). O(M log M)
ll countDivisible(const vector<ll>& a) {
    if (a.empty()) return 0;
    int M = *max_element(a.begin(), a.end());
    vector<ll> cnt(M + 1, 0);
    for (ll x : a) cnt[x]++;
    ll ans = 0;
    for (int i = 1; i <= M; i++) {
        if (!cnt[i]) continue;
        ll multiples = 0;
        for (int j = i; j <= M; j += i) multiples += cnt[j];
        ans += cnt[i] * multiples; // Includes pairs where i == j
    }
    return ans - (ll)a.size(); // Exclude pairs where i == j
}

// Counts pairs with a[i] + a[j] == K. O(n)
ll countSumK(const vector<ll>& a, ll K) {
    unordered_map<ll, ll> f; ll r = 0;
    for (ll x : a) { r += f[K - x]; f[x]++; }
    return r;
}

// Counts pairs with |a[i] - a[j]| == K. O(n)
ll countDiffK(const vector<ll>& a, ll K) {
    unordered_map<ll, ll> f;
    for (ll x : a) f[x]++;
    ll r = 0;
    if (K == 0) {
        for (auto& [v, c] : f) r += c * (c - 1) / 2;
    } else {
        for (auto& [v, c] : f) if (f.count(v + K)) r += c * f[v + K];
    }
    return r;
}

// Counts pairs with (a[i] XOR a[j]) == K. O(n)
ll countXorK(const vector<ll>& a, ll K) {
    unordered_map<ll, ll> f; ll r = 0;
    for (ll x : a) { r += f[x ^ K]; f[x]++; }
    return r;
}

// Counts pairs with |a[i] - a[j]| <= K. O(n log n)
ll countClose(const vector<ll>& a, ll K) {
    vector<ll> sorted_a = a;
    sort(sorted_a.begin(), sorted_a.end());
    ll r = 0; int j = 0, n = sorted_a.size();
    for (int i = 0; i < n; i++) {
        if (j < i) j = i;
        while (j + 1 < n && sorted_a[j + 1] - sorted_a[i] <= K) j++; 
        r += j - i;
    }
    return r;
}

// Sum of (a[i] + a[j]) for pairs with a[i] + a[j] <= K. O(n log n)
ll sumLeqK(const vector<ll>& a, ll K) {
    vector<ll> sorted_a = a;
    sort(sorted_a.begin(), sorted_a.end());
    int n = sorted_a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + sorted_a[i];
    ll r = 0; int p = n - 1;
    for (int i = 0; i < n; i++) {
        while (p > i && sorted_a[i] + sorted_a[p] > K) p--;
        if (p <= i) break;
        r += sorted_a[i] * (p - i) + (pre[p + 1] - pre[i + 1]);
    }
    return r;
}

/* ==================================================================
 * 3. EXTREMES
 * ================================================================== */

// Maximum (a[i] XOR a[j]) over all pairs. O(n log C)
ll maxXor(const vector<ll>& a) {
    if (a.size() < 2) return 0;
    vector<array<int, 2>> tr(1, { {-1, -1} });
    auto insert = [&](ll x) {
        int u = 0;
        for (int b = 60; b >= 0; b--) {
            int d = (x >> b) & 1;
            if (tr[u][d] < 0) { tr[u][d] = tr.size(); tr.push_back({ {-1, -1} }); }
            u = tr[u][d];
        }
    };
    auto query = [&](ll x) {
        int u = 0; ll r = 0;
        for (int b = 60; b >= 0; b--) {
            int d = (x >> b) & 1;
            if (tr[u][1 - d] >= 0) { r = (r << 1) | 1; u = tr[u][1 - d]; }
            else { r <<= 1; u = tr[u][d]; }
        }
        return r;
    };
    ll best = 0;
    insert(a[0]);
    for (size_t i = 1; i < a.size(); i++) {
        best = max(best, query(a[i]));
        insert(a[i]);
    }
    return best;
}

// Minimum (a[i] XOR a[j]) over all pairs. O(n log n)
ll minXor(vector<ll> a) {
    if (a.size() < 2) return 0;
    sort(a.begin(), a.end());
    ll r = -1;
    for (size_t i = 1; i < a.size(); i++) {
        ll val = a[i] ^ a[i - 1];
        if (r == -1 || val < r) r = val;
    }
    return r;
}

// Minimum |a[i] - a[j]| over all pairs. O(n log n)
ll minAbsDiff(vector<ll> a) {
    if (a.size() < 2) return 0;
    sort(a.begin(), a.end());
    ll r = -1;
    for (size_t i = 1; i < a.size(); i++) {
        ll val = a[i] - a[i - 1];
        if (r == -1 || val < r) r = val;
    }
    return r;
}

// Maximum |a[i] - a[j]| over all pairs (= max - min). O(n)
ll maxAbsDiff(const vector<ll>& a) {
    if (a.empty()) return 0;
    return *max_element(a.begin(), a.end()) - *min_element(a.begin(), a.end());
}

/* ==================================================================
 * 4. ADVANCED UTILITIES
 * ================================================================== */

// 🆕 Fenwick Tree (Binary Indexed Tree) for counting inversions or conditional pairs
struct Fenwick {
    int n;
    vector<ll> tree;
    Fenwick(int n) : n(n), tree(n + 1, 0) {}
    void add(int i, ll delta) { for (; i <= n; i += i & -i) tree[i] += delta; }
    ll query(int i) { ll sum = 0; for (; i > 0; i -= i & -i) sum += tree[i]; return sum; }
};

// 🆕 Counts inversions (pairs i < j where a[i] > a[j]). O(n log n)
ll countInversions(vector<ll> a) {
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    Fenwick bit(vals.size());
    ll inv = 0;
    for (int i = (int)a.size() - 1; i >= 0; i--) {
        int pos = lower_bound(vals.begin(), vals.end(), a[i]) - vals.begin() + 1;
        inv += bit.query(pos - 1);
        bit.add(pos, 1);
    }
    return inv;
}

// 🆕 Sum of maximums of all possible subarrays. O(n)
ll sumOfSubarrayMax(const vector<ll>& a) {
    int n = a.size();
    if (n == 0) return 0;
    vector<int> left(n), right(n);
    vector<int> st;
    for (int i = 0; i < n; i++) {
        while (!st.empty() && a[st.back()] <= a[i]) st.pop_back();
        left[i] = st.empty() ? -1 : st.back();
        st.push_back(i);
    }
    st.clear();
    for (int i = n - 1; i >= 0; i--) {
        while (!st.empty() && a[st.back()] < a[i]) st.pop_back();
        right[i] = st.empty() ? n : st.back();
        st.push_back(i);
    }
    ll ans = 0;
    for (int i = 0; i < n; i++) {
        ll count = (ll)(i - left[i]) * (right[i] - i);
        ans += count * a[i]; // If modulo is required, add % MOD here
    }
    return ans;
}

// 🆕 Sum of minimums of all possible subarrays. O(n)
ll sumOfSubarrayMin(const vector<ll>& a) {
    int n = a.size();
    if (n == 0) return 0;
    vector<int> left(n), right(n);
    vector<int> st;
    for (int i = 0; i < n; i++) {
        while (!st.empty() && a[st.back()] >= a[i]) st.pop_back();
        left[i] = st.empty() ? -1 : st.back();
        st.push_back(i);
    }
    st.clear();
    for (int i = n - 1; i >= 0; i--) {
        while (!st.empty() && a[st.back()] > a[i]) st.pop_back();
        right[i] = st.empty() ? n : st.back();
        st.push_back(i);
    }
    ll ans = 0;
    for (int i = 0; i < n; i++) {
        ll count = (ll)(i - left[i]) * (right[i] - i);
        ans += count * a[i]; // If modulo is required, add % MOD here
    }
    return ans;
}
