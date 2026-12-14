/* ============ THE LEFTOVERS (FINAL BATCH) ============ */

// Returns the sum of floor((a[i] + a[j]) / m) over all pairs.O(n log n)
// floor((x+y)/m) = floor(x/m) + floor(y/m) + [x%m + y%m >= m]
ll floorSumPairs(const vector<ll>& a, ll m) {
    ll n = a.size(), Q = 0;
    vector<ll> r; r.reserve(n);
    for (ll x : a) { Q += x / m; r.push_back(x % m); }
    sort(r.begin(), r.end());
    ll less = 0; int j = n - 1;
    for (int i = 0; i < n; i++) {// pairs with r[i] + r[i'] < m
        while (j > i && r[i] + r[j] >= m) j--;
        if (j <= i) break;
        less += j - i;
    }
    return (n - 1) * Q + (n * (n - 1) / 2 - less);
}

// Returns the sum of (a[i] - a[j]) over inversion pairs (i < j, a[i] > a[j]). O(n log M)
ll inversionDiffSum(const vector<ll>& a) {
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> fc(M + 2, 0), fs(M + 2, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto add = [&](int i, ll dc, ll ds) { for (; i <= M; i += i & -i) { fc[i] += dc; fs[i] += ds; } };
    auto q = [&](int i) { ll c = 0, s = 0; for (; i > 0; i -= i & -i) { c += fc[i]; s += fs[i]; } return make_pair(c, s); };
    ll r = 0;
    for (ll x : a) {
        auto [lc, ls] = q(idx(x));
        auto [tc, ts] = q(M);
        r += (ts - ls) - x * (tc - lc);// strictly greater before x
        add(idx(x), 1, x);
    }
    return r;
}


// Returns the number of pairs with (a[i] XOR a[j]) a power of two.O(n log C)
ll countXorPowerOfTwo(const vector<ll>& a) {
    unordered_map<ll, ll> f; ll r = 0;
    for (ll x : a) {
        for (int b = 0; b <= 30; b++) r += f[x ^ (1LL << b)];
        f[x]++;
    }
    return r;
}

// Returns the number of DISTINCT values of a[i] + a[j] (i <= j).O(D * M / 64) bitset
ll countDistinctSums(const vector<ll>& a) {
    bitset<200001> have, sums;
    vector<ll> distinct;
    for (ll x : a) if (!have[x]) { have[x] = 1; distinct.push_back(x); }
    for (ll v : distinct) sums |= (have << v);
    return (ll)sums.count();
}

// Returns the number of pairs with (a[i] XOR a[j]) < K. O(n log C)
ll countXorLessK(const vector<ll>& a, ll K) {
vector<array<int, 2>> tr(1, { {-1, -1} });
vector<int> cnt(1, 0);
auto insert = [&](ll x) {
    int u = 0; cnt[0]++;
    for (int b = 30; b >= 0; b--) {
        int d = (x >> b) & 1;
        if (tr[u][d] < 0) { tr[u][d] = tr.size(); tr.push_back({ {-1, -1} }); cnt.push_back(0); }
        u = tr[u][d]; cnt[u]++;
    }
};

// Returns the number of pairs with (a[i] XOR a[j]) > K. O(n log C)
ll countXorGreaterK(const vector<ll>& a, ll K) {
    ll n = a.size();
    return n * (n - 1) / 2 - countXorLessK(a, K + 1);
}

// Returns the K-th (1-based) smallest XOR value over all pairs.O(n log^2 C)
ll kthPairXor(const vector<ll>& a, ll K) {
    ll lo = 0, hi = (1LL << 31) - 1;
    while (lo < hi) {
        ll mid = (lo + hi) / 2;
        if (countXorLessK(a, mid + 1) >= K) hi = mid; else lo = mid + 1;
    }
    return lo;
}

// Returns the K-th (1-based) smallest |a[i] - a[j]| over all pairs.O(n log n log range)
ll kthPairDiff(vector<ll> a, ll K) {
    sort(a.begin(), a.end());
    int n = a.size();
    auto cntLeq = [&](ll X) {
        ll c = 0; int j = 0;
        for (int i = 0; i < n; i++) {
            if (j < i) j = i;
            while (j + 1 < n && a[j + 1] - a[i] <= X) j++;
            c += j - i;
        }
        return c;
    };
    ll lo = 0, hi = a[n - 1] - a[0];
    while (lo < hi) { ll mid = (lo + hi) / 2; if (cntLeq(mid) >= K) hi = mid; else lo = mid + 1; }
    return lo;
}

// Returns the number of pairs with a[i] * a[j] < K (positive values).  O(n log n)
ll countMulLessK(vector<ll> a, ll K) {
    sort(a.begin(), a.end());
    ll c = 0; int j = a.size() - 1;
    for (int i = 0; i < (int)a.size(); i++) {
        while (j > i && a[i] * a[j] >= K) j--;
        if (j <= i) break;
        c += j - i;
    }
    return c;
}

// Returns the sum of (a[i] XOR a[j]) over pairs with j - i <= K. O(n log C)
ll xorWindow(const vector<ll>& a, ll K) {
    ll bc[31] = {0};
    deque<ll> win;
    ll r = 0;
    for (ll x : a) {
        if ((ll)win.size() == K) {
            ll y = win.front(); win.pop_front();
            for (int b = 0; b < 31; b++) bc[b] -= (y >> b) & 1;
        }
        ll w = win.size();
        for (int b = 0; b < 31; b++)
            if ((x >> b) & 1) r += w - bc[b]; else r += bc[b];
        for (int b = 0; b < 31; b++) bc[b] += (x >> b) & 1;
        win.push_back(x);
    }
    return r;
}

// Returns the sum of (a[i] & a[j]) over pairs with j - i <= K.O(n log C)
ll andWindow(const vector<ll>& a, ll K) {
    ll bc[31] = {0};
    deque<ll> win;
    ll r = 0;
    for (ll x : a) {
        if ((ll)win.size() == K) {
            ll y = win.front(); win.pop_front();
            for (int b = 0; b < 31; b++) bc[b] -= (y >> b) & 1;
        }
        for (int b = 0; b < 31; b++)
            if ((x >> b) & 1) r += bc[b];
        for (int b = 0; b < 31; b++) bc[b] += (x >> b) & 1;
        win.push_back(x);
    }
    return r;
}

// Returns the sum of max(a[i], a[j]) over pairs with j - i <= K.O(n log M)
ll maxWindowSum(const vector<ll>& a, ll K) {
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> fc(M + 2, 0), fs(M + 2, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto add = [&](int i, ll dc, ll ds) { for (; i <= M; i += i & -i) { fc[i] += dc; fs[i] += ds; } };
    auto q = [&](int i) { ll c = 0, s = 0; for (; i > 0; i -= i & -i) { c += fc[i]; s += fs[i]; } return make_pair(c, s); };
    deque<ll> win;
    ll r = 0;
    for (ll x : a) {
        if ((ll)win.size() == K) { ll y = win.front(); win.pop_front(); add(idx(y), -1, -y); }
        auto [lc, ls] = q(idx(x));
        auto [tc, ts] = q(M);
        r += x * lc + (ts - ls);                  // x is max vs <= x, they are max vs > x
        add(idx(x), 1, x);
        win.push_back(x);
    }
    return r;
}

// Returns the number of triangles in an undirected graph.O(m sqrt m)
// orient low-degree -> high-degree, then close wedges
ll countTriangles(int n, const vector<array<int, 2>>& edges) {
    vector<int> deg(n, 0);
    for (auto& e : edges) { deg[e[0]]++; deg[e[1]]++; }
    auto less = [&](int u, int v) { return deg[u] < deg[v] || (deg[u] == deg[v] && u < v); };
    vector<vector<int>> g(n);
    for (auto& e : edges) {
        int u = e[0], v = e[1];
        if (less(u, v)) g[u].push_back(v); else g[v].push_back(u);
    }
    vector<char> mark(n, 0);
    ll r = 0;
    for (int u = 0; u < n; u++) {
        for (int v : g[u]) mark[v] = 1;
        for (int v : g[u]) for (int w : g[v]) if (mark[w]) r++;
        for (int v : g[u]) mark[v] = 0;
    }
    return r;
}

// Returns for every node v: #pairs whose tree path passes through v.   O(n)
// C(n,2) - C(parent-side comp, 2) - sum over child subtrees C(sz, 2)
vector<ll> pairsThroughNode(int n, const vector<array<int, int>>& edges) {
    vector<vector<int>> g(n);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
    vector<ll> sz(n, 1), res(n);
    function<void(int, int)> dfs = [&](int u, int p) {
        ll sub = 0;
        for (int v : g[u]) if (v != p) {
            dfs(v, u);
            sz[u] += sz[v];
            sub += sz[v] * (sz[v] - 1) / 2;
        }
        ll up = n - sz[u];
        res[u] = 1LL * n * (n - 1) / 2 - sub - up * (up - 1) / 2;
    };
    dfs(0, -1);
    return res;
}

// Returns the number of pairs with a[i] + a[j] prime (values <= 1e6).  O(M log M)
// needs multiply() from the NTT template; diagonal (1+1=2) removed, then halve
ll countSumPrime(const vector<ll>& a) {
    const int M = 1000000;
    vector<ll> f(M + 1, 0);
    for (ll x : a) f[x]++;
    vector<ll> G = multiply(f, f);                // ordered pair counts per sum
    vector<char> isP(2 * M + 1, 1); isP[0] = isP[1] = 0;
    for (ll p = 2; p * p <= 2 * M; p++) if (isP[p]) for (ll t = p * p; t <= 2 * M; t += p) isP[t] = 0;
    ll ord = 0;
    for (int s = 2; s <= 2 * M; s++) if (isP[s]) ord += G[s];
    return (ord - f[1]) / 2;
}
