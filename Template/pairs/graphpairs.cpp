// Returns the sum of distances over all unordered node pairs (weighted tree). O(n)
// (each edge contributes w * size * (n - size))
ll treeSumDist(int n, const vector<array<ll, 2>>& edges) {   // {v, w}
    vector<vector<array<int, ll>>> g(n);
    for (auto& e : edges) { g[e[0]].push_back({(int)e[1], e[2]}); g[e[1]].push_back({(int)e[0], e[2]}); }
    vector<ll> sz(n, 1); ll ans = 0;
    function<void(int, int)> dfs = [&](int u, int p) {
        for (auto [v, w] : g[u]) if (v != p) {
            dfs(v, u);
            ans += w * sz[v] * (n - sz[v]);
            sz[u] += sz[v];
        }
    };
    dfs(0, -1);
    return ans;
}

// Returns the sum over all pairs of the MAX edge on their tree path.   O(n log n)  (DSU + sort asc)
ll treeMaxEdge(int n, vector<array<int, ll>> edges) {
    sort(edges.begin(), edges.end(), [](auto& a, auto& b) { return a[2] < b[2]; });
    vector<int> par(n), sz(n, 1); iota(par.begin(), par.end(), 0);
    function<int(int)> find = [&](int x) { return par[x] == x ? x : par[x] = find(par[x]); };
    ll ans = 0;
    for (auto& e : edges) {
        int u = find(e[0]), v = find(e[1]);
        ans += e[2] * sz[u] * sz[v];
        par[u] = v; sz[v] += sz[u];
    }
    return ans;
}

// Returns the sum over all pairs of the MIN edge on their tree path.   O(n log n)  (sort desc)
ll treeMinEdge(int n, vector<array<int, ll>> edges) {
    sort(edges.begin(), edges.end(), [](auto& a, auto& b) { return a[2] > b[2]; });
    vector<int> par(n), sz(n, 1); iota(par.begin(), par.end(), 0);
    function<int(int)> find = [&](int x) { return par[x] == x ? x : par[x] = find(par[x]); };
    ll ans = 0;
    for (auto& e : edges) {
        int u = find(e[0]), v = find(e[1]);
        ans += e[2] * sz[u] * sz[v];
        par[u] = v; sz[v] += sz[u];
    }
    return ans;
}

// Returns the sum of XOR-distances over all pairs (xor of path edges). O(n log C)
// (xor distance u..v = prefixXor[u] ^ prefixXor[v]  ->  just array XOR!)
ll treeXorSum(int n, const vector<array<int, ll>>& edges) {
    vector<vector<array<int, ll>>> g(n);
    for (auto& e : edges) { g[e[0]].push_back({e[1], e[2]}); g[e[1]].push_back({e[0], e[2]}); }
    vector<ll> px(n, 0);
    function<void(int, int)> dfs = [&](int u, int p) {
        for (auto [v, w] : g[u]) if (v != p) { px[v] = px[u] ^ w; dfs(v, u); }
    };
    dfs(0, -1);
    return Pairs::Xor(px);
}

// Returns the number of unordered pairs in the same connected component. O(n + m)
ll sameCompPairs(int n, const vector<array<int, int>>& edges) {
    vector<int> par(n), sz(n, 1); iota(par.begin(), par.end(), 0);
    function<int(int)> find = [&](int x) { return par[x] == x ? x : par[x] = find(par[x]); };
    for (auto& e : edges) {
        int u = find(e[0]), v = find(e[1]);
        if (u != v) { par[u] = v; sz[v] += sz[u]; }
    }
    ll ans = 0;
    for (int i = 0; i < n; i++) if (find(i) == i) ans += sz[i] * (sz[i] - 1) / 2;
    return ans;
}

// Returns the number of length-2 paths (pairs counted per common neighbor). O(n)
ll pathsLen2(const vector<int>& deg) {
    ll r = 0;
    for (ll d : deg) r += d * (d - 1) / 2;
    return r;
}

const int MD2 = 5000;
// Returns the number of pairs at distance EXACTLY 2 (n <= 5000).        O(n^2 / 64)
ll pairsDist2(int n, const vector<array<int, int>>& edges) {
    vector<bitset<MD2>> nb(n);
    for (auto& e : edges) { nb[e[0]][e[1]] = 1; nb[e[1]][e[0]] = 1; }
    ll r = 0;
    for (int u = 0; u < n; u++)
        for (int v = u + 1; v < n; v++)
            if (!nb[u][v] && (nb[u] & nb[v]).any()) r++;
    return r;
}

const int MDR = 10000;
// Returns the number of ordered reachable pairs u->v, u!=v (DAG, n <= 10000). O(n*m/64)
ll dagReachablePairs(int n, const vector<array<int, int>>& edges) {
    vector<vector<int>> g(n), ind(n, vector<int>(1, 0));
    vector<int> indeg(n, 0);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); indeg[e[1]]++; }
    vector<int> topo;
    deque<int> q;
    for (int i = 0; i < n; i++) if (!indeg[i]) q.push_back(i);
    while (q.size()) { int u = q.front(); q.pop_front(); topo.push_back(u);
        for (int v : g[u]) if (--indeg[v] == 0) q.push_back(v); }
    vector<bitset<MDR>> reach(n);
    for (int t = n - 1; t >= 0; t--) {
        int u = topo[t];
        for (int v : g[u]) { reach[u] |= reach[v]; reach[u][v] = 1; }
    }
    ll r = 0;
    for (int u = 0; u < n; u++) r += (ll)reach[u].count();
    return r;
}

// Returns the number of pairs with tree distance <= K (weighted). O(n log^2 n) centroid decomposition
ll treeCountDistLeqK(int n, ll K, const vector<array<int, ll>>& edges) {
    vector<vector<array<int, ll>>> g(n);
    for (auto& e : edges) { g[e[0]].push_back({e[1], e[2]}); g[e[1]].push_back({e[0], e[2]}); }
    vector<int> sz(n), dead(n, 0);
    ll ans = 0;
    auto cntLeq = [&](vector<ll>& d) {
        sort(d.begin(), d.end());
        ll c = 0; int j = (int)d.size() - 1;
        for (int i = 0; i < (int)d.size(); i++) {
            while (j > i && d[i] + d[j] > K) j--;
            if (j <= i) break;
            c += j - i;
        }
        return c;
    };
    function<int(int, int)> getSz = [&](int u, int p) {
        sz[u] = 1;
        for (auto& e : g[u]) if (e[0] != p && !dead[e[0]]) sz[u] += getSz(e[0], u);
        return sz[u];
    };
    function<void(int)> decompose = [&](int entry) {
        int total = getSz(entry, -1), p = -1, u = entry;
        while (true) {
            int heavy = -1;
            for (auto& e : g[u]) if (!dead[e[0]] && e[0] != p && sz[e[0]] > total / 2) heavy = e[0];
            if (heavy == -1) break;
            p = u; u = heavy;
        }
        vector<ll> all = {0};
        for (auto& e : g[u]) if (!dead[e[0]]) {
            vector<ll> cur;
            function<void(int, int, ll)> col = [&](int x, int pr, ll d) {
                cur.push_back(d);
                for (auto& ee : g[x]) if (ee[0] != pr && !dead[ee[0]]) col(ee[0], x, d + ee[1]);
            };
            col(e[0], u, e[1]);
            ans -= cntLeq(cur);                    // pairs inside one subtree (don't pass centroid)
            all.insert(all.end(), cur.begin(), cur.end());
        }
        ans += cntLeq(all);                        // pairs through centroid (+ centroid itself)
        dead[u] = 1;
        for (auto& e : g[u]) if (!dead[e[0]]) decompose(e[0]);
    };
    decompose(0);
    return ans;
}
