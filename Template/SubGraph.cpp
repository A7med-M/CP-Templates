namespace Tree {

/* =====================================================================
   Euler tour (flatten the tree)
   IDEA : one DFS writes nodes in entry order; the whole subtree of u
          becomes ONE contiguous segment [tin[u] .. tout[u]].
   USE  : turns any "subtree query" into a plain "array range query".
   ===================================================================== */
struct Euler { // convert tree to array
    int n, t = 0;
    vector<vector<int>> g;
    vector<int> tin, tout, ord;// tin = entry time, ord = node at position t
    Euler(int n, const vector<array<int, int>>& edges) : n(n), g(n), tin(n), tout(n), ord(n) {
        for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
        dfs(0, -1);
    }
    void dfs(int u, int p) {
        tin[u] = t; ord[t++] = u;// enter u
        for (int v : g[u]) if (v != p) dfs(v, u);
        tout[u] = t - 1;// last position inside u's subtree
    }
};

/* =====================================================================
   SubtreeDS : lazy segment tree over the Euler tour
   SUPPORTS (all O(log n)):
     addNode(u, v)    -> add v to one node .. v[u] += v;
     addSubtree(u, v) -> add v to EVERY node in subtree of u (range add) .. 
     queryNode(u)     -> value of one node
     querySubtree(u)  -> sum of values inside subtree of u (range sum)
   ===================================================================== */
struct SubtreeDS {
    Euler eu; int n;
    vector<ll> sum, laz;
    SubtreeDS(const vector<ll>& val, const vector<array<int, int>>& edges) : eu(val.size(), edges), n(val.size()) {
        sum.assign(4 * n, 0); laz.assign(4 * n, 0);
        build(1, 0, n - 1, val);
    }
    void build(int nd, int s, int e, const vector<ll>& val) {
        if (s == e) { sum[nd] = val[eu.ord[s]]; return; }          // position s holds node ord[s]
        int m = (s + e) / 2; build(2 * nd, s, m, val); build(2 * nd + 1, m + 1, e, val);
        sum[nd] = sum[2 * nd] + sum[2 * nd + 1];
    }
    void apply(int nd, int s, int e, ll v) { sum[nd] += v * (e - s + 1); laz[nd] += v; }
    void push(int nd, int s, int e) { if (laz[nd]) { int m = (s + e) / 2; apply(2 * nd, s, m, laz[nd]); apply(2 * nd + 1, m + 1, e, laz[nd]); laz[nd] = 0; } }
    void upd(int nd, int s, int e, int l, int r, ll v) {
        if (r < s || e < l) return;
        if (l <= s && e <= r) { apply(nd, s, e, v); return; }
        push(nd, s, e); int m = (s + e) / 2;
        upd(2 * nd, s, m, l, r, v); upd(2 * nd + 1, m + 1, e, l, r, v);
        sum[nd] = sum[2 * nd] + sum[2 * nd + 1];
    }
    ll qry(int nd, int s, int e, int l, int r) {
        if (r < s || e < l) return 0;
        if (l <= s && e <= r) return sum[nd];
        push(nd, s, e); int m = (s + e) / 2;
        return qry(2 * nd, s, m, l, r) + qry(2 * nd + 1, m + 1, e, l, r);
    }
    void addNode(int u, ll v) { upd(1, 0, n - 1, eu.tin[u], eu.tin[u], v); }
    void addSubtree(int u, ll v) { upd(1, 0, n - 1, eu.tin[u], eu.tout[u], v); }
    ll queryNode(int u) { return qry(1, 0, n - 1, eu.tin[u], eu.tin[u]); }
    ll querySubtree(int u) { return qry(1, 0, n - 1, eu.tin[u], eu.tout[u]); }
};

/* =====================================================================
   sumDistAll : rerooting DP
   RETURNS : ans[u] = sum of distances from u to ALL other nodes (weighted tree)
   IDEA : 1st DFS = subtree sizes + "downward" sums.
          2nd DFS = move the root: the "up" part of a child is built from
          the parent's answer minus the child's contribution.
   O(n)
   ===================================================================== */
vector<ll> sumDistAll(int n, const vector<array<int, ll>>& edges) {
    vector<vector<array<int, ll>>> g(n);
    for (auto& e : edges) { g[e[0]].push_back({e[1], e[2]}); g[e[1]].push_back({e[0], e[2]}); }
    vector<ll> sz(n, 1), down(n, 0), ans(n);
    function<void(int, int)> d1 = [&](int u, int p) {
        for (auto [v, w] : g[u]) if (v != p) { d1(v, u); sz[u] += sz[v]; down[u] += down[v] + w * sz[v]; }
    };
    function<void(int, int, ll)> d2 = [&](int u, int p, ll up) {   // up = sum of dists from nodes OUTSIDE subtree(u) to u
        ans[u] = down[u] + up;
        for (auto [v, w] : g[u]) if (v != p)
            d2(v, u, up + (down[u] - down[v] - w * sz[v]) + w * (n - sz[v]));
    };
    d1(0, -1); d2(0, -1, 0);
    return ans;
}

/* =====================================================================
   LCA : binary lifting
   BUILD  : O(n log n).  QUERY : O(log n).
   lca(u,v)   : lowest common ancestor.
   dist(u,v)  : sum of edge weights on the path u..v
                (prefix distance from root: d[u]+d[v]-2*d[lca]).
   pathMax(u,v): maximum EDGE weight on the path u..v
                (mx[u][j] = max edge jumping 2^j steps up).
   ===================================================================== */
struct LCA {
    int n, LOG = 1;
    vector<vector<int>> up, mx;      // up = 2^j ancestor, mx = max edge on that jump
    vector<int> dep;
    vector<ll> dsum;                 // distance from root
    LCA(int n, const vector<array<int, ll>>& edges) : n(n), dep(n), dsum(n) {
        while ((1 << LOG) < n) LOG++;
        vector<vector<array<int, ll>>> g(n);
        for (auto& e : edges) { g[e[0]].push_back({e[1], e[2]}); g[e[1]].push_back({e[0], e[2]}); }
        up.assign(n, vector<int>(LOG)); mx.assign(n, vector<int>(LOG, 0));
        vector<int> par(n, -1), pw(n, 0);
        function<void(int, int, ll, int)> dfs = [&](int u, int p, ll d, int w) {
            par[u] = p; pw[u] = w; dep[u] = p < 0 ? 0 : dep[p] + 1; dsum[u] = d;
            for (auto [v, ww] : g[u]) if (v != p) dfs(v, u, d + ww, ww);
        };
        dfs(0, -1, 0, 0);
        for (int u = 0; u < n; u++) { up[u][0] = par[u] < 0 ? u : par[u]; mx[u][0] = pw[u]; }
        for (int j = 1; j < LOG; j++) for (int u = 0; u < n; u++) {
            up[u][j] = up[up[u][j - 1]][j - 1];
            mx[u][j] = max(mx[u][j - 1], mx[up[u][j - 1]][j - 1]);
        }
    }
    int lca(int u, int v) {
        if (dep[u] < dep[v]) swap(u, v);
        int d = dep[u] - dep[v];                          // lift u to v's depth
        for (int j = 0; j < LOG; j++) if (d >> j & 1) u = up[u][j];
        if (u == v) return u;
        for (int j = LOG - 1; j >= 0; j--) if (up[u][j] != up[v][j]) { u = up[u][j]; v = up[v][j]; }
        return up[u][0];
    }
    ll dist(int u, int v) { return dsum[u] + dsum[v] - 2 * dsum[lca(u, v)]; }
    int pathMax(int u, int v) {
        int l = lca(u, v), r = 0;
        auto climb = [&](int u) {
            int d = dep[u] - dep[l];
            for (int j = 0; j < LOG; j++) if (d >> j & 1) { r = max(r, mx[u][j]); u = up[u][j]; }
        };
        climb(u); climb(v);
        return r;
    }
};

/* =====================================================================
   HLD : Heavy-Light Decomposition + segment tree
   IDEA : split the tree into chains; any path = O(log n) chain pieces;
          each piece is a contiguous segment in `pos` order.
   SUPPORTS :
     setNode(u, v) : assign node value.                     O(log n)
     path(u, v)    : {sum, max} of NODE values on path.     O(log^2 n)
   (for EDGE values: store the edge weight in the deeper endpoint)
   ===================================================================== */
struct HLD {
    int n, t = 0;
    vector<int> par, dep, sz, heavy, head, pos;
    vector<ll> S, M, base;
    vector<vector<int>> g;
    HLD(int n, const vector<array<int, int>>& edges, vector<ll> val)
        : n(n), par(n, -1), dep(n), sz(n, 1), heavy(n, -1), head(n), pos(n), S(4 * n), M(4 * n, LLONG_MIN), g(n) {
        for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
        dfs(0); decompose(0, 0);
        base.assign(n, 0);
        for (int u = 0; u < n; u++) base[pos[u]] = val[u];
        build(1, 0, n - 1);
    }
    void dfs(int u) {                                     // sizes + heaviest child
        int b = 0;
        for (int v : g[u]) if (v != par[u]) {
            par[v] = u; dep[v] = dep[u] + 1; dfs(v); sz[u] += sz[v];
            if (sz[v] > b) { b = sz[v]; heavy[u] = v; }
        }
    }
    void decompose(int u, int h) {                        // heavy child continues the chain
        head[u] = h; pos[u] = t++;
        if (heavy[u] != -1) decompose(heavy[u], h);
        for (int v : g[u]) if (v != par[u] && v != heavy[u]) decompose(v, v);
    }
    void build(int nd, int s, int e) {
        if (s == e) { S[nd] = M[nd] = base[s]; return; }
        int m = (s + e) / 2; build(2 * nd, s, m); build(2 * nd + 1, m + 1, e);
        S[nd] = S[2 * nd] + S[2 * nd + 1]; 
        M[nd] = max(M[2 * nd], M[2 * nd + 1]);
    }
    void setP(int nd, int s, int e, int i, ll v) {
        if (s == e) { S[nd] = M[nd] = v; return; }
        int m = (s + e) / 2;
        if (i <= m) setP(2 * nd, s, m, i, v); else setP(2 * nd + 1, m + 1, e, i, v);
        S[nd] = S[2 * nd] + S[2 * nd + 1]; M[nd] = max(M[2 * nd], M[2 * nd + 1]);
    }
    pair<ll, ll> qry(int nd, int s, int e, int l, int r) {
        if (r < s || e < l) return {0, LLONG_MIN};
        if (l <= s && e <= r) return {S[nd], M[nd]};
        int m = (s + e) / 2;
        auto a = qry(2 * nd, s, m, l, r), b = qry(2 * nd + 1, m + 1, e, l, r);
        return {a.first + b.first, max(a.second, b.second)};
    }
    void setNode(int u, ll v) { setP(1, 0, n - 1, pos[u], v); }
    pair<ll, ll> path(int u, int v) {                     // climb chain by chain
        pair<ll, ll> r = {0, LLONG_MIN};
        while (head[u] != head[v]) {
            if (dep[head[u]] < dep[head[v]]) swap(u, v);
            auto q = qry(1, 0, n - 1, pos[head[u]], pos[u]);
            r = {r.first + q.first, max(r.second, q.second)};
            u = par[head[u]];
        }
        if (dep[u] > dep[v]) swap(u, v);                  // same chain: final piece
        auto q = qry(1, 0, n - 1, pos[u], pos[v]);
        return {r.first + q.first, max(r.second, q.second)};
    }
};

/* =====================================================================
   subtreeDistinct : small-to-large (DSU on tree style)
   RETURNS : ans[u] = number of DISTINCT values inside subtree of u.
   IDEA : each subtree returns its value-set; always merge the SMALL set
          into the BIG one -> O(n log n) merges (O(n log^2 n) with set).
   ===================================================================== */
vector<int> subtreeDistinct(const vector<int>& a, const vector<array<int, int>>& edges) {
    int n = a.size();
    vector<vector<int>> g(n);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
    vector<int> ans(n);
    function<set<int>*(int, int)> dfs = [&](int u, int p) -> set<int>* {
        set<int>* best = nullptr;
        vector<set<int>*> kids;
        for (int v : g[u]) if (v != p) kids.push_back(dfs(v, u));
        for (auto* s : kids) if (!best || s->size() > best->size()) best = s;   // keep the biggest
        if (!best) best = new set<int>();
        for (auto* s : kids) if (s != best) { for (int x : *s) best->insert(x); delete s; }
        best->insert(a[u]);
        ans[u] = best->size();
        return best;
    };
    dfs(0, -1);
    return ans;
}

/* =====================================================================
   countConnectedSubgraphs // count subarray 
   RETURNS : #non-empty connected induced subgraphs, mod MOD.
   IDEA : root the tree; dp[u] = #(connected pieces hanging below u that
          contain u) = prod(1 + dp[child]).  Every connected subgraph has
          exactly one TOPMOST node, so it is counted once in dp[top]:
          answer = sum of dp[u] over all u.
   O(n)
   ===================================================================== */
ll countConnectedSubgraphs(int n, const vector<array<int, int>>& edges, ll MOD = 1e9 + 7) {
    vector<vector<int>> g(n);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
    ll total = 0;
    function<ll(int, int)> dfs = [&](int u, int p) {
        ll r = 1;
        for (int v : g[u]) if (v != p) r = r * (1 + dfs(v, u)) % MOD;
        total = (total + r) % MOD;
        return r;
    };
    dfs(0, -1);
    return total;
}

/* =====================================================================
   countIndependentSetsTree
   RETURNS : #independent sets (empty set included), mod MOD.
   IDEA : classic DP: in[u] = u taken  -> children must be free;
                     out[u] = u free   -> child may be taken or free.
   O(n)
   ===================================================================== */
ll countIndependentSetsTree(int n, const vector<array<int, int>>& edges, ll MOD = 1e9 + 7) {
    vector<vector<int>> g(n);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
    function<pair<ll, ll>(int, int)> dfs = [&](int u, int p) {
        ll in = 1, out = 1;
        for (int v : g[u]) if (v != p) {
            auto [vi, vo] = dfs(v, u);
            in = in * vo % MOD;                    // u taken -> v must NOT be taken
            out = out * (vi + vo) % MOD;           // u free  -> v anything
        }
        return pair{in, out};
    };
    auto [i, o] = dfs(0, -1);
    return (i + o) % MOD;
}

/* =====================================================================
   treeMaxMatching
   RETURNS : size of a maximum matching (set of disjoint edges).
   IDEA : dfs returns (a, b): a = best in subtree when u is STILL FREE to
          be matched with its parent, b = best when u is ALREADY matched
          upward.  Matching u with a child v gains (1 + b_v - a_v).
   O(n)
   ===================================================================== */
int treeMaxMatching(int n, const vector<array<int, int>>& edges) {
    vector<vector<int>> g(n);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
    function<pair<int, int>(int, int)> dfs = [&](int u, int p) {
        int base = 0;
        int gmax = 0;
        for (int v : g[u]) if (v != p) {
            auto [a, b] = dfs(v, u);
            base += a;
            gmax = max(gmax, 1 + b - a);           // take edge (u,v) or not
        }
        return pair{base + gmax, base};
    };
    return dfs(0, -1).first;
}

/* =====================================================================
   treeDiameter
   RETURNS : the weighted diameter (longest path) of the tree.
   IDEA : two sweeps: farthest node from 0, then farthest from that one.
   O(n)
   ===================================================================== */
ll treeDiameter(int n, const vector<array<int, ll>>& edges) {
    vector<vector<array<int, ll>>> g(n);
    for (auto& e : edges) { g[e[0]].push_back({e[1], e[2]}); g[e[1]].push_back({e[0], e[2]}); }
    auto far = [&](int s) {
        pair<ll, int> best = {0, s};
        function<void(int, int, ll)> d = [&](int u, int p, ll d0) {
            if (d0 > best.first) best = {d0, u};
            for (auto [v, w] : g[u]) if (v != p) d(v, u, d0 + w);
        };
        d(s, -1, 0);
        return best;
    };
    return far(far(0).second).first;
}
}

namespace Graph {

/* =====================================================================
   bridgesArticulation (Tarjan low-link)
   RETURNS : {#bridges, art[]} where art[u] = 1 if u is an articulation point.
   IDEA : DFS tree with disc/low;  bridge  <=> low[v] > disc[u];
          articulation <=> low[v] >= disc[u] (non-root) or >1 children (root).
   O(n + m)   (assumes simple graph; handle multi-edges by edge ids if needed)
   ===================================================================== */
pair<int, vector<int>> bridgesArticulation(int n, const vector<array<int, 2>>& edges) {
    n += 1;
    vector<vector<int>> g(n);
    for (auto& e : edges) { g[e[0]].push_back(e[1]); g[e[1]].push_back(e[0]); }
    vector<int> disc(n, 0), low(n, 0);
    vector<int> art(n, 0);
    int timer = 1, br = 0;
    function<void(int, int)> dfs = [&](int u, int p) {
        disc[u] = low[u] = timer++;
        int childs = 0;
        for (int v : g[u]) {
            if (v == p) continue;
            if (!disc[v]) {
                dfs(v, u); childs++;
                low[u] = min(low[u], low[v]);
                if (low[v] > disc[u]) br++;                       // bridge
                if (p != -1 && low[v] >= disc[u]) art[u] = 1;     // articulation
            } else low[u] = min(low[u], disc[v]);                 // back edge
        }
        if (p == -1 && childs > 1) art[u] = 1;
    };
    for (int i = 0; i < n; i++) if (!disc[i]) dfs(i, -1);
    return {br, art};
}

/* =====================================================================
   scc : strongly connected components (Kosaraju)
   RETURNS : comp[u] = component id; ids are assigned so that a LOWER id
             is LATER in the condensation topological order
             (use comp order for DP on the DAG of components).
   O(n + m)
   ===================================================================== */
vector<int> scc(int n, const vector<array<int, int>>& edges) {
    vector<vector<int>> g(n), rg(n);                          // graph + reversed
    for (auto& e : edges) { g[e[0]].push_back(e[1]); rg[e[1]].push_back(e[0]); }
    vector<int> ord, comp(n, -1);
    vector<char> vis(n, 0);
    function<void(int)> d1 = [&](int u) { vis[u] = 1; for (int v : g[u]) if (!vis[v]) d1(v); ord.push_back(u); };  // finish times
    for (int i = 0; i < n; i++) if (!vis[i]) d1(i);
    int c = 0;
    function<void(int)> d2 = [&](int u) { comp[u] = c; for (int v : rg[u]) if (comp[v] < 0) d2(v); };// flood on reversed
    for (int i = n - 1; i >= 0; i--) if (comp[ord[i]] < 0) { d2(ord[i]); c++; }
    return comp;
}

/* =====================================================================
   TwoSAT
   USAGE : literal of var x :  x -> 2x,  !x -> 2x+1.
           or_(a, b)  adds clause (a OR b);  imply(a,b) adds a -> b.
           solve(out) : false if unsatisfiable, else fills out[x].
   IDEA : implication graph; satisfiable <=> no var shares an SCC with
          its negation; value = which of {x, !x} comes later in topo order.
   O(n + m)
   ===================================================================== */
struct TwoSAT {
    int n; vector<array<int, int>> es;
    TwoSAT(int n) : n(n) {}
    void imply(int a, int b) { es.push_back({a, b}); }
    void or_(int a, int b) { imply(a ^ 1, b); imply(b ^ 1, a); }
    bool solve(vector<bool>& out) {
        int N = 2 * n;
        vector<vector<int>> g(N), rg(N);
        for (auto& e : es) { g[e[0]].push_back(e[1]); rg[e[1]].push_back(e[0]); }
        vector<int> ord, comp(N, -1); vector<char> vis(N, 0);
        function<void(int)> d1 = [&](int u) { vis[u] = 1; for (int v : g[u]) if (!vis[v]) d1(v); ord.push_back(u); };
        for (int i = 0; i < N; i++) if (!vis[i]) d1(i);
        int c = 0;
        function<void(int)> d2 = [&](int u) { comp[u] = c; for (int v : rg[u]) if (comp[v] < 0) d2(v); };
        for (int i = N - 1; i >= 0; i--) if (comp[ord[i]] < 0) { d2(ord[i]); c++; }
        out.assign(n, false);
        for (int i = 0; i < n; i++) {
            if (comp[2 * i] == comp[2 * i + 1]) return false;      // x and !x together -> impossible
            out[i] = comp[2 * i] > comp[2 * i + 1];
        }
        return true;
    }
};

/* =====================================================================
   countSpanningTrees (Matrix-Tree / Kirchhoff)
   RETURNS : #spanning trees of the (multi)graph, mod MOD.
   IDEA : build Laplacian L = D - A; answer = any cofactor determinant.
          Gaussian elimination mod prime.
   O(n^3)   (n up to a few hundreds)
   ===================================================================== */
ll countSpanningTrees(int n, const vector<array<int, int>>& edges, ll MOD = 1e9 + 7) {
    auto pw = [&](ll b, ll e) { ll r = 1; for (b %= MOD; e; e >>= 1, b = b * b % MOD) if (e & 1) r = r * b % MOD; return r; };
    vector<vector<ll>> L(n, vector<ll>(n, 0));
    for (auto& e : edges) {
        int u = e[0], v = e[1];
        L[u][u] = (L[u][u] + 1) % MOD; L[v][v] = (L[v][v] + 1) % MOD;
        L[u][v] = (L[u][v] + MOD - 1) % MOD; L[v][u] = (L[v][u] + MOD - 1) % MOD;
    }
    int m = n - 1;                                   // delete last row/col implicitly
    ll det = 1;
    for (int i = 0; i < m; i++) {
        int piv = -1;
        for (int j = i; j < m; j++) if (L[j][i]) { piv = j; break; }
        if (piv < 0) return 0;                       // singular -> no spanning tree
        if (piv != i) { swap(L[piv], L[i]); det = det * (MOD - 1) % MOD; }   // row swap flips sign
        det = det * L[i][i] % MOD;
        ll inv = pw(L[i][i], MOD - 2);
        for (int j = i + 1; j < m; j++) {
            ll f = L[j][i] * inv % MOD;
            for (int k = i; k < m; k++) L[j][k] = (L[j][k] - f * L[i][k] % MOD + MOD) % MOD;
        }
    }
    return det;
}

/* =====================================================================
   mstWeight (Kruskal + DSU)
   RETURNS : total weight of a minimum spanning tree (forest if disconnected).
   IDEA : sort edges, take an edge iff it connects two components.
   O(m log m)
   ===================================================================== */
ll mstWeight(int n, vector<array<ll, int>> edges) {   // {weight, u, v}
    sort(edges.begin(), edges.end());
    vector<int> par(n), sz(n, 1); iota(par.begin(), par.end(), 0);
    function<int(int)> find = [&](int x) { return par[x] == x ? x : par[x] = find(par[x]); };
    ll r = 0;
    for (auto& e : edges) {
        int u = find(e[1]), v = find(e[2]);
        if (u != v) { r += e[0]; par[u] = v; }
    }
    return r;
}

/* =====================================================================
   dagLongestPath
   RETURNS : maximum total weight of a path in a DAG (edges {u, v, w}).
   IDEA : relax edges in topological order (Kahn).
   O(n + m)
   ===================================================================== */
ll dagLongestPath(int n, const vector<array<int, ll>>& edges) {
    vector<int> indeg(n, 0);
    vector<vector<array<int, ll>>> g(n);
    for (auto& e : edges) { g[e[0]].push_back({e[1], e[2]}); indeg[e[1]]++; }
    deque<int> q;
    for (int i = 0; i < n; i++) if (!indeg[i]) q.push_back(i);
    vector<ll> dp(n, 0);
    ll best = 0;
    while (q.size()) {
        int u = q.front(); q.pop_front();
        best = max(best, dp[u]);
        for (auto [v, w] : g[u]) { dp[v] = max(dp[v], dp[u] + w); if (--indeg[v] == 0) q.push_back(v); }
    }
    return best;
}

/* =====================================================================
   eulerCircuit (Hierholzer), undirected
   RETURNS : vertex sequence of an Euler circuit (REVERSED), or {} if some
             vertex has odd degree (no circuit exists).
   IDEA : walk greedily, pop dead ends onto the answer stack.
   O(n + m)
   ===================================================================== */
vector<int> eulerCircuit(int n, const vector<array<int, 2>>& edges) {
    vector<int> deg(n, 0);
    for (auto& e : edges) { deg[e[0]]++; deg[e[1]]++; }
    for (int d : deg) if (d & 1) return {}; // odd degree -> impossible
    vector<vector<array<int, 2>>> g(n); // {to, edgeId}
    for (int i = 0; i < (int)edges.size(); i++) {
        g[edges[i][0]].push_back({edges[i][1], i});
        g[edges[i][1]].push_back({edges[i][0], i});
    }
    vector<char> used(edges.size(), 0);
    vector<int> res, ptr(n, 0), st;
    
    int s = 0; 
    if(deg[s] == 0) return  {}; // must start the first edges 
    while (s < n && !deg[s]) s++;
    if (s == n) return {0}; // no edges at all
    st.push_back(s);
    while (st.size()) {
        int u = st.back();
        while (ptr[u] < (int)g[u].size() && used[g[u][ptr[u]][1]]) ptr[u]++;
        if (ptr[u] == (int)g[u].size()) { res.push_back(u); st.pop_back(); }   // dead end -> output
        else { used[g[u][ptr[u]][1]] = 1; st.push_back(g[u][ptr[u]][0]); }
    }
    if(res.size() != edges.size() + 1) return {}; // must using all edges 
    return res;
}

/* =====================================================================
   bipartiteMatching (Kuhn)
   INPUT : left side = 0..nl-1, right side = 0..nr-1, edges left->right.
   RETURNS : size of a maximum matching.
   IDEA : try to augment each left node with one DFS.
   O(V * E) worst case (fast in practice)
   ===================================================================== */
int bipartiteMatching(int nl, int nr, const vector<array<int, int>>& edges) {
    vector<vector<int>> g(nl);
    for (auto& e : edges) g[e[0]].push_back(e[1]);
    vector<int> mr(nr, -1); // right -> matched left
    vector<char> vis;
    function<bool(int)> ku = [&](int u) {
        if (vis[u]) return false;
        vis[u] = 1;
        for (int v : g[u]) if (mr[v] < 0 || ku(mr[v])) { mr[v] = u; return true; }  // steal / augment
        return false;
    };
    int r = 0;
    for (int u = 0; u < nl; u++) { vis.assign(nl, 0); if (ku(u)) r++; }
    return r;
}
}
/* =====================================================================
 LinkCut : DYNAMIC tree (splay-based)
 SUPPORTS (O(log n) amortized each):
   makeroot / link / cut / connected
   pathSum(u,v), pathAdd(u,v,w)  (lazy add on path)
 ===================================================================== */
struct LinkCut {
  struct Node { int p = 0, c[2] = {0, 0}; ll val = 0, sum = 0, laz = 0; int sz = 1; bool rev = false; };
  vector<Node> t;
  LinkCut(int n = 0) { t.resize(n + 1); }
  void setValue(int x, ll v) { t[x].val = v; t[x].sum = v; }
  bool isRoot(int x) { return t[t[x].p].c[0] != x && t[t[x].p].c[1] != x; }
  void apply(int x, ll v) { if (x) { t[x].val += v; t[x].laz += v; t[x].sum += v * t[x].sz; } }
  void push(int x) {
      if (x && t[x].laz) { apply(t[x].c[0], t[x].laz); apply(t[x].c[1], t[x].laz); t[x].laz = 0; }
      if (x && t[x].rev) {
          if (t[x].c[0]) t[t[x].c[0]].rev ^= 1;
          if (t[x].c[1]) t[t[x].c[1]].rev ^= 1;
          swap(t[x].c[0], t[x].c[1]);
          t[x].rev = false;
      }
  }
  void upd(int x) { if (x) { t[x].sz = 1 + t[t[x].c[0]].sz + t[t[x].c[1]].sz; t[x].sum = t[x].val + t[t[x].c[0]].sum + t[t[x].c[1]].sum; } }
  void rotate(int x) {
      int p = t[x].p, g = t[p].p;
      int d = t[p].c[1] == x;
      if (!isRoot(p)) t[g].c[t[g].c[1] == p] = x;
      t[x].p = g;
      t[p].c[d] = t[x].c[!d]; if (t[x].c[!d]) t[t[x].c[!d]].p = p;
      t[x].c[!d] = p; t[p].p = x;
      upd(p); upd(x);
  }
  void splay(int x) {
      static vector<int> path;
      path.clear();
      for (int u = x; ; u = t[u].p) { path.push_back(u); if (isRoot(u)) break; }
      for (int i = (int)path.size() - 1; i >= 0; i--) push(path[i]);
      while (!isRoot(x)) {
          int p = t[x].p;
          if (!isRoot(p)) rotate((t[t[p].p].c[1] == p) == (t[p].c[1] == x) ? p : x);
          rotate(x);
      }
  }
  void access(int x) {
      for (int y = 0; x; x = t[y = x].p) { splay(x); t[x].c[1] = y; upd(x); }
  }
  void makeroot(int x) { access(x); splay(x); t[x].rev ^= 1; }
  bool connected(int u, int v) { if (u == v) return true; access(u); access(v); return t[u].p != 0; }
  void link(int u, int v) { makeroot(u); t[u].p = v; }
  void cut(int u, int v) { makeroot(u); access(v); splay(v); t[v].c[0] = 0; t[u].p = 0; upd(v); }
  ll pathSum(int u, int v) { makeroot(u); access(v); splay(v); return t[v].sum; }
  void pathAdd(int u, int v, ll w) { makeroot(u); access(v); splay(v); apply(v, w); }
};

/* =====================================================================
 buildAux : virtual (auxiliary) tree of a subset
 RETURNS : nodes (sorted by tin), parent[], w[] (distance to parent);
           nodes = subset + all pairwise LCAs.  O(k log k)
 USE  : run a DP only on the "important" nodes instead of whole tree.
 ===================================================================== */
struct AuxTree { vector<int> nodes, parent; vector<ll> w; };
AuxTree buildAux(vector<int> vs, int n, const vector<array<int, ll>>& edges) {
  vector<array<int, int>> ie;
  for (auto& e : edges) ie.push_back({(int)e[0], (int)e[1]});
  Tree::Euler eu(n, ie);
  Tree::LCA L(n, edges);
  auto isAnc = [&](int a, int b) { return eu.tin[a] <= eu.tin[b] && eu.tout[b] <= eu.tout[a]; };
  sort(vs.begin(), vs.end(), [&](int a, int b) { return eu.tin[a] < eu.tin[b]; });
  int m = vs.size();
  for (int i = 0; i + 1 < m; i++) vs.push_back(L.lca(vs[i], vs[i + 1]));
  sort(vs.begin(), vs.end(), [&](int a, int b) { return eu.tin[a] < eu.tin[b]; });
  vs.erase(unique(vs.begin(), vs.end()), vs.end());
  AuxTree out;
  vector<int> st;
  for (int u : vs) {
      while (st.size() > 1 && !isAnc(st.back(), u)) st.pop_back();
      if (st.size()) { out.parent.push_back(st.back()); out.w.push_back(L.dsum[u] - L.dsum[st.back()]); }
      else { out.parent.push_back(-1); out.w.push_back(0); }
      st.push_back(u);
      out.nodes.push_back(u);
  }
  return out;
}

/* =====================================================================
 DSURollback : DSU without path compression, undo-able
 snap() = checkpoint; rollback(to) undoes all unions after it.
 ===================================================================== */
struct DSURollback {
  vector<int> par, sz;
  vector<array<int, int>> stk;
  DSURollback(int n) : par(n), sz(n, 1) { iota(par.begin(), par.end(), 0); }
  int find(int x) { while (par[x] != x) x = par[x]; return x; }
  int snap() { return stk.size(); }
  void rollback(int to) {
      while ((int)stk.size() > to) {
          auto b = stk.back(); stk.pop_back();        // {v, oldSz}
          auto a = stk.back(); stk.pop_back();        // {u, oldPar}
          sz[b[0]] = b[1]; par[a[0]] = a[1];
      }
  }
  void unite(int u, int v) {
      u = find(u); v = find(v);
      if (u == v) return;
      if (sz[u] > sz[v]) swap(u, v);
      stk.push_back({u, par[u]});
      stk.push_back({v, sz[v]});
      par[u] = v; sz[v] += sz[u];
  }
};

/* =====================================================================
 offlineConnectivity : dynamic connectivity OFFLINE
 ops: {1,u,v} add edge, {2,u,v} remove edge, {3,u,v} query "connected?"
 IDEA : each edge lives on a time segment; put segments in a segment
        tree over time; DFS with DSU rollback.  O((n + q) log q)
 ===================================================================== */
vector<char> offlineConnectivity(int n, const vector<array<int, ll>>& ops) {
  int T = ops.size();
  auto key = [&](int u, int v) { return u < v ? make_pair(u, v) : make_pair(v, u); };
  map<pair<int, int>, int> open;
  vector<vector<pair<int, int>>> seg(4 * T + 4);
  function<void(int, int, int, int, int, pair<int, int>)> addSeg = [&](int nd, int s, int e, int l, int r, pair<int, int> ed) {
      if (r < s || e < l) return;
      if (l <= s && e <= r) { seg[nd].push_back(ed); return; }
      int m = (s + e) / 2;
      addSeg(2 * nd, s, m, l, r, ed); addSeg(2 * nd + 1, m + 1, e, l, r, ed);
  };
  for (int t = 0; t < T; t++) {
      int op = ops[t][0], u = ops[t][1], v = ops[t][2];
      if (op == 1) open[key(u, v)] = t;
      else if (op == 2) { auto it = open.find(key(u, v)); addSeg(1, 0, T - 1, it->second, t - 1, key(u, v)); open.erase(it); }
  }
  for (auto& [k, t0] : open) addSeg(1, 0, T - 1, t0, T - 1, k);
  DSURollback dsu(n);
  vector<char> ans;
  function<void(int, int, int)> go = [&](int nd, int s, int e) {
      int sn = dsu.snap();
      for (auto& [u, v] : seg[nd]) dsu.unite(u, v);
      if (s == e) { if (ops[s][0] == 3) ans.push_back(dsu.find(ops[s][1]) == dsu.find(ops[s][2])); }
      else { int m = (s + e) / 2; go(2 * nd, s, m); go(2 * nd + 1, m + 1, e); }
      dsu.rollback(sn);
  };
  if (T) go(1, 0, T - 1);
  return ans;
}

/* =====================================================================
 bridgeTree : 2-edge-connected condensation
 RETURNS : {comp[u], treeEdges} — components joined by bridges form a tree.
 USE  : path queries "up to bridges" become tree queries.  O(n + m)
 ===================================================================== */
pair<vector<int>, vector<array<int, int>>> bridgeTree(int n, const vector<array<int, int>>& edges) {
  int m = edges.size();
  vector<vector<array<int, int>>> g(n);
  for (int i = 0; i < m; i++) { g[edges[i][0]].push_back({edges[i][1], i}); g[edges[i][1]].push_back({edges[i][0], i}); }
  vector<int> disc(n, 0), low(n, 0);
  vector<char> isB(m, 0);
  int timer = 1;
  function<void(int, int)> dfs = [&](int u, int pe) {
      disc[u] = low[u] = timer++;
      for (auto [v, ei] : g[u]) {
          if (ei == pe) continue;
          if (!disc[v]) { dfs(v, ei); low[u] = min(low[u], low[v]); if (low[v] > disc[u]) isB[ei] = 1; }
          else low[u] = min(low[u], disc[v]);
      }
  };
  for (int i = 0; i < n; i++) if (!disc[i]) dfs(i, -1);
  vector<int> comp(n, -1);
  int c = 0;
  function<void(int)> flood = [&](int u) {
      for (auto [v, ei] : g[u]) if (!isB[ei] && comp[v] < 0) { comp[v] = comp[u]; flood(v); }
  };
  for (int i = 0; i < n; i++) if (comp[i] < 0) { comp[i] = c++; flood(i); }
  vector<array<int, int>> te;
  for (auto& e : edges) if (comp[e[0]] != comp[e[1]]) te.push_back({comp[e[0]], comp[e[1]]});
  return {comp, te};
}

/* =====================================================================
 Dinic : max flow.  O(V^2 E) worst, ~O(E sqrt V) on unit/bipartite.
 ===================================================================== */
struct Dinic {
  struct E { int to; ll cap; };
  vector<E> es; vector<vector<int>> g; vector<int> lev, ptr;
  int n, s, t;
  Dinic(int n) : n(n), g(n) {}
  void addEdge(int u, int v, ll cap) {
      g[u].push_back(es.size()); es.push_back({v, cap});
      g[v].push_back(es.size()); es.push_back({u, 0});
  }
  bool bfs() {
      lev.assign(n, -1); lev[s] = 0;
      deque<int> q{ s };
      while (q.size()) {
          int u = q.front(); q.pop_front();
          for (int id : g[u]) { auto& e = es[id]; if (e.cap && lev[e.to] < 0) { lev[e.to] = lev[u] + 1; q.push_back(e.to); } }
      }
      return lev[t] >= 0;
  }
  ll dfs(int u, ll f) {
      if (!f || u == t) return f;
      for (int& i = ptr[u]; i < (int)g[u].size(); i++) {
          int id = g[u][i]; auto& e = es[id];
          if (lev[e.to] == lev[u] + 1) {
              ll d = dfs(e.to, min(f, e.cap));
              if (d) { es[id].cap -= d; es[id ^ 1].cap += d; return d; }
          }
      }
      return 0;
  }
  ll maxflow(int s, int t) {
      this->s = s; this->t = t;
      ll f = 0;
      while (bfs()) { ptr.assign(n, 0); while (ll d = dfs(s, LLONG_MAX)) f += d; }
      return f;
  }
};

/* =====================================================================
 stoerWagner : global minimum cut (undirected, weighted).  O(n^3)
 ===================================================================== */
ll stoerWagner(int n, vector<vector<ll>> w) {
  vector<char> merged(n, 0);
  ll best = LLONG_MAX;
  for (int ph = 0; ph < n - 1; ph++) {
      vector<ll> ws(n, 0);
      vector<char> inA(n, 0);
      int prev = -1, sel = -1;
      for (int k = 0; k < n - ph; k++) {
          sel = -1;
          for (int i = 0; i < n; i++) if (!merged[i] && !inA[i] && (sel < 0 || ws[i] > ws[sel])) sel = i;
          inA[sel] = 1;
          if (k == n - ph - 1) {                       // last added = cut of this phase
              best = min(best, ws[sel]);
              if (prev >= 0) {
                  for (int i = 0; i < n; i++) { w[prev][i] += w[sel][i]; w[i][prev] += w[sel][i]; }
                  merged[sel] = 1;
              }
          } else {
              for (int i = 0; i < n; i++) if (!merged[i] && !inA[i]) ws[i] += w[sel][i];
              prev = sel;
          }
      }
  }
  return best;
}

/* =====================================================================
 hamiltonianMin : Held-Karp.  min cost Hamiltonian path.  O(2^n n^2)
 ===================================================================== */
ll hamiltonianMin(int n, const vector<vector<ll>>& d) {
  const ll INF = 4e18;
  vector<vector<ll>> dp(1 << n, vector<ll>(n, INF));
  for (int i = 0; i < n; i++) dp[1 << i][i] = 0;
  for (int m = 1; m < (1 << n); m++)
      for (int u = 0; u < n; u++) if ((m >> u & 1) && dp[m][u] < INF)
          for (int v = 0; v < n; v++) if (!(m >> v & 1))
              dp[m | 1 << v][v] = min(dp[m | 1 << v][v], dp[m][u] + d[u][v]);
  ll r = INF;
  for (int u = 0; u < n; u++) r = min(r, dp[(1 << n) - 1][u]);
  return r;
}
}
