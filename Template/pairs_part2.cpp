/* ============ ADVANCED PAIRS (HARD MODE) ============ */

// Returns the number of pairs with a[i] * a[j] == K (positive values). O(sqrt K)
ll countMulK(const vector<ll>& a, ll K) {
unordered_map<ll, ll> f;
for (ll x : a) if (x && K % x == 0) f[x]++;
ll r = 0;
for (ll d = 1; d * d <= K; d++) {
    if (K % d) continue;
    ll e = K / d;
    if (d == e) r += f[d] * (f[d] - 1) / 2;
    else r += f[d] * f[e];
}
return r;
}

// Returns the number of pairs with gcd(a[i], a[j]) == K. O((M/K) log M)
ll countGcdK(const vector<ll>& a, ll K) {
int M = *max_element(a.begin(), a.end());
int L = M / K;
vector<ll> cnt(M + 1, 0), mu(L + 2, 0);
vector<int> pr; vector<char> comp(L + 2, 0); mu[1] = 1;
for (int i = 2; i <= L; i++) {
    if (!comp[i]) { pr.push_back(i); mu[i] = -1; }
    for (int p : pr) {
        if (1LL * p * i > L) break;
        comp[p * i] = 1;
        if (i % p == 0) { mu[p * i] = 0; break; }
        mu[p * i] = -mu[i];
    }
}
for (ll x : a) cnt[x]++;
ll r = 0;
for (int m = 1; m <= L; m++) {
    ll c = 0;
    for (ll t = 1LL * m * K; t <= M; t += m * K) c += cnt[t];
    r += mu[m] * c * (c - 1) / 2;
}
return r;
}

// Returns the number of pairs with lcm(a[i], a[j]) == K (values, K <= 1e6). O(2^w * M/K)
ll countLcmK(const vector<ll>& a, ll K) {
int M = *max_element(a.begin(), a.end());
vector<ll> cnt(M + 1, 0);
for (ll x : a) cnt[x]++;
ll kk = K; vector<ll> primes;
for (ll p = 2; p * p <= kk; p++) if (kk % p == 0) { primes.push_back(p); while (kk % p == 0) kk /= p; }
if (kk > 1) primes.push_back(kk);
int P = primes.size();
ll r = 0;
for (int mask = 0; mask < (1 << P); mask++) {
    ll d = 1; int sgn = 1;
    for (int b = 0; b < P; b++) if (mask >> b & 1) { d *= primes[b]; sgn = -sgn; }
    ll m = K / d;
    ll c = 0;
    for (ll t = m; t <= M; t += m) c += cnt[t];   // #elements dividing m
    r += sgn * c * (c - 1) / 2;
}
return r;
}

// Returns the number of pairs with (a[i] + a[j]) % K == 0. O(n + K)
ll countSumModK(const vector<ll>& a, ll K) {
vector<ll> c(K, 0);
for (ll x : a) c[((x % K) + K) % K]++;
ll r = c[0] * (c[0] - 1) / 2;
for (ll x = 1; 2 * x < K; x++) r += c[x] * c[K - x];
if (K % 2 == 0) r += c[K / 2] * (c[K / 2] - 1) / 2;
return r;
}

// Returns the number of pairs with (a[i] - a[j]) % K == 0. O(n + K)
ll countDiffModK(const vector<ll>& a, ll K) {
vector<ll> c(K, 0);
for (ll x : a) c[((x % K) + K) % K]++;
ll r = 0;
for (ll x : c) r += x * (x - 1) / 2;
return r;
}

// Returns the number of pairs with (a[i] & a[j]) == 0 (values < 2^20). O(B * 2^B)
ll countAndZero(const vector<ll>& a) {
const int B = 20, N = 1 << B;
vector<ll> F(N, 0);
for (ll x : a) F[x]++;
for (int b = 0; b < B; b++) // SOS DP: F[mask] = #elements subset of mask
    for (int m = 0; m < N; m++)
        if (m >> b & 1) F[m] += F[m ^ (1 << b)];
ll n0 = 0, ord = 0;
for (ll x : a) { n0 += (x == 0); ord += F[(N - 1) ^ x]; }
return (ord - n0) / 2;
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
auto countLess = [&](ll x) {
    int u = 0; ll r = 0;
    for (int b = 30; b >= 0; b--) {
        if (u < 0) break;
        int xb = (x >> b) & 1, kb = (K >> b) & 1;
        if (kb) {
            if (tr[u][xb] >= 0) r += cnt[tr[u][xb]];  // xor bit 0 < 1, rest free
            u = tr[u][1 - xb];                        // stay tight to K
        } else u = tr[u][xb];
    }
    return r;
};
  ll r = 0;
  for (ll x : a) { r += countLess(x); insert(x); }
  return r;
}

// ai % aj == 0 || aj % ai == 0
// Returns the number of unordered pairs where one value divides the other. O(M log M)
ll countDivisiblePairs(const vector<ll>& a) {
  int M = *max_element(a.begin(), a.end());
  vector<ll> f(M + 1, 0);
  for (ll x : a) f[x]++;
  ll D = 0, eq = 0;
  for (int v = 1; v <= M; v++) {
      if (!f[v]) continue;
      ll c = 0;
      for (int m = v; m <= M; m += v) c += f[m];
      D += f[v] * c;
      eq += f[v] * (f[v] - 1) / 2;
  }
  return D - (ll)a.size() - eq;
}
// gcd(ai, aj) == 1 -> sum += ai * aj
// Returns the sum of a[i]*a[j] over coprime pairs (gcd == 1).  O(M log M)
ll mulCoprime(const vector<ll>& a) {
  int M = *max_element(a.begin(), a.end());
  vector<ll> f(M + 1, 0), mu(M + 1, 0);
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
  for (ll x : a) f[x]++;
  ll r = 0;
  for (int d = 1; d <= M; d++) {
      if (!mu[d]) continue;
      ll S1 = 0, S2 = 0;
      for (int m = d; m <= M; m += d) { S1 += f[m] * m; S2 += f[m] * 1LL * m * m; }
      r += mu[d] * (S1 * S1 - S2) / 2;
  }
  return r;
}

// Returns the sum of |a[i]-a[j]| over pairs with index distance j - i <= K. O(n log M)
ll absDiffWindow(const vector<ll>& a, ll K) {
  vector<ll> vals = a;
  sort(vals.begin(), vals.end());
  vals.erase(unique(vals.begin(), vals.end()), vals.end());
  int M = vals.size();
  vector<ll> fc(M + 2, 0), fs(M + 2, 0);
  auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
  auto add = [&](int i, ll dc, ll ds) { for (; i <= M; i += i & -i) { fc[i] += dc; fs[i] += ds; } };
  auto q = [&](int i) { ll c = 0, s = 0; for (; i > 0; i -= i & -i) { c += fc[i]; s += fs[i]; } return make_pair(c, s); };
  ll r = 0;
  deque<ll> win;
  for (ll x : a) {
      auto [lc, ls] = q(idx(x) - 1);
      auto [tc, ts] = q(M);
      ll gc = tc - lc, gs = ts - ls;
      r += (x * lc - ls) + (gs - x * gc);
      add(idx(x), 1, x);
      win.push_back(x);
      if ((ll)win.size() > K) { ll y = win.front(); win.pop_front(); add(idx(y), -1, -y); }
  }
  return r;
}

/* ============ ARRAY PAIRS (LEGENDARY MODE) ============ */

// Returns the number of pairs with a[i] * a[j] a perfect square. O(n sqrt M)
// (product is square  <=>  both have the same square-free kernel)
ll countMulSquare(vector<ll> a) {
    map<ll, ll> f;
    for (ll x : a) {
        ll k = 1;
        for (ll p = 2; p * p <= x; p++) {
            int c = 0;
            while (x % p == 0) { x /= p; c ^= 1; }
            if (c) k *= p;
        }
        if (x > 1) k *= x;
        f[k]++;
    }
    ll r = 0;
    for (auto& [k, c] : f) r += c * (c - 1) / 2;
    return r;
}

// Returns the number of pairs with a[i] + a[j] a perfect square. O(n sqrt M)
ll countSumSquare(const vector<ll>& a, ll M) { // M = max element
    unordered_map<ll, ll> f; ll r = 0;
    for (ll x : a) {
        for (ll s = 0; s * s <= x + M; s++) {
            ll need = s * s - x;
            if (need >= 0) r += f[need];
        }
        f[x]++;
    }
    return r;
}

// Returns the K-th (1-based) smallest pair sum a[i]+a[j], i<j.  O(n log n log range)
ll kthPairSum(vector<ll> a, ll K) {
    sort(a.begin(), a.end());
    int n = a.size();
    auto countLeq = [&](ll X) {
        ll c = 0; int j = n - 1;
        for (int i = 0; i < n; i++) {
            while (j > i && a[i] + a[j] > X) j--;
            if (j <= i) break;
            c += j - i;
        }
        return c;
    };
    ll lo = a[0] + a[1], hi = a[n - 1] + a[n - 2];
    while (lo < hi) {
        ll mid = (lo + hi) / 2;
        if (countLeq(mid) >= K) hi = mid; else lo = mid + 1;
    }
    return lo;
}

// Returns the sum of Manhattan distances over all pairs of 2D points.  O(n log n)
ll manhattanSum(vector<ll> x, vector<ll> y) {
    auto ad = [](vector<ll> v) {
        sort(v.begin(), v.end());
        ll r = 0, p = 0;
        for (ll i = 0; i < (ll)v.size(); i++) { r += v[i] * i - p; p += v[i]; }
        return r;
    };
    return ad(x) + ad(y);
}

// Returns the sum of Chebyshev distances max(|dx|,|dy|) over all pairs. O(n log n)
ll chebyshevSum(vector<ll> x, vector<ll> y) {
    auto ad = [](vector<ll> v) {
        sort(v.begin(), v.end());
        ll r = 0, p = 0;
        for (ll i = 0; i < (ll)v.size(); i++) { r += v[i] * i - p; p += v[i]; }
        return r;
    };
    vector<ll> u, v;
    for (size_t i = 0; i < x.size(); i++) { u.push_back(x[i] + y[i]); v.push_back(x[i] - y[i]); }
    return (ad(u) + ad(v)) / 2;
}
