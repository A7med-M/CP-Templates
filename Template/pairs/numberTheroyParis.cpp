/* ============ NUMBER THEORY PAIRS (GOD MODE) ============ */

// Returns the sum of tau(gcd(a[i], a[j])) (number of divisors of the gcd).  O(M log M)
// identity: tau(g) = sum_{d | g} 1
ll tauGcdSum(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), c(M + 1, 0);
    for (ll x : a) f[x]++;
    for (int d = 1; d <= M; d++) for (int m = d; m <= M; m += d) c[d] += f[m];
    ll r = 0;
    for (int d = 1; d <= M; d++) r += c[d] * (c[d] - 1) / 2;
    return r;
}

// Returns the sum of sigma(gcd(a[i], a[j])) (sum of divisors of the gcd).  O(M log M)
// identity: sigma(g) = sum_{d | g} d
ll sigmaGcdSum(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), c(M + 1, 0);
    for (ll x : a) f[x]++;
    for (int d = 1; d <= M; d++) for (int m = d; m <= M; m += d) c[d] += f[m];
    ll r = 0;
    for (int d = 1; d <= M; d++) r += d * c[d] * (c[d] - 1) / 2;
    return r;
}

// Returns the sum of gcd(a[i], a[j])^k over all pairs. O(M log M)
ll gcdPowSum(const vector<ll>& a, int k) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), g(M + 1, 0);
    for (ll x : a) f[x]++;
    for (int m = M; m >= 1; m--) {          // g[m] = #pairs with gcd exactly m
        ll c = 0;
        for (int t = m; t <= M; t += m) c += f[t];
        g[m] = c * (c - 1) / 2;
        for (int t = 2 * m; t <= M; t += m) g[m] -= g[t];
    }
    ll r = 0;
    for (int m = 1; m <= M; m++) if (g[m]) {
        ll p = 1; for (int i = 0; i < k; i++) p *= m;
        r += p * g[m];
    }
    return r;
}

// Returns the sum of mu(gcd(a[i], a[j])) over all pairs. O(M log M)
// identity: mu(g) = sum_{d^2 | g} mu(d)
ll muGcdSum(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), mu(M + 1, 0);
    vector<int> pr; vector<char> comp(M + 1, 0); mu[1] = 1;
    for (int i = 2; i <= M; i++) {          // linear Mobius sieve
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
    for (int d = 1; 1LL * d * d <= M; d++) {
        if (!mu[d]) continue;
        ll c = 0;
        for (ll m = 1LL * d * d; m <= M; m += 1LL * d * d) c += f[m];
        r += mu[d] * c * (c - 1) / 2;
    }
    return r;
}

// Returns the sum of 2^{omega(gcd)} (square-free divisor count of the gcd).  O(M log M)
// identity: 2^{omega(g)} = sum_{d | g} mu^2(d)
ll sqfreeGcdSum(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), c(M + 1, 0), mu(M + 1, 0);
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
    for (int d = 1; d <= M; d++) for (int m = d; m <= M; m += d) c[d] += f[m];
    ll r = 0;
    for (int d = 1; d <= M; d++) if (mu[d]) r += c[d] * (c[d] - 1) / 2;   // mu[d] != 0  <=>  mu^2(d) = 1
    return r;
}

// Returns the number of pairs with gcd(a[i], a[j]) divisible by K.     O(M / K)
ll countGcdMultK(const vector<ll>& a, ll K) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0);
    for (ll x : a) f[x]++;
    ll c = 0;
    for (ll m = K; m <= M; m += K) c += f[m];
    return c * (c - 1) / 2;
}

// Returns the sum of lcm(a, b) / gcd(a, b) over all pairs. O(M log M)
// = sum_m h(m) * (S1^2 - S2) / 2,  where h(m) = sum_{d|m} mu(d) d^2  and  S1 = sum_{m | a} a/m
ll lcmOverGcdSum(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), mu(M + 1, 0), h(M + 1, 0);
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
    for (int d = 1; d <= M; d++) if (mu[d])
        for (int m = d; m <= M; m += d) h[m] += mu[d] * 1LL * d * d;
    for (ll x : a) f[x]++;
    ll r = 0;
    for (int m = 1; m <= M; m++) {
        if (!h[m]) continue;
        ll S1 = 0, S2 = 0;
        for (int t = m; t <= M; t += m) { ll q = t / m; S1 += f[t] * q; S2 += f[t] * q * q; }
        r += h[m] * (S1 * S1 - S2) / 2;
    }
    return r;
}

// Returns the sum of tau(a[i] * a[j]) (divisor count of the product) over all pairs.  O(M log M + n sqrt M)
// identity: tau(mn) = sum_{d|m, e|n, gcd(d,e)=1} 1   ->   ordered = sum_g mu(g) * c2[g]^2
ll tauProductSum(const vector<ll>& a) {
    int M = *max_element(a.begin(), a.end());
    vector<ll> f(M + 1, 0), c(M + 1, 0), c2(M + 1, 0), mu(M + 1, 0);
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
    for (int d = 1; d <= M; d++) for (int m = d; m <= M; m += d) c[d] += f[m];   // c[d] = #elements divisible by d
    for (int g = 1; g <= M; g++) for (int d = g; d <= M; d += g) c2[g] += c[d];  // c2[g] = sum of c over multiples of g
    ll ord = 0;
    for (int g = 1; g <= M; g++) if (mu[g]) ord += mu[g] * c2[g] * c2[g];
    ll diag = 0;
    for (ll x : a) {                       // tau(x^2) for the i == j terms
        ll t = 1, xx = x;
        for (ll p = 2; p * p <= xx; p++) {
            int e = 0; while (xx % p == 0) { xx /= p; e++; }
            t *= 2 * e + 1;
        }
        if (xx > 1) t *= 3;
        diag += t;
    }
    return (ord - diag) / 2;
}

/* ============ BITWISE PAIRS (GOD MODE) ============ */

// Returns the sum of popcount(a[i] ^ a[j]) over all pairs. O(n log C)
ll xorBitSum(const vector<ll>& a) {
    ll r = 0, n = a.size();
    for (int b = 0; b < 31; b++) {
        ll c1 = 0;
        for (ll x : a) c1 += (x >> b) & 1;
        r += c1 * (n - c1);
    }
    return r;
}

// Returns the sum of popcount(a[i] & a[j]) over all pairs. O(n log C)
ll andBitSum(const vector<ll>& a) {
    ll r = 0;
    for (int b = 0; b < 31; b++) {
        ll c1 = 0;
        for (ll x : a) c1 += (x >> b) & 1;
        r += c1 * (c1 - 1) / 2;
    }
    return r;
}

// Returns the sum of popcount(a[i] | a[j]) over all pairs. O(n log C)
ll orBitSum(const vector<ll>& a) {
    ll n = a.size(), r = 0;
    for (int b = 0; b < 31; b++) {
        ll c0 = 0;
        for (ll x : a) c0 += !((x >> b) & 1);
        r += n * (n - 1) / 2 - c0 * (c0 - 1) / 2;
    }
    return r;
}

// Returns the number of pairs with (a[i] & a[j]) == K. O(n + B 2^B)
// both values must contain K, and the remaining bits must AND to 0
ll countAndK(const vector<ll>& a, ll K) {
    vector<ll> b;
    for (ll x : a) if ((x & K) == K) b.push_back(x & ~K);
    return countAndZero(b);
}

// Returns the number of pairs with (a[i] | a[j]) == K  (K < 2^20). O(B 2^B)
// subset Mobius: inclusion-exclusion over the set of missing bits
ll countOrK(const vector<ll>& a, ll K) {
    const int B = 20, N = 1 << B;
    vector<ll> F(N, 0);
    for (ll x : a) if ((x | K) == K) F[x]++;
    for (int b = 0; b < B; b++) // SOS DP: F[mask] = #elements subset of mask
        for (int m = 0; m < N; m++)
            if (m >> b & 1) F[m] += F[m ^ (1 << b)];
    ll r = 0;
    for (int s = K; ; s = (s - 1) & K) { // s = the forbidden (missing) bit set
        ll c = F[K ^ s];
        r += (__builtin_popcount(s) & 1 ? -1 : 1) * c * (c - 1) / 2;
        if (!s) break;
    }
    return r;
}

// Returns the maximum (a[i] & a[j]) over all pairs. O(n log C)
// greedy: try to keep each bit from the top if at least 2 elements contain the candidate
ll maxAnd(const vector<ll>& a) {
    ll cand = 0;
    for (int b = 30; b >= 0; b--) {
        ll try_ = cand | (1LL << b);
        ll c = 0;
        for (ll x : a) if ((x & try_) == try_) c++;
        if (c >= 2) cand = try_;
    }
    return cand;
}

