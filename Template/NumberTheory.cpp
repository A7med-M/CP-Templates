namespace NumHard {

ll mulmod(ll a, ll b, ll m) { return (ll)((__int128)a * b % m); }
ll pwmod(ll b, ll e, ll m) { ll r = 1; for (b %= m; e; e >>= 1, b = mulmod(b, b, m)) if (e & 1) r = mulmod(r, b, m); return r; }

/* =====================================================================
   floorSum (AtCoder-library style): sum_{i=0}^{n-1} floor((a*i + b) / m).
   THE classic.  O(log m)
   ===================================================================== */
ll floorSum(ll n, ll m, ll a, ll b) {
    ll ans = 0;
    while (true) {
        if (a >= m) { ans += n * (n - 1) / 2 * (a / m); a %= m; }
        if (b >= m) { ans += n * (b / m); b %= m; }
        ll y = a * n + b;
        if (y < m) break;
        n = y / m; b = y % m;
        swap(m, a);
    }
    return ans;
}

/* =====================================================================
   sumRemainders : sum_{i=1}^{n} (k mod i) = k*n - sum i*floor(k/i).
   harmonic grouping.  O(sqrt k)
   ===================================================================== */
ll sumRemainders(ll n, ll k) {
    ll r = k * n;
    ll up = min(n, k);
    for (ll l = 1, rr; l <= up; l = rr + 1) {
        rr = min(up, k / (k / l));
        r -= (k / l) * (rr - l + 1) * (l + rr) / 2;
    }
    return r;
}

/* =====================================================================
   sumTauUpToN / sumSigmaUpToN : prefix sums of divisor-count and
   divisor-sum.  grouping floor(n/d).  O(sqrt n)
   ===================================================================== */
ll sumTauUpToN(ll n) {
    ll r = 0;
    for (ll l = 1, rr; l <= n; l = rr + 1) { rr = n / (n / l); r += (n / l) * (rr - l + 1); }
    return r;
}
ll sumSigmaUpToN(ll n) {
    ll r = 0;
    for (ll l = 1, rr; l <= n; l = rr + 1) { rr = n / (n / l); r += (n / l) * (rr - l + 1) * (l + rr) / 2; }
    return r;
}

/* =====================================================================
   sumGcdWithN : sum_{i=1}^{n} gcd(i, n) = sum_{d|n} d * phi(n/d).      O(sqrt n)
   sumLcmWithN : sum_{i=1}^{n} lcm(i, n) = (n/2) * (1 + sum_{d|n} d*phi(d)). O(sqrt n)
   ===================================================================== */
ll phiOf(ll n) {
    ll r = n;
    for (ll p = 2; p * p <= n; p++) if (n % p == 0) { while (n % p == 0) n /= p; r -= r / p; }
    if (n > 1) r -= r / n;
    return r;
}
ll sumGcdWithN(ll n) {
    ll r = 0;
    for (ll d = 1; d * d <= n; d++) if (n % d == 0) {
        r += d * phiOf(n / d);
        if (d != n / d) r += (n / d) * phiOf(d);
    }
    return r;
}
ll sumLcmWithN(ll n) {
    ll s = 1;
    for (ll d = 1; d * d <= n; d++) if (n % d == 0) {
        s += d * phiOf(d);
        if (d != n / d) s += (n / d) * phiOf(n / d);
    }
    return n / 2 * s;
}

/* =====================================================================
   Summatory : M(n) = sum mu(i)  and  P(n) = sum phi(i)  for HUGE n.
   precompute sieve up to S = n^{2/3}, then memoized recursion with
   harmonic grouping.  ~O(n^{2/3})  — the legendary trick.
   ===================================================================== */
struct Summatory {
    ll S;
    vector<ll> muPre, phiPre;
    unordered_map<ll, ll> mMu, mPhi;
    Summatory(ll N) {
        S = (ll)pow((long double)N, 2.0L / 3) + 2;
        muPre.assign(S + 1, 0); phiPre.assign(S + 1, 0);
        vector<ll> mu(S + 1, 0), phi(S + 1, 0);
        vector<int> pr; vector<char> comp(S + 1, 0);
        mu[1] = phi[1] = 1;
        for (ll i = 2; i <= S; i++) {
            if (!comp[i]) { pr.push_back(i); mu[i] = -1; phi[i] = i - 1; }
            for (int p : pr) {
                if (p * i > S) break;
                comp[p * i] = 1;
                if (i % p == 0) { mu[p * i] = 0; phi[p * i] = phi[i] * p; break; }
                mu[p * i] = -mu[i]; phi[p * i] = phi[i] * (p - 1);
            }
        }
        for (ll i = 1; i <= S; i++) { muPre[i] = muPre[i - 1] + mu[i]; phiPre[i] = phiPre[i - 1] + phi[i]; }
    }
    ll M(ll n) {
        if (n <= S) return muPre[n];
        auto it = mMu.find(n); if (it != mMu.end()) return it->second;
        ll r = 1;
        for (ll l = 2, rr; l <= n; l = rr + 1) { rr = n / (n / l); r -= (rr - l + 1) * M(n / l); }
        return mMu[n] = r;
    }
    ll P(ll n) {
        if (n <= S) return phiPre[n];
        auto it = mPhi.find(n); if (it != mPhi.end()) return it->second;
        ll r = n * (n + 1) / 2;
        for (ll l = 2, rr; l <= n; l = rr + 1) { rr = n / (n / l); r -= (rr - l + 1) * P(n / l); }
        return mPhi[n] = r;
    }
};

/* =====================================================================
   sumGcdPairsUpToN : sum_{1<=i,j<=n} gcd(i,j) = sum_m phi(m) * floor(n/m)^2.
   countCoprimePairs : sum_m mu(m) * floor(n/m)^2.
   both via Summatory grouping.  ~O(n^{2/3})
   ===================================================================== */
ll sumGcdPairsUpToN(ll n) {
    Summatory st(n);
    ll r = 0;
    for (ll l = 1, rr; l <= n; l = rr + 1) {
        rr = n / (n / l);
        ll q = n / l;
        r += q * q * (st.P(rr) - st.P(l - 1));
    }
    return r;
}
ll countCoprimePairsUpToN(ll n) {
    Summatory st(n);
    ll r = 0;
    for (ll l = 1, rr; l <= n; l = rr + 1) {
        rr = n / (n / l);
        ll q = n / l;
        r += q * q * (st.M(rr) - st.M(l - 1));
    }
    return r;
}

/* =====================================================================
   Miller-Rabin + Pollard-Rho factorization.  ~O(n^{1/4})
   ===================================================================== */
bool isPrime(ll n) {
    if (n < 2) return false;
    for (ll p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) { if (n % p == 0) return n == p; }
    ll d = n - 1; int r = 0;
    while (d % 2 == 0) { d /= 2; r++; }
    for (ll a : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        ll x = pwmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool ok = false;
        for (int i = 0; i < r - 1; i++) { x = mulmod(x, x, n); if (x == n - 1) { ok = true; break; } }
        if (!ok) return false;
    }
    return true;
}
ll pollard(ll n) {
    if (n % 2 == 0) return 2;
    ll x = 2, y = 2, c = 1, d = 1;
    while (d == 1) {
        x = (mulmod(x, x, n) + c) % n;
        y = (mulmod(y, y, n) + c) % n;
        y = (mulmod(y, y, n) + c) % n;
        ll diff = x - y; if (diff < 0) diff = -diff;
        d = gcd(diff, n);
    }
    return d == n ? pollard(n) : d;
}
vector<ll> factorize(ll n) {
    vector<ll> fs;
    function<void(ll)> rec = [&](ll x) {
        if (x == 1) return;
        if (isPrime(x)) { fs.push_back(x); return; }
        ll d = pollard(x);
        rec(d); rec(x / d);
    };
    rec(n);
    sort(fs.begin(), fs.end());
    return fs;
}

/* =====================================================================
   discreteLog : smallest x >= 0 with a^x = b (mod m), gcd(a,m)=1.
   Baby-step giant-step.  O(sqrt m)
   ===================================================================== */
ll discreteLog(ll a, ll b, ll m) {
    a %= m; b %= m;
    ll n = (ll)sqrt((long double)m) + 1;
    unordered_map<ll, ll> tbl;
    ll aj = 1;
    for (ll j = 0; j < n; j++) { if (!tbl.count(mulmod(b, aj, m))) tbl[mulmod(b, aj, m)] = j; aj = mulmod(aj, a, m); }
    ll an = pwmod(a, n, m), ain = 1;
    for (ll i = 1; i <= n; i++) {
        ain = mulmod(ain, an, m);
        auto it = tbl.find(ain);
        if (it != tbl.end()) return i * n - it->second;
    }
    return -1;
}

/* =====================================================================
   sqrtMod : r with r^2 = n (mod p), p odd prime.  Tonelli-Shanks.
   O(log^2 p)
   ===================================================================== */
ll sqrtMod(ll n, ll p) {
    n %= p;
    if (n == 0) return 0;
    if (pwmod(n, (p - 1) / 2, p) != 1) return -1;
    if (p % 4 == 3) return pwmod(n, (p + 1) / 4, p);
    ll q = p - 1; ll s = 0;
    while (q % 2 == 0) { q /= 2; s++; }
    ll z = 2;
    while (pwmod(z, (p - 1) / 2, p) != p - 1) z++;
    ll m2 = s, c = pwmod(z, q, p), r = pwmod(n, (q + 1) / 2, p), t = pwmod(n, q, p);
    while (t != 1) {
        ll i = 0, tt = t;
        while (tt != 1) { tt = tt * tt % p; i++; }
        ll b = pwmod(c, 1LL << (m2 - i - 1), p);
        r = r * b % p; c = b * b % p; t = t * c % p; m2 = i;
    }
    return r;
}

/* =====================================================================
   pell : minimal x > 0 of x^2 - D y^2 = 1 (D not a perfect square).
   continued fractions.  O(sqrt D log)
   ===================================================================== */
pair<ll, ll> pell(ll D) {
    ll a0 = (ll)sqrt((long double)D), m = 0, d = 1, a = a0;
    ll pm1 = 1, p = a0, qm1 = 0, q = 1;
    while (p * p - D * q * q != 1) {
        m = d * a - m; d = (D - m * m) / d; a = (a0 + m) / d;
        ll pn = a * p + pm1, qn = a * q + qm1;
        pm1 = p; qm1 = q; p = pn; q = qn;
    }
    return {p, q};
}

/* =====================================================================
   fibMod : F(n) mod m via fast doubling.  O(log n)
   ===================================================================== */
pair<ll, ll> fibPair(ll n, ll m) {
    if (n == 0) return {0, 1};
    auto [a, b] = fibPair(n / 2, m);
    ll c = a * ((2 * b % m - a + m) % m) % m;
    ll d = (a * a % m + b * b % m) % m;
    return n & 1 ? pair<ll, ll>{d, (c + d) % m} : pair<ll, ll>{c, d};
}
ll fibMod(ll n, ll m) { return fibPair(n, m).first; }

/* =====================================================================
   nCrLucas : C(n, r) mod p for HUGE n, small prime p.  O(log_p n * p)
   ===================================================================== */
ll nCrLucas(ll n, ll r, ll p) {
    if (r < 0 || r > n) return 0;
    if (r == 0) return 1;
    vector<ll> f(p, 1);
    for (ll i = 1; i < p; i++) f[i] = f[i - 1] * i % p;
    function<ll(ll, ll)> small = [&](ll nn, ll rr) {
        if (rr < 0 || rr > nn) return 0LL;
        return f[nn] * pwmod(f[rr] * f[nn - rr] % p, p - 2, p) % p;
    };
    return nCrLucas(n / p, r / p, p) * small(n % p, r % p) % p;
}

/* =====================================================================
   partitions : p(0..n) mod MOD via pentagonal number theorem.  O(n sqrt n)
   ===================================================================== */
vector<ll> partitions(ll n, ll MOD) {
    vector<ll> dp(n + 1, 0); dp[0] = 1;
    for (ll i = 1; i <= n; i++) {
        ll v = 0;
        for (ll k = 1;; k++) {
            ll g1 = k * (3 * k - 1) / 2, g2 = k * (3 * k + 1) / 2;
            if (g1 > i) break;
            ll sgn = (k & 1) ? 1 : MOD - 1;
            v = (v + sgn * dp[i - g1]) % MOD;
            if (g2 <= i) v = (v + sgn * dp[i - g2]) % MOD;
        }
        dp[i] = v;
    }
    return dp;
}

/* =====================================================================
   crt (general moduli) : x = r1 (m1), x = r2 (m2).  returns {r, lcm}.
   O(log)
   ===================================================================== */
ll extgcd(ll a, ll b, ll& x, ll& y) {
    if (!b) { x = 1; y = 0; return a; }
    ll x1, y1; ll g = extgcd(b, a % b, x1, y1);
    x = y1; y = x1 - (a / b) * y1;
    return g;
}
pair<ll, ll> crt(ll r1, ll m1, ll r2, ll m2) {
    ll x, y; ll g = extgcd(m1, m2, x, y);
    if ((r2 - r1) % g) return {-1, -1};
    ll l = m1 / g * m2;
    ll k = (r2 - r1) / g % (m2 / g);
    ll r = (r1 + (k * x % (m2 / g) + m2 / g) % (m2 / g) * m1) % l;
    return {(r % l + l) % l, l};
}

/* =====================================================================
   orderMod : multiplicative order of a mod p (p prime).
   factorize p-1 then strip primes.  O(sqrt p + log)
   ===================================================================== */
ll orderMod(ll a, ll p) {
    ll ord = p - 1;
    for (ll q : factorize(ord)) {
        while (ord % q == 0 && pwmod(a, ord / q, p) == 1) ord /= q;
    }
    return ord;
}

/* =====================================================================
   dirichletInverse : g = f^{-1} under Dirichlet convolution, mod MOD.
   O(n log n)
   ===================================================================== */
vector<ll> dirichletInverse(vector<ll> f, ll MOD) {
    int n = f.size() - 1;
    vector<ll> g(n + 1, 0);
    g[1] = pwmod(f[1], MOD - 2, MOD);
    for (int i = 2; i <= n; i++) {
        ll s = 0;
        for (int d = 2; d <= i; d++) if (i % d == 0) s = (s + f[d] % MOD * g[i / d]) % MOD;
        g[i] = (MOD - s) % MOD * g[1] % MOD;
    }
    return g;
}

/* =====================================================================
   sumTwoSquaresCount : r2(n) = #ways n = x^2 + y^2 (ordered, signed).
   = 4 * (#divisors =1 mod4 - #divisors =3 mod4).  O(sqrt n)
   ===================================================================== */
ll sumTwoSquaresCount(ll n) {
    ll d1 = 0, d3 = 0;
    for (ll d = 1; d * d <= n; d++) if (n % d == 0) {
        for (ll t : {d, n / d}) { if (t % 4 == 1) d1++; else if (t % 4 == 3) d3++; }
        if (d * d == n) { if (d % 4 == 1) d1--; else if (d % 4 == 3) d3--; }  // counted twice
    }
    return 4 * (d1 - d3);
}

/* =====================================================================
   divisorsOfFactorialCount : #divisors of n! mod MOD (Legendre).      O(n log n / log log)
   ===================================================================== */
ll divisorsOfFactorialCount(ll n, ll MOD) {
    vector<char> comp(n + 1, 0);
    ll r = 1;
    for (ll p = 2; p <= n; p++) {
        if (comp[p]) continue;
        for (ll m = 2 * p; m <= n; m += p) comp[m] = 1;
        ll e = 0, q = p;
        while (q <= n) { e += n / q; q *= p; }
        r = r * (e + 1) % MOD;
    }
    return r;
}
}
