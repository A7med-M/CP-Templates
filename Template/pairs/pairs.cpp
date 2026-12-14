// all over pairs (i < j) unless stated otherwise

/* ================= SUMS ================= */

// Returns the sum of (a[i] + a[j]) over all pairs. O(n)
ll add(const vector<ll>& a) {
  ll S = accumulate(a.begin(), a.end(), 0LL);
  return S * ((ll)a.size() - 1);
}

// Returns the sum of (a[i] * a[j]) over all pairs. O(n)
ll mul(const vector<ll>& a) {
  ll S = 0, S2 = 0;
  for (ll x : a) { S += x; S2 += x * x; }
  return (S * S - S2) / 2;
}

// Returns the sum of |a[i] - a[j]| over all pairs. O(n log n)
ll absDiff(vector<ll> a) {
  sort(a.begin(), a.end());
  ll ans = 0, pref = 0;
  for (ll i = 0; i < (ll)a.size(); i++) { ans += a[i] * i - pref; pref += a[i]; }
  return ans;
}

// Returns the sum of (a[i] - a[j]) over all pairs (signed). O(n)
ll sub(const vector<ll>& a) {
  ll n = a.size(), ans = 0;
  for (ll i = 0; i < n; i++) ans += a[i] * (n - 1 - 2 * i);
  return ans;
}

// Returns the sum of (a[i] - a[j])^2 over all pairs. O(n)
ll sqDiff(const vector<ll>& a) {
  ll S = 0, S2 = 0, n = a.size();
  for (ll x : a) { S += x; S2 += x * x; }
  return n * S2 - S * S;
}

// Returns the sum of max(a[i], a[j]) over all pairs. O(n log n)
ll mx(vector<ll> a) {
  sort(a.begin(), a.end());
  ll r = 0;
  for (ll i = 0; i < (ll)a.size(); i++) r += a[i] * i;
  return r;
}

// Returns the sum of min(a[i], a[j]) over all pairs.  O(n log n)
ll mn(vector<ll> a) {
  sort(a.begin(), a.end());
  ll n = a.size(), r = 0;
  for (ll i = 0; i < n; i++) r += a[i] * (n - 1 - i);
  return r;
}

// Returns the sum of (a[i] XOR a[j]) over all pairs.  O(n log C)
ll Xor(const vector<ll>& a) {
  ll r = 0, n = a.size();
  for (int b = 0; b < 31; b++) {
      ll c1 = 0;
      for (ll x : a) c1 += (x >> b) & 1;
      r += (1LL << b) * c1 * (n - c1);
  }
  return r;
}

// Returns the sum of (a[i] AND a[j]) over all pairs.  O(n log C)
ll And(const vector<ll>& a) {
  ll r = 0;
  for (int b = 0; b < 31; b++) {
      ll c1 = 0;
      for (ll x : a) c1 += (x >> b) & 1;
      r += (1LL << b) * c1 * (c1 - 1) / 2;
  }
  return r;
}

// Returns the sum of (a[i] OR a[j]) over all pairs. O(n log C)
ll Or(const vector<ll>& a) {
  ll n = a.size(), r = 0;
  for (int b = 0; b < 31; b++) {
      ll c0 = 0;
      for (ll x : a) c0 += !((x >> b) & 1);
      r += (1LL << b) * (n * (n - 1) / 2 - c0 * (c0 - 1) / 2);
  }
  return r;
}

// Returns the sum of gcd(a[i], a[j]) over all pairs. O(M log M), M = max value (~1e6 ok)
ll Gcd(const vector<ll>& a) {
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

// Returns the sum of lcm(a[i], a[j]) over all pairs.  O(M log^2 M), M ~ 2e5 ok
ll lcmSum(const vector<ll>& a) {
  int M = *max_element(a.begin(), a.end());
  vector<ll> cnt(M + 1, 0), mu(M + 1, 0);
  vector<int> pr; vector<char> comp(M + 1, 0); mu[1] = 1;
  for (int i = 2; i <= M; i++) {                      // linear Mobius sieve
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
  for (int g = 1; g <= M; g++)
      for (int d = 1; 1LL * d * g <= M; d++) {
          if (!mu[d]) continue;
          ll S1 = 0, S2 = 0;
          for (int m = d * g; m <= M; m += d * g) { ll x = m / g; S1 += x * cnt[m]; S2 += x * x * cnt[m]; }
          ans += mu[d] * g * ((S1 * S1 - S2) / 2);
      }
  return ans;
}

// Returns the sum of (a[i] % a[j]) over all ORDERED pairs (i, j).      O(M log M)
ll modSum(const vector<ll>& a) {
  int M = *max_element(a.begin(), a.end());
  ll n = a.size();
  vector<ll> c(M + 2, 0), cc(M + 2, 0), vs(M + 2, 0);
  for (ll x : a) c[x]++;
  for (int v = 1; v <= M; v++) { cc[v] = cc[v - 1] + c[v]; vs[v] = vs[v - 1] + c[v] * v; }
  ll S = vs[M], ans = 0;
  for (int b = 1; b <= M; b++) {
      if (!c[b]) continue;
      ll floors = 0;
      for (int q = 1; q * b <= M; q++) floors += n - cc[q * b - 1];
      ans += c[b] * (S - b * floors);
  }
  return ans;
}

/* ================= COUNTS ================= */

// Returns the number of pairs with a[i] == a[j]. O(n)
ll equalCount(const vector<ll>& a) {
  map<ll, ll> f;
  for (ll x : a) f[x]++;
  ll r = 0;
  for (auto& [v, c] : f) r += c * (c - 1) / 2;
  return r;
}

// Returns the number of pairs with gcd(a[i], a[j]) == 1.  O(M log M)
ll coprimeCount(const vector<ll>& a) {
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

// Returns the number of pairs with a[i] + a[j] == K. O(n)
ll countSumK(const vector<ll>& a, ll K) {
  unordered_map<ll, ll> f; ll r = 0;
  for (ll x : a) { r += f[K - x]; f[x]++; }
  return r;
}

// Returns the number of pairs with |a[i] - a[j]| == K  (K >= 0). O(n)
ll countDiffK(const vector<ll>& a, ll K) {
  unordered_map<ll, ll> f;
  for (ll x : a) f[x]++;
  ll r = 0;
  if (K == 0) for (auto& [v, c] : f) r += c * (c - 1) / 2;
  else for (auto& [v, c] : f) if (f.count(v + K)) r += c * f[v + K];
  return r;
}

// Returns the number of pairs with (a[i] XOR a[j]) == K. O(n)
ll countXorK(const vector<ll>& a, ll K) {
  unordered_map<ll, ll> f; ll r = 0;
  for (ll x : a) { r += f[x ^ K]; f[x]++; }
  return r;
}

// Returns the number of pairs with |a[i] - a[j]| <= K. O(n log n)
ll closeCount(vector<ll> a, ll K) {
  sort(a.begin(), a.end());
  ll r = 0; int j = 0, n = a.size();
  for (int i = 0; i < n; i++) {
      if (j < i) j = i;
      while (j + 1 < n && a[j + 1] - a[i] <= K) j++; 
      r += j - i;
  }
  return r;
}

// Returns the sum of (a[i] + a[j]) over pairs with a[i] + a[j] <= K.   O(n log n)
ll sumLeqK(vector<ll> a, ll K) {
  sort(a.begin(), a.end());
  int n = a.size();
  vector<ll> pre(n + 1, 0);
  for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
  ll r = 0; int p = n - 1;
  for (int i = 0; i < n; i++) {
      while (p > i && a[i] + a[p] > K) p--;
      if (p <= i) break;
      r += a[i] * (p - i) + (pre[p + 1] - pre[i + 1]);
  }
  return r;
}

// Returns the number of pairs (i < j) with a[i] > a[j] (inversions, original order kept). O(n log n)
ll inversions(vector<ll> a) {
  function<ll(int, int)> ms = [&](int l, int r) -> ll {
      if (r - l < 2) return 0;
      int m = (l + r) /2; ll inv = ms(l, m) + ms(m, r);
      vector<ll> t; t.reserve(r - l);
      int i = l, j = m;
      while (i < m && j < r) {
          if (a[i] <= a[j]) t.push_back(a[i++]);
          else { inv += m - i; t.push_back(a[j++]); }
      }
      while (i < m) t.push_back(a[i++]);
      while (j < r) t.push_back(a[j++]);
      copy(t.begin(), t.end(), a.begin() + l);
      return inv;
  };
  return ms(0, a.size());
}

// Returns the number of pairs i < j with a[i] < a[j].O(n log n)
ll increasingPairs(const vector<ll>& a) {
    ll n = a.size();
    return n * (n - 1) / 2 - inversions(a) - equalCount(a);
}

/* ================= EXTREMES ================= */

// Returns the maximum (a[i] XOR a[j]) over all pairs. O(n log C)
ll maxXor(const vector<ll>& a) {
  vector<array<int, 2>> tr(1, { {-1, -1} });
  auto insert = [&](ll x) {
      int u = 0;
      for (int b = 30; b >= 0; b--) {
          int d = (x >> b) & 1;
          if (tr[u][d] < 0) { tr[u][d] = tr.size(); tr.push_back({ {-1, -1} }); }
          u = tr[u][d];
      }
  };
  auto query = [&](ll x) {
      int u = 0; ll r = 0;
      for (int b = 30; b >= 0; b--) {
          int d = (x >> b) & 1;
          if (tr[u][1 - d] >= 0) { r = (r << 1) | 1; u = tr[u][1 - d]; }
          else { r <<= 1; u = tr[u][d]; }
      }
      return r;
  };
  ll best = 0;
  insert(a[0]);
  for (size_t i = 1; i < a.size(); i++) { best = max(best, query(a[i])); insert(a[i]); }
  return best;
}

// Returns the minimum (a[i] XOR a[j]) over all pairs. O(n log n)
ll minXor(vector<ll> a) {
  sort(a.begin(), a.end());
  ll r = LLONG_MAX;
  for (size_t i = 1; i < a.size(); i++) r = min(r, a[i] ^ a[i - 1]);
  return r;
}

// Returns the minimum |a[i] - a[j]| over all pairs. O(n log n)
ll minAbsDiff(vector<ll> a) {
  sort(a.begin(), a.end());
  ll r = LLONG_MAX;
  for (size_t i = 1; i < a.size(); i++) r = min(r, a[i] - a[i - 1]);
  return r;
}

// Returns the maximum |a[i] - a[j]| over all pairs (= max - min). O(n)
ll maxAbsDiff(const vector<ll>& a) {
  return *max_element(a.begin(), a.end()) - *min_element(a.begin(), a.end());
}
