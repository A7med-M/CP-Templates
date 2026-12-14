/* ================= SUMS ================= */

// Returns the sum of sums of all subarrays. O(n)
// a[i] belongs to (i+1) * (n-i) subarrays
ll sumOfSums(const vector<ll>& a) {
    ll n = a.size(), r = 0;
    for (ll i = 0; i < n; i++) r += a[i] * (i + 1) * (n - i);
    return r;
}

// Returns the sum of max over all subarrays. O(n) monotonic stacks
ll sumOfMax(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) {              // prev strictly greater
        while (st.size() && a[st.top()] <= a[i]) st.pop();
        L[i] = st.size() ? st.top() : -1;
        st.push(i);
    }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) {         // next greater-or-equal
        while (st.size() && a[st.top()] < a[i]) st.pop();
        R[i] = st.size() ? st.top() : n;
        st.push(i);
    }
    ll r = 0;
    for (int i = 0; i < n; i++) r += a[i] * (i - L[i]) * 1LL * (R[i] - i);
    return r;
}

// Returns the sum of min over all subarrays. O(n) monotonic stacks
ll sumOfMin(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) {              // prev strictly smaller
        while (st.size() && a[st.top()] >= a[i]) st.pop();
        L[i] = st.size() ? st.top() : -1;
        st.push(i);
    }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) {         // next smaller-or-equal
        while (st.size() && a[st.top()] > a[i]) st.pop();
        R[i] = st.size() ? st.top() : n;
        st.push(i);
    }
    ll r = 0;
    for (int i = 0; i < n; i++) r += a[i] * (i - L[i]) * 1LL * (R[i] - i);
    return r;
}

// Returns the sum of (subarray sum)^2 over all subarrays.O(n)
// = sum of (P_i - P_j)^2 over unordered prefix pairs
ll sumOfSumSq(const vector<ll>& a) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    return Pairs::sqDiff(pre);
}

// Returns the sum of XOR over all subarrays. O(n log C)
ll sumOfXor(const vector<ll>& a) {
    ll r = 0;
    for (int b = 0; b < 31; b++) {
        ll c0 = 1, c1 = 0, p = 0; // prefix parity counts (empty prefix = 0)
        for (ll x : a) {
            p ^= (x >> b) & 1;
            if (p) c1++; else c0++;
        }
        r += c0 * c1 * (1LL << b);
    }
    return r;
}

// Returns the sum of AND over all subarrays. O(n log C)
// distinct AND-values of subarrays ending at i are O(log C)
ll sumOfAnd(const vector<ll>& a) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = v & x;
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) r += v * c;
    }
    return r;
}

// Returns the sum of OR over all subarrays. O(n log C)
ll sumOfOr(const vector<ll>& a) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = v | x;
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) r += v * c;
    }
    return r;
}

// Returns the sum of GCD over all subarrays. O(n log M)
ll sumOfGcd(const vector<ll>& a) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = gcd(v, x);
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) r += v * c;
    }
    return r;
}

// Returns the sum of distinct-element counts over all subarrays. O(n)
// occurrence j (prev at p) is the representative in (j-p) * (n-j) subarrays
ll sumOfDistinct(const vector<ll>& a) {
    unordered_map<ll, ll> last;
    ll n = a.size(), r = 0;
    for (ll j = 0; j < n; j++) {
        ll p = last.count(a[j]) ? last[a[j]] : -1;
        r += a[j] * (j - p) * (n - j);
        last[a[j]] = j;
    }
    return r;
}

// Returns the sum of lengths of all subarrays = n(n+1)(n+2)/6. O(1)
ll sumOfLengths(ll n) { return n * (n + 1) * (n + 2) / 6; }

/* ================= COUNTS ================= */

// Returns the number of subarrays with sum == K.                       O(n)
ll countSumK(const vector<ll>& a, ll K) {
    unordered_map<ll, ll> f; f[0] = 1;
    ll p = 0, r = 0;
    for (ll x : a) { p += x; r += f[p - K]; f[p]++; }
    return r;
}

// Returns the number of subarrays with sum in [L, R].  O(n log n) Fenwick on prefixes
ll countSumInRange(const vector<ll>& a, ll L, ll R) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    vector<ll> comp;
    for (ll v : pre) { comp.push_back(v); comp.push_back(v - L); comp.push_back(v - R); }
    sort(comp.begin(), comp.end());
    comp.erase(unique(comp.begin(), comp.end()), comp.end());
    auto idx = [&](ll v) { return (int)(lower_bound(comp.begin(), comp.end(), v) - comp.begin()) + 1; };
    vector<ll> bit(comp.size() + 2, 0);
    auto add = [&](int i) { for (; i <= (int)comp.size(); i += i & -i) bit[i]++; };
    auto q = [&](int i) { ll c = 0; for (; i > 0; i -= i & -i) c += bit[i]; return c; };
    ll r = 0;
    add(idx(pre[0]));
    for (int j = 1; j <= n; j++) {
        r += q(idx(pre[j] - L)) - q(idx(pre[j] - R) - 1);   // pre[i] in [pre[j]-R, pre[j]-L]
        add(idx(pre[j]));
    }
    return r;
}

// Returns the number of subarrays with sum divisible by K. O(n + K)
ll countSumModK(const vector<ll>& a, ll K) {
    vector<ll> c(K, 0); c[0] = 1;
    ll p = 0, r = 0;
    for (ll x : a) { p = ((p + x) % K + K) % K; r += c[p]; c[p]++; }
    return r;
}

// Returns the number of subarrays with XOR == K. O(n)
ll countXorK(const vector<ll>& a, ll K) {
    unordered_map<ll, ll> f; f[0] = 1;
    ll p = 0, r = 0;
    for (ll x : a) { p ^= x; r += f[p ^ K]; f[p]++; }
    return r;
}

// Returns the number of subarrays with all-distinct elements. O(n) two pointers
ll countAllDistinct(const vector<ll>& a) {
    unordered_map<ll, int> last;
    ll r = 0; int i = 0, n = a.size();
    for (int j = 0; j < n; j++) {
        if (last.count(a[j])) i = max(i, last[a[j]] + 1);
        last[a[j]] = j;
        r += j - i + 1;
    }
    return r;
}

// Returns the number of subarrays with max <= K. O(n) runs
ll countMaxLeqK(const vector<ll>& a, ll K) {
    ll r = 0, len = 0;
    for (ll x : a) {
        if (x <= K) len++;
        else { r += len * (len + 1) / 2; len = 0; }
    }
    return r + len * (len + 1) / 2;
}

// Returns the number of subarrays with max - min <= K. O(n) two deques + two pointers
ll countMaxMinDiffLeqK(const vector<ll>& a, ll K) {
    int n = a.size(); deque<int> dqMx, dqMn;
    ll r = 0; int i = 0;
    for (int j = 0; j < n; j++) {
        while (dqMx.size() && a[dqMx.back()] <= a[j]) dqMx.pop_back();
        dqMx.push_back(j);
        while (dqMn.size() && a[dqMn.back()] >= a[j]) dqMn.pop_back();
        dqMn.push_back(j);
        while (a[dqMx.front()] - a[dqMn.front()] > K) {
            i++;
            if (dqMx.front() < i) dqMx.pop_front();
            if (dqMn.front() < i) dqMn.pop_front();
        }
        r += j - i + 1;
    }
    return r;
}

// Returns the number of subarrays with gcd == K. O(n log M)
ll countGcdK(const vector<ll>& a, ll K) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = gcd(v, x);
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) if (v == K) r += c;
    }
    return r;
}

// Returns the number of non-decreasing subarrays. O(n) runs
ll countNonDecreasing(const vector<ll>& a) {
    ll r = 0, len = 1;
    for (size_t i = 1; i < a.size(); i++) {
        if (a[i] >= a[i - 1]) len++;
        else { r += len * (len + 1) / 2; len = 1; }
    }
    return r + len * (len + 1) / 2;
}

// Returns the number of subarrays with all-equal elements. O(n) runs
ll countAllEqual(const vector<ll>& a) {
    ll r = 0, len = 1;
    for (size_t i = 1; i < a.size(); i++) {
        if (a[i] == a[i - 1]) len++;
        else { r += len * (len + 1) / 2; len = 1; }
    }
    return r + len * (len + 1) / 2;
}

ll increasingPairs(const vector<ll>& a) {
    ll n = a.size();
    return n * (n - 1) / 2 - inversions(a) - equalCount(a);
}
// Returns the number of subarrays with median >= K. O(n log n)
// sign transform: b = +1 if a[i] >= K else -1;  median >= K  <=>  subarray sum of b >= 1
// <=> prefix[i] < prefix[j], so it is "increasing pairs" on the prefix array
ll countMedianGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + (a[i] >= K ? 1 : -1);
    return increasingPairs(pre);
}

/* ================= EXTREMES ================= */

// Returns the maximum subarray sum (Kadane). O(n)
ll maxSubSum(const vector<ll>& a) {
    ll best = LLONG_MIN, cur = 0;
    for (ll x : a) { cur = max(x, cur + x); best = max(best, cur); }
    return best;
}

// Returns the maximum subarray XOR. O(n log C) trie on prefixes
ll maxSubXor(const vector<ll>& a) {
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
    insert(0);
    ll p = 0, best = 0;
    for (ll x : a) { p ^= x; best = max(best, query(p)); insert(p); }
    return best;
}

/* ============ SUBARRAYS: THE FORGOTTEN BATCH ============ */

// Returns the minimum subarray sum (Kadane for min). O(n)
ll minSubSum(const vector<ll>& a) {
    ll best = LLONG_MAX, cur = 0;
    for (ll x : a) { cur = min(x, cur + x); best = min(best, cur); }
    return best;
}

// Returns the maximum circular subarray sum. O(n)
// either normal Kadane, or the wrap-around part = total - minSubSum
ll maxSubSumCircular(const vector<ll>& a) {
    ll mx = maxSubSum(a), mn = minSubSum(a), tot = accumulate(a.begin(), a.end(), 0LL);
    if (mx < 0) return mx;                       // all negative: no wrap allowed
    return max(mx, tot - mn);
}

// Returns the maximum subarray product. O(n)
ll maxSubProduct(const vector<ll>& a) {
    ll best = LLONG_MIN, hi = 1, lo = 1;
    for (ll x : a) {
        ll h = max({x, hi * x, lo * x}), l = min({x, hi * x, lo * x});
        hi = h; lo = l;
        best = max(best, hi);
    }
    return best;
}

// Returns the max sum of two non-overlapping non-empty subarrays. O(n)
ll maxTwoSubarrays(const vector<ll>& a) {
    int n = a.size();
    vector<ll> L(n), R(n);
    ll best = LLONG_MIN, c = 0;
    for (int i = 0; i < n; i++) { c = max(a[i], c + a[i]); best = max(best, c); L[i] = best; }
    best = LLONG_MIN; c = 0;
    for (int i = n - 1; i >= 0; i--) { c = max(a[i], c + a[i]); best = max(best, c); R[i] = best; }
    ll r = LLONG_MIN;
    for (int i = 0; i + 1 < n; i++) r = max(r, L[i] + R[i + 1]);
    return r;
}

// Returns the maximum subarray sum with length <= K. O(n) deque on prefixes
ll maxSubSumLenLeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    deque<int> dq; dq.push_back(0);
    ll r = LLONG_MIN;
    for (int j = 1; j <= n; j++) {
        while (dq.size() && dq.front() < j - K) dq.pop_front();
        r = max(r, pre[j] - pre[dq.front()]);
        while (dq.size() && pre[dq.back()] >= pre[j]) dq.pop_back();
        dq.push_back(j);
    }
    return r;
}

// Returns the sum of sums of subarrays with length <= K. O(n) sliding prefix window
ll sumOfSumsLenLeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    ll winSum = 0, r = 0;
    deque<ll> win;
    for (int j = 1; j <= n; j++) {
        win.push_back(pre[j - 1]); winSum += pre[j - 1];
        if ((ll)win.size() > K) { winSum -= win.front(); win.pop_front(); }
        r += pre[j] * (ll)win.size() - winSum;
    }
    return r;
}

// Returns the number of subarrays with exactly K distinct values. O(n)
// atMost(K) - atMost(K-1)
ll countExactlyKDistinct(const vector<ll>& a, ll K) {
    auto atMost = [&](ll k) -> ll {
        if (k <= 0) return 0;
        unordered_map<ll, ll> f;
        ll r = 0; int i = 0, n = a.size();
        for (int j = 0; j < n; j++) {
            f[a[j]]++;
            while ((ll)f.size() > k) { if (--f[a[i]] == 0) f.erase(a[i]); i++; }
            r += j - i + 1;
        }
        return r;
    };
    return atMost(K) - atMost(K - 1);
}

// Returns the number of subarrays with min >= K. O(n) runs
ll countMinGeqK(const vector<ll>& a, ll K) {
    ll r = 0, len = 0;
    for (ll x : a) {
        if (x >= K) len++;
        else { r += len * (len + 1) / 2; len = 0; }
    }
    return r + len * (len + 1) / 2;
}

// Returns the sum over all subarrays of their inversion count. O(n log M)
// an inversion pair (i < j, a_i > a_j) lies in (i+1) * (n-j) subarrays
ll sumOfInversions(const vector<ll>& a) {
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    vector<ll> bit(vals.size() + 2, 0);
    auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
    auto add = [&](int i, ll w) { for (; i <= M; i += i & -i) bit[i] += w; };
    auto q = [&](int i) { ll s = 0; for (; i > 0; i -= i & -i) s += bit[i]; return s; };
    ll n = a.size(), totW = 0, r = 0;
    for (ll j = 0; j < n; j++) {
        r += (n - j) * (totW - q(idx(a[j])));    // weights (i+1) of strictly greater before j
        add(idx(a[j]), j + 1);
        totW += j + 1;
    }
    return r;
}

// Returns the K-th (1-based) smallest subarray sum (positive values).  O(n log n log range)
ll kthSubarraySum(vector<ll> a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    auto cntLeq = [&](ll X) {
        ll c = 0; int i = 0;
        for (int j = 1; j <= n; j++) {
            while (pre[j] - pre[i] > X) i++;
            c += j - i;
        }
        return c;
    };
    ll lo = *min_element(a.begin(), a.end()), hi = pre[n];
    while (lo < hi) { ll mid = (lo + hi) / 2; if (cntLeq(mid) >= K) hi = mid; else lo = mid + 1; }
    return lo;
}

// Returns the number of subarrays with AND == K. O(n log C)
ll countAndKSub(const vector<ll>& a, ll K) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = v & x;
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) if (v == K) r += c;
    }
    return r;
}

// Returns the number of subarrays with OR == K. O(n log C)
ll countOrKSub(const vector<ll>& a, ll K) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = v | x;
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) if (v == K) r += c;
    }
    return r;
}

// Returns the maximum subarray AND (= the max element, AND only shrinks). O(n)
ll maxSubAnd(const vector<ll>& a) { return *max_element(a.begin(), a.end()); }

// Returns the minimum subarray OR (= the min element, OR only grows).  O(n)
ll minSubOr(const vector<ll>& a) { return *min_element(a.begin(), a.end()); }

// Returns the sum of (max - min) over all subarrays.                   O(n)
ll sumOfRange(const vector<ll>& a) { return sumOfMax(a) - sumOfMin(a); }

// Returns the number of subarrays with sum > 0. O(n log n)
// = #prefix pairs with pre[i] < pre[j];  (sum < 0 is inversions(pre))
ll countSumPositive(const vector<ll>& a) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    return increasingPairs(pre);
}

/* ============ COMPOSITE AGGREGATIONS ============ */

// Returns the XOR of all subarray XORs. O(n)
// XOR distributes over XOR: a[i] appears (i+1)*(n-i) times, keep the odd counts
ll xorOfSubXors(const vector<ll>& a) {
    ll n = a.size(), r = 0;
    for (ll i = 0; i < n; i++)
        if (((i + 1) * (n - i)) & 1) r ^= a[i];
    return r;
}

// Returns the XOR of all subarray maxes. O(n)
ll xorOfSubMaxs(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] <= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] < a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) if (((i - L[i]) * 1LL * (R[i] - i)) & 1) r ^= a[i];
    return r;
}

// Returns the XOR of all subarray mins. O(n)
ll xorOfSubMins(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] >= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] > a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) if (((i - L[i]) * 1LL * (R[i] - i)) & 1) r ^= a[i];
    return r;
}

// Returns the XOR of all subarray ANDs. O(n log C)
ll xorOfSubAnds(const vector<ll>& a) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = v & x;
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) if (c & 1) r ^= v;   // v repeated c times = v if c odd
    }
    return r;
}

// Returns the XOR of all subarray ORs. O(n log C)
ll xorOfSubOrs(const vector<ll>& a) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = v | x;
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) if (c & 1) r ^= v;
    }
    return r;
}

// Returns the XOR of all subarray GCDs. O(n log M)
ll xorOfSubGcds(const vector<ll>& a) {
    vector<pair<ll, ll>> cur; ll r = 0;
    for (ll x : a) {
        vector<pair<ll, ll>> nxt = { {x, 1} };
        for (auto& [v, c] : cur) {
            ll nv = gcd(v, x);
            if (nxt.back().first == nv) nxt.back().second += c;
            else nxt.push_back({nv, c});
        }
        cur = move(nxt);
        for (auto& [v, c] : cur) if (c & 1) r ^= v;
    }
    return r;
}

// helper: cnt[b] = how many subarray sums have bit b set.
// bit b of (P_j - P_i) depends only on residues mod 2^{b+1}:
// set  <=>  x <= y - 2^b   or   y < x <= y + 2^b   (x = P_i mod M)
static vector<ll> subSumBitCounts(const vector<ll>& a) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    int B = 0;
    while ((1LL << (B + 1)) <= pre[n]) B++;
    vector<ll> cnt(B + 1, 0);
    for (int b = 0; b <= B; b++) {
        ll M = 1LL << (b + 1), H = 1LL << b;
        ordered_multiset tr;
        tr.insert(pre[0] & (M - 1));
        for (int j = 1; j <= n; j++) {
            ll y = pre[j] & (M - 1);
            ll c1 = (y >= H) ? (ll)tr.order_of_key(y - H + 1) : 0;
            ll c2 = (ll)tr.order_of_key(min(M, y + H + 1)) - (ll)tr.order_of_key(y + 1);
            cnt[b] += c1 + c2;
            tr.insert(y);
        }
    }
    return cnt;
}

// Returns the XOR of all subarray sums. O(n log n log S)
ll xorOfSubSums(const vector<ll>& a) {
    auto cnt = subSumBitCounts(a);
    ll r = 0;
    for (int b = 0; b < (int)cnt.size(); b++) if (cnt[b] & 1) r |= 1LL << b;
    return r;
}

// Returns the AND of all subarray sums. O(n log n log S)
ll andOfSubSums(const vector<ll>& a) {
    auto cnt = subSumBitCounts(a);
    ll total = 1LL * a.size() * (a.size() + 1) / 2, r = 0;
    for (int b = 0; b < (int)cnt.size(); b++) if (cnt[b] == total) r |= 1LL << b;
    return r;
}

// Returns the OR of all subarray sums. O(n log n log S)
ll orOfSubSums(const vector<ll>& a) {
    auto cnt = subSumBitCounts(a);
    ll r = 0;
    for (int b = 0; b < (int)cnt.size(); b++) if (cnt[b] > 0) r |= 1LL << b;
    return r;
}

/* ============ SUBARRAYS: BOSS LEVEL ============ */

// Returns the sum over subarrays of (distinct count)^2. O(n log n)
// segtree over left endpoints: d[l] = distinct in (l..j); range +1; keep sum & sumSq
ll sumOfDistinctSq(const vector<ll>& a) {
    int n = a.size();
    vector<ll> sum(4 * n + 4, 0), sq(4 * n + 4, 0), laz(4 * n + 4, 0);
    auto apply = [&](int nd, int s, int e, ll v) {
        sq[nd] += 2 * v * sum[nd] + (e - s + 1) * v * v;
        sum[nd] += (e - s + 1) * v;
        laz[nd] += v;
    };
    function<void(int, int, int)> push = [&](int nd, int s, int e) {
        if (laz[nd]) {
            int m = (s + e) / 2;
            apply(2 * nd, s, m, laz[nd]);
            apply(2 * nd + 1, m + 1, e, laz[nd]);
            laz[nd] = 0;
        }
    };
    function<void(int, int, int, int, int)> upd = [&](int nd, int s, int e, int l, int r) {
        if (r < s || e < l) return;
        if (l <= s && e <= r) { apply(nd, s, e, 1); return; }
        push(nd, s, e);
        int m = (s + e) / 2;
        upd(2 * nd, s, m, l, r);
        upd(2 * nd + 1, m + 1, e, l, r);
        sum[nd] = sum[2 * nd] + sum[2 * nd + 1];
        sq[nd] = sq[2 * nd] + sq[2 * nd + 1];
    };
    ll r = 0;
    unordered_map<ll, int> last;
    for (int j = 0; j < n; j++) {
        int p = last.count(a[j]) ? last[a[j]] : -1;
        upd(1, 0, n - 1, p + 1, j);          // lefts in (p, j] meet this value anew
        last[a[j]] = j;
        r += sq[1];
    }
    return r;
}

// Returns the number of subarrays with exactly K inversions. O(n log n)
// atMost(K) - atMost(K-1), window inversions maintained by Fenwick
ll countExactlyKInversions(const vector<ll>& a, ll K) {
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int M = vals.size();
    auto atMost = [&](ll k) -> ll {
        if (k < 0) return 0;
        vector<ll> bit(M + 2, 0);
        auto idx = [&](ll v) { return (int)(lower_bound(vals.begin(), vals.end(), v) - vals.begin()) + 1; };
        auto add = [&](int i, ll d) { for (; i <= M; i += i & -i) bit[i] += d; };
        auto q = [&](int i) { ll c = 0; for (; i > 0; i -= i & -i) c += bit[i]; return c; };
        ll inv = 0, r = 0; int i = 0, n = a.size();
        for (int j = 0; j < n; j++) {
            inv += q(M) - q(idx(a[j]));       // new inversions created by a[j]
            add(idx(a[j]), 1);
            while (inv > k) {
                add(idx(a[i]), -1);
                inv -= q(idx(a[i]) - 1);      // inversions a[i] participated in
                i++;
            }
            r += j - i + 1;
        }
        return r;
    };
    return atMost(K) - atMost(K - 1);
}

// Returns the sum over subarrays of min * (subarray sum). O(n)
// "total strength of wizards": stack + prefix-of-prefix (PP)
ll sumOfMinTimesSum(const vector<ll>& a) {
    int n = a.size();
    vector<ll> P(n + 1, 0), PP(n + 2, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    for (int t = 0; t <= n; t++) PP[t + 1] = PP[t] + P[t];
    auto sumP = [&](int l, int r) { return PP[r + 1] - PP[l]; };   // sum of P[l..r]
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] >= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] > a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll leftLen = i - L[i], rightLen = R[i] - i;
        ll right = sumP(i + 1, R[i]);        // sum of P[r+1] over r in [i, R-1]
        ll left = sumP(L[i] + 1, i);         // sum of P[l]   over l in (L, i]
        r += a[i] * (leftLen * right - rightLen * left);
    }
    return r;
}

// Returns the sum over subarrays of max * (subarray sum). O(n)  (mirror of above)
ll sumOfMaxTimesSum(const vector<ll>& a) {
    int n = a.size();
    vector<ll> P(n + 1, 0), PP(n + 2, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    for (int t = 0; t <= n; t++) PP[t + 1] = PP[t] + P[t];
    auto sumP = [&](int l, int r) { return PP[r + 1] - PP[l]; };
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] <= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] < a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll leftLen = i - L[i], rightLen = R[i] - i;
        ll right = sumP(i + 1, R[i]);
        ll left = sumP(L[i] + 1, i);
        r += a[i] * (leftLen * right - rightLen * left);
    }
    return r;
}

// Returns the maximum subarray sum allowing at most one deletion. O(n)
ll maxSubSumOneDeletion(const vector<ll>& a) {
    const ll NINF = -4e18;
    ll best = NINF, d0 = NINF, d1 = NINF;
    for (ll x : a) {
        ll nd1 = max(d1 + x, d0);// extend deleted-run, or delete x now
        ll nd0 = max(x, d0 + x);
        if (d1 == NINF && d0 == NINF) nd1 = NINF;
        d0 = nd0; d1 = nd1;
        best = max({best, d0, d1});
    }
    return best;
}

// Returns the sum over subarrays of floor(subarray sum / m). O(n log n)  (non-negative a)
// floor((Pj-Pi)/m) = floor(Pj/m) - floor(Pi/m) - [r_i > r_j]   (borrow identity)
ll sumOfFloorSubSumByM(const vector<ll>& a, ll m) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    vector<ll> rs(n + 1);
    for (int i = 0; i <= n; i++) rs[i] = pre[i] % m;
    vector<ll> comp = rs;
    sort(comp.begin(), comp.end());
    comp.erase(unique(comp.begin(), comp.end()), comp.end());
    auto idx = [&](ll v) { return (int)(lower_bound(comp.begin(), comp.end(), v) - comp.begin()) + 1; };
    vector<ll> bit(comp.size() + 2, 0);
    auto add = [&](int i) { for (; i <= (int)comp.size(); i += i & -i) bit[i]++; };
    auto q = [&](int i) { ll c = 0; for (; i > 0; i -= i & -i) c += bit[i]; return c; };
    ll runSumF = 0, tot = 0, borrow = 0, part1 = 0;
    for (int j = 0; j <= n; j++) {
        ll fj = pre[j] / m;
        part1 += j * fj - runSumF;
        runSumF += fj;
        borrow += tot - q(idx(rs[j]));// previous residues strictly greater
        add(idx(rs[j])); tot++;
    }
    return part1 - borrow;
}

// Returns the number of subarrays with sum a perfect square. O(n sqrt S)
ll countSumSquareSub(const vector<ll>& a) {
    unordered_map<ll, ll> f; f[0] = 1;
    ll p = 0, minPre = 0, r = 0;
    for (ll x : a) {
        p += x;
        for (ll s = 0; s * s <= p - minPre; s++) r += f[p - s * s];
        f[p]++;
        minPre = min(minPre, p);
    }
    return r;
}

// Returns the number of subarrays with XOR > K. O(n log C) online trie
ll countXorGreaterKSub(const vector<ll>& a, ll K) {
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
    auto lessThan = [&](ll x, ll X) { // #stored y with x^y < X
        int u = 0; ll r = 0;
        for (int b = 30; b >= 0; b--) {
            if (u < 0) break;
            int xb = (x >> b) & 1, kb = (X >> b) & 1;
            if (kb) {
                if (tr[u][xb] >= 0) r += cnt[tr[u][xb]];
                u = tr[u][1 - xb];
            } else u = tr[u][xb];
        }
        return r;
    };
    insert(0);
    ll p = 0, r = 0, ins = 1;
    for (ll x : a) {
        p ^= x;
        r += ins - lessThan(p, K + 1); // greater = total - (<= K)
        insert(p); ins++;
    }
    return r;
}

// Returns the max subarray sum with length >= K. O(n)
ll maxSubSumLenGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    ll mn = pre[0], r = LLONG_MIN;
    for (int j = K; j <= n; j++) {
        mn = min(mn, pre[j - K]);
        r = max(r, pre[j] - mn);
    }
    return r;
}

// Returns the min subarray sum with length >= K. O(n)
ll minSubSumLenGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i];
    ll mx = pre[0], r = LLONG_MAX;
    for (int j = K; j <= n; j++) {
        mx = max(mx, pre[j - K]);
        r = min(r, pre[j] - mx);
    }
    return r;
}

// Returns the sum of max over subarrays with length <= K. O(n)
// contribution of a[i] as max: lefts l in [A..i], rights capped by K
ll sumOfMaxLenLeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] <= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] < a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll A = max(L[i] + 1, i - K + 1), B = i;
        if (A > B) continue;
        ll Rmax = R[i] - 1, c = Rmax - K + 1;
        ll e1 = min(B, c);
        if (e1 >= A) {   // term = l + K - i
            ll cnt = e1 - A + 1;
            ll sumL = (A + e1) * cnt / 2;
            r += a[i] * (sumL + (K - i) * cnt);
        }
        ll s2 = max(A, c + 1);
        if (B >= s2) r += a[i] * (Rmax - i + 1) * (B - s2 + 1);
    }
    return r;
}

// Returns the K-th (1-based) LARGEST subarray sum (positive values).O(n log n log range)
ll kthLargestSubarraySum(vector<ll> a, ll K) {
    ll total = 1LL * a.size() * (a.size() + 1) / 2;
    return kthSubarraySum(a, total - K + 1);
}

/* ============ SUBARRAYS: THE LAST DRAWER ============ */

// Returns the sum of sums of subarrays with all-distinct elements. O(n)
// lefts l in [i..j]: sum(l..j) = P[j+1] - P[l]; maintain Q = sum of P[l] over lefts
ll sumOfSumsAllDistinct(const vector<ll>& a) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    unordered_map<ll, int> last;
    ll Q = 0, r = 0; int i = 0;
    for (int j = 0; j < n; j++) {
        int need = last.count(a[j]) ? last[a[j]] + 1 : i;
        while (i < need) { Q -= P[i]; i++; }
        last[a[j]] = j;
        Q += P[j];
        r += (j - i + 1) * P[j + 1] - Q;
    }
    return r;
}

// Returns the sum of sums of subarrays with max - min <= K. O(n) deques + running Q
ll sumOfSumsMaxMinDiffLeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    deque<int> dqMx, dqMn;
    ll Q = 0, r = 0; int i = 0;
    for (int j = 0; j < n; j++) {
        while (dqMx.size() && a[dqMx.back()] <= a[j]) dqMx.pop_back();
        dqMx.push_back(j);
        while (dqMn.size() && a[dqMn.back()] >= a[j]) dqMn.pop_back();
        dqMn.push_back(j);
        while (a[dqMx.front()] - a[dqMn.front()] > K) {
            Q -= P[i]; i++;
            if (dqMx.front() < i) dqMx.pop_front();
            if (dqMn.front() < i) dqMn.pop_front();
        }
        Q += P[j];
        r += (j - i + 1) * P[j + 1] - Q;
    }
    return r;
}

// Returns the sum of min over subarrays with length <= K. O(n) contribution formula
ll sumOfMinLenLeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] >= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] > a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll A = max(L[i] + 1LL, i - K + 1), B = i;
        if (A > B) continue;
        ll Rmax = R[i] - 1, c = Rmax - K + 1;
        ll e1 = min(B, c);
        if (e1 >= A) { ll cnt = e1 - A + 1, sumL = (A + e1) * cnt / 2; r += a[i] * (sumL + (K - i) * cnt); }
        ll s2 = max(A, c + 1);
        if (B >= s2) r += a[i] * (Rmax - i + 1) * (B - s2 + 1);
    }
    return r;
}

// Returns the sum of min over subarrays with length >= K. O(n) contribution formula
ll sumOfMinLenGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] >= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] > a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll A = L[i] + 1, B = i, c = i - K + 1;
        ll e1 = min(B, c);
        if (e1 >= A) r += a[i] * (R[i] - i) * (e1 - A + 1);
        ll s2 = max(A, c + 1), e2 = min(B, R[i] - K);
        if (e2 >= s2) { ll cnt = e2 - s2 + 1; ll sumL = (s2 + e2) * cnt / 2; r += a[i] * ((R[i] - K + 1) * cnt - sumL); }
    }
    return r;
}

// Returns the sum over subarrays of distinct * (subarray sum). O(n log n)
// segtree keeps sumD and sumD*W (W[l] = P[l], static); range +1 updates
ll sumOfDistinctTimesSum(const vector<ll>& a) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    vector<ll> sD(4 * n + 4, 0), sDW(4 * n + 4, 0), sW(4 * n + 4, 0), laz(4 * n + 4, 0);
    function<void(int, int, int)> build = [&](int nd, int s, int e) {
        if (s == e) { sW[nd] = P[s]; return; }
        int m = (s + e) / 2; build(2 * nd, s, m); build(2 * nd + 1, m + 1, e);
        sW[nd] = sW[2 * nd] + sW[2 * nd + 1];
    };
    build(1, 0, n - 1);
    auto apply = [&](int nd, int s, int e, ll v) { sDW[nd] += v * sW[nd]; sD[nd] += v * (e - s + 1); laz[nd] += v; };
    function<void(int, int, int)> push = [&](int nd, int s, int e) {
        if (laz[nd]) { int m = (s + e) / 2; apply(2 * nd, s, m, laz[nd]); apply(2 * nd + 1, m + 1, e, laz[nd]); laz[nd] = 0; }
    };
    function<void(int, int, int, int, int)> upd = [&](int nd, int s, int e, int l, int rr) {
        if (rr < s || e < l) return;
        if (l <= s && e <= rr) { apply(nd, s, e, 1); return; }
        push(nd, s, e); int m = (s + e) / 2;
        upd(2 * nd, s, m, l, rr); upd(2 * nd + 1, m + 1, e, l, rr);
        sD[nd] = sD[2 * nd] + sD[2 * nd + 1]; sDW[nd] = sDW[2 * nd] + sDW[2 * nd + 1];
    };
    ll r = 0;
    unordered_map<ll, int> last;
    for (int j = 0; j < n; j++) {
        int p = last.count(a[j]) ? last[a[j]] : -1;
        upd(1, 0, n - 1, p + 1, j);
        last[a[j]] = j;
        r += P[j + 1] * sD[1] - sDW[1];
    }
    return r;
}

// Returns the sum of (subarray sum)^3 over all subarrays. O(n)
ll sumOfSumCube(const vector<ll>& a) {
    ll r = 0, r1 = 0, r2 = 0, r3 = 0, cnt = 0, p = 0;
    r1 = 0; // running sums over previous prefixes (include P=0 first)
    cnt = 1; // P0 = 0
    for (ll x : a) {
        p += x;
        r += cnt * p * p * p - 3 * p * p * r1 + 3 * p * r2 - r3;
        r1 += p; r2 += p * p; r3 += p * p * p; cnt++;
    }
    return r;
}

// Returns the number of subarrays with product <= K (values >= 1). O(n)
ll countProdLeqK(const vector<ll>& a, ll K) {
    ll prod = 1, r = 0; int i = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        prod *= a[j];
        while (prod > K) { prod /= a[i]; i++; }
        r += j - i + 1;
    }
    return r;
}

// Returns the number of subarrays where no value appears 3+ times. O(n)
ll countNoTriple(const vector<ll>& a) {
    unordered_map<ll, ll> f;
    ll r = 0, bad = 0; int i = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        if (++f[a[j]] == 3) bad++;
        while (bad) { if (--f[a[i]] == 2) bad--; i++; }
        r += j - i + 1;
    }
    return r;
}

// Returns the number of subarrays with average >= K. O(n log n)
// b = a - K;  avg >= K  <=>  sum(b) >= 0  <=>  pre[i] <= pre[j]
ll countAvgGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + a[i] - K;
    ll total = 1LL * (n + 1) * (n + 2) / 2;
    return total - Pairs::inversions(pre);      // total - #(pre[i] > pre[j])
}

// Returns the K-th (1-based) smallest subarray XOR. O((n log C) log C)
ll kthSubarrayXor(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] ^ a[i];
    ll lo = 0, hi = 1LL << 31;
    while (lo < hi) { ll mid = (lo + hi) / 2; if (Pairs::countXorLessK(pre, mid + 1) >= K) hi = mid; else lo = mid + 1; }
    return lo;
}

// Returns the minimum subarray XOR. O(n log n)
ll minSubXor(const vector<ll>& a) {
    int n = a.size();
    vector<ll> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] ^ a[i];
    sort(pre.begin(), pre.end());
    ll r = LLONG_MAX;
    for (int i = 1; i <= n; i++) r = min(r, pre[i] ^ pre[i - 1]);
    return r;
}

// Returns the max subarray sum after reversing at most one subarray.O(n)
// gain = best subarray of diffs d[i] = a[i+1] - a[i]
ll maxSubAfterOneReverse(const vector<ll>& a) {
    ll base = maxSubSum(a), gain = 0, cur = 0;
    for (size_t i = 1; i < a.size(); i++) { cur = max(a[i] - a[i - 1], cur + a[i] - a[i - 1]); gain = max(gain, cur); }
    return base + gain;
}

// Returns the sum of sums of subarrays with gcd == K. O(n log M)
ll sumOfSumsGcdK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    vector<array<ll, 3>> cur;                    // {gcd, cnt, sum of P[l-1]}
    ll r = 0;
    for (int j = 1; j <= n; j++) {
        vector<array<ll, 3>> nxt = { {a[j], 1, P[j - 1]} };
        for (auto& [g, c, sp] : cur) {
            ll ng = gcd(g, a[j]);
            if (nxt.back()[0] == ng) { nxt.back()[1] += c; nxt.back()[2] += sp; }
            else nxt.push_back({ng, c, sp});
        }
        cur = move(nxt);
        for (auto& [g, c, sp] : cur) if (g == K) r += c * P[j] - sp;
    }
    return r;
}

// Returns the sum of sums of subarrays with AND == K. O(n log C)
ll sumOfSumsAndK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    vector<array<ll, 3>> cur;
    ll r = 0;
    for (int j = 1; j <= n; j++) {
        vector<array<ll, 3>> nxt = { {a[j], 1, P[j - 1]} };
        for (auto& [v, c, sp] : cur) {
            ll nv = v & a[j];
            if (nxt.back()[0] == nv) { nxt.back()[1] += c; nxt.back()[2] += sp; }
            else nxt.push_back({nv, c, sp});
        }
        cur = move(nxt);
        for (auto& [v, c, sp] : cur) if (v == K) r += c * P[j] - sp;
    }
    return r;
}

// Returns the number of subarrays with odd XOR. O(n)
ll countXorOdd(const vector<ll>& a) {
    ll c0 = 1, c1 = 0, p = 0;
    for (ll x : a) { p ^= x & 1; if (p) c1++; else c0++; }
    return c0 * c1;
}

// Returns the max subarray sum with length exactly K. O(n)
ll maxSubSumLenEqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    ll r = LLONG_MIN, mn = LLONG_MAX;
    for (int j = K; j <= n; j++) { mn = min(mn, P[j - K]); r = max(r, P[j] - mn); }
    return r;
}

// Returns the number of subarrays with median == K. O(n log n)
ll countMedianEqK(const vector<ll>& a, ll K) {
    return countMedianGeqK(a, K) - countMedianGeqK(a, K + 1);
}

/* ============ SUBARRAYS: THE BASEMENT ============ */

// Returns the number of subarrays with max == K.  O(n)
ll countMaxEqK(const vector<ll>& a, ll K) { return countMaxLeqK(a, K) - countMaxLeqK(a, K - 1); }

// Returns the number of subarrays with min == K. O(n)
ll countMinEqK(const vector<ll>& a, ll K) { return countMinGeqK(a, K) - countMinGeqK(a, K + 1); }

// Returns the number of subarrays with max - min == K. O(n)
ll countMaxMinDiffEqK(const vector<ll>& a, ll K) { return countMaxMinDiffLeqK(a, K) - (K ? countMaxMinDiffLeqK(a, K - 1) : 0); }

// Returns the number of subarrays with median in [L, R]. O(n log n)
ll countMedianInRange(const vector<ll>& a, ll L, ll R) { return countMedianGeqK(a, L) - countMedianGeqK(a, R + 1); }

// Returns the sum of max over subarrays with length == K. O(n)
ll sumOfMaxLenEqK(const vector<ll>& a, ll K) { return sumOfMaxLenLeqK(a, K) - (K > 1 ? sumOfMaxLenLeqK(a, K - 1) : 0); }

// Returns the sum of (max - min) over subarrays with length <= K. O(n)
ll sumOfRangeLenLeqK(const vector<ll>& a, ll K) { return sumOfMaxLenLeqK(a, K) - sumOfMinLenLeqK(a, K); }

// Returns the sum over subarrays of max * length. O(n) closed forms
ll sumOfMaxTimesLen(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] <= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] < a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll Lc = i - L[i], Rc = R[i] - i;
        ll Sl = (L[i] + 1 + i) * Lc / 2;          // sum of lefts  l in (L, i]
        ll Sr = (i + 1 + R[i]) * Rc / 2;          // sum of (r+1)  r in [i, R)
        r += a[i] * (Lc * Sr - Rc * Sl);
    }
    return r;
}

// Returns the sum of sums of subarrays with length >= K. O(n)
ll sumOfSumsLenGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    ll Q = 0, r = 0; int added = 0;                // Q = sum of P[l] for lefts l in [0 .. j-K]
    for (int j = 0; j < n; j++) {
        while (added <= j - K) { Q += P[added]; added++; }           // left l=added uses P[l]
        ll cnt = j - K + 1;                        // lefts 0..j-K
        if (cnt > 0) r += cnt * P[j + 1] - Q;
    }
    return r;
}

// Returns the sum of sums of subarrays with length == K. O(n)
ll sumOfSumsLenEqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    ll r = 0;
    for (int j = K; j <= n; j++) r += P[j] - P[j - K];
    return r;
}

// Returns the max subarray sum with length in [L, R]. O(n) deque on prefixes
ll maxSubSumLenRange(const vector<ll>& a, ll L, ll R) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    deque<int> dq;
    ll r = LLONG_MIN;
    for (int j = 1; j <= n; j++) {
        int in = j - L;
        if (in >= 0) { while (dq.size() && P[dq.back()] >= P[in]) dq.pop_back(); dq.push_back(in); }
        while (dq.size() && dq.front() < j - R) dq.pop_front();
        if (dq.size()) r = max(r, P[j] - P[dq.front()]);
    }
    return r;
}

// Returns the min subarray sum with length in [L, R]. O(n)
ll minSubSumLenRange(const vector<ll>& a, ll L, ll R) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i];
    deque<int> dq;
    ll r = LLONG_MAX;
    for (int j = 1; j <= n; j++) {
        int in = j - L;
        if (in >= 0) { while (dq.size() && P[dq.back()] <= P[in]) dq.pop_back(); dq.push_back(in); }
        while (dq.size() && dq.front() < j - R) dq.pop_front();
        if (dq.size()) r = min(r, P[j] - P[dq.front()]);
    }
    return r;
}

// Returns the number of subarrays with XOR in [L, R]. O(n log C) online trie
ll countXorInRangeSub(const vector<ll>& a, ll L, ll R) {
    // reuse trie-less trick: greater/less via two online tries is heavy; do less(R+1)-less(L)
    vector<array<int, 2>> tr(1, { {-1, -1} });
    vector<int> cnt(1, 0);
    auto insert = [&](ll x) { int u = 0; cnt[0]++; for (int b = 30; b >= 0; b--) { int d = (x >> b) & 1; if (tr[u][d] < 0) { tr[u][d] = tr.size(); tr.push_back({ {-1, -1} }); cnt.push_back(0); } u = tr[u][d]; cnt[u]++; } };
    auto lessThan = [&](ll x, ll X) { int u = 0; ll r = 0; for (int b = 30; b >= 0; b--) { if (u < 0) break; int xb = (x >> b) & 1, kb = (X >> b) & 1; if (kb) { if (tr[u][xb] >= 0) r += cnt[tr[u][xb]]; u = tr[u][1 - xb]; } else u = tr[u][xb]; } return r; };
    insert(0);
    ll p = 0, r = 0;
    for (ll x : a) { p ^= x; r += lessThan(p, R + 1) - lessThan(p, L); insert(p); }
    return r;
}

// Returns the sum of XOR over subarrays with length <= K. O(n log C) sliding bit counts
ll sumOfXorLenLeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] ^ a[i];
    ll bc[31] = {0};
    deque<ll> win;
    ll r = 0;
    for (int j = 1; j <= n; j++) {
        win.push_back(P[j - 1]);
        for (int b = 0; b < 31; b++) bc[b] += (P[j - 1] >> b) & 1;
        while ((ll)win.size() > K) {
            ll y = win.front(); win.pop_front();
            for (int b = 0; b < 31; b++) bc[b] -= (y >> b) & 1;
        }
        ll w = win.size();
        for (int b = 0; b < 31; b++)
            if ((P[j] >> b) & 1) r += w - bc[b]; else r += bc[b];
    }
    return r;
}

// Returns the number of subarrays with AND >= K. O(n log C)
// AND grows as the window shrinks => valid lefts form [good .. j]
ll countAndGeqK(const vector<ll>& a, ll K) {
    vector<pair<ll, int>> cur;
    ll r = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        vector<pair<ll, int>> nxt = { {a[j], j} };
        for (auto& [v, l] : cur) { ll nv = v & a[j]; if (nxt.back().first == nv) nxt.back().second = l; else nxt.push_back({nv, l}); }
        cur = move(nxt);
        int good = -1;
        for (auto& [v, l] : cur) if (v >= K) good = min(good == -1 ? l : good, l);
        if (good >= 0) r += j - good + 1;
    }
    return r;
}

// Returns the number of subarrays with OR >= K. O(n log C)
// OR grows as the window grows => valid lefts form [0 .. good]
ll countOrGeqK(const vector<ll>& a, ll K) {
    vector<pair<ll, int>> cur;
    ll r = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        vector<pair<ll, int>> nxt = { {a[j], j} };
        for (auto& [v, l] : cur) { ll nv = v | a[j]; if (nxt.back().first == nv) nxt.back().second = l; else nxt.push_back({nv, l}); }
        cur = move(nxt);
        int good = -1;
        for (auto& [v, l] : cur) if (v >= K) { good = l; break; }     // leftmost (largest OR)
        if (good >= 0) r += good + 1;
    }
    return r;
}

// Returns the maximum subarray sum modulo m. O(n log n)  (pbds ordered set)
ll maxSubSumModM(const vector<ll>& a, ll m) {
    ordered_multiset tr; // from the composite batch (less_equal tree)
    tr.insert(0);
    ll p = 0, best = 0;
    for (ll x : a) {
        p = (p + x) % m;
        // candidate 1: p - (largest stored <= p);  candidate 2: p - (smallest stored > p) + m
        int k = tr.order_of_key(p + 1);
        if (k > 0) best = max(best, p - *tr.find_by_order(k - 1));
        if ((int)tr.size() - k > 0) best = max(best, (p - *tr.find_by_order(k) % m + m) % m);
        tr.insert(p);
    }
    return best;
}

// Returns the maximum subarray XOR with length <= K. O(n log C) trie with erase
ll maxSubXorLenLeqK(const vector<ll>& a, ll K) {
    vector<array<int, 2>> tr(1, { {-1, -1} });
    vector<int> cnt(1, 0);
    auto insert = [&](ll x, int d) { int u = 0; cnt[0] += d; for (int b = 30; b >= 0; b--) { int t = (x >> b) & 1; if (tr[u][t] < 0) { tr[u][t] = tr.size(); tr.push_back({ {-1, -1} }); cnt.push_back(0); } u = tr[u][t]; cnt[u] += d; } };
    auto query = [&](ll x) { int u = 0; ll r = 0; for (int b = 30; b >= 0; b--) { int t = (x >> b) & 1; int v = (tr[u][1 - t] >= 0 && cnt[tr[u][1 - t]] > 0) ? 1 - t : t; r = (r << 1) | (v != t); u = tr[u][v]; } return r; };
    insert(0, 1);
    vector<ll> pre(1, 0);
    ll best = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        pre.push_back(pre.back() ^ a[j]);
        if ((ll)pre.size() > K + 2) insert(pre[pre.size() - 2 - K - 1 + 0], -1);   // drop prefix index j-K-1
        best = max(best, query(pre.back()));
        insert(pre.back(), 1);
    }
    return best;
}

ll maxSubSumKDeletions(const vector<ll>& a, ll K) {
    const ll NINF = -4e18;
    vector<ll> dp(K + 1, NINF);
    ll best = NINF;
    for (ll x : a) {
        vector<ll> nd(K + 1, NINF);
        nd[0] = max(x, dp[0] == NINF ? x : dp[0] + x);
        for (int d = 1; d <= K; d++) {
            nd[d] = dp[d - 1];                                  // delete x
            if (dp[d] != NINF) nd[d] = max(nd[d], dp[d] + x);   // keep x
            nd[d] = max(nd[d], x);                              // start fresh (deletions unused here)
        }
        dp = nd;
        for (ll v : dp) best = max(best, v);
    }
    return best;
}

namespace SubHard {

/* =====================================================================
   countExactlyKDistinct : #subarrays with EXACTLY K distinct values.
   atMost(K) - atMost(K-1), two pointers + freq map.                   O(n)
   ===================================================================== */
ll countExactlyKDistinct(const vector<ll>& a, ll K) {
    auto atMost = [&](ll k) -> ll {
        if (k <= 0) return 0;
        unordered_map<ll, ll> f;
        ll r = 0; int i = 0, n = a.size();
        for (int j = 0; j < n; j++) {
            f[a[j]]++;
            while ((ll)f.size() > k) { if (--f[a[i]] == 0) f.erase(a[i]); i++; }
            r += j - i + 1;
        }
        return r;
    };
    return atMost(K) - atMost(K - 1);
}

/* =====================================================================
   longestAtMostKDistinct : longest subarray with <= K distinct.        O(n)
   ===================================================================== */
int longestAtMostKDistinct(const vector<ll>& a, ll K) {
    unordered_map<ll, ll> f;
    int best = 0, i = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        f[a[j]]++;
        while ((ll)f.size() > K) { if (--f[a[i]] == 0) f.erase(a[i]); i++; }
        best = max(best, j - i + 1);
    }
    return best;
}

/* =====================================================================
   countSumInLR : #subarrays with sum in [L, R] (POSITIVE values).
   two pointers twice: c(R) - c(L-1).                                  O(n)
   ===================================================================== */
ll countSumInLR(const vector<ll>& a, ll L, ll R) {
    auto leq = [&](ll X) -> ll {
        ll s = 0, r = 0; int i = 0;
        for (int j = 0; j < (int)a.size(); j++) {
            s += a[j];
            while (s > X) { s -= a[i]; i++; }
            r += j - i + 1;
        }
        return r;
    };
    return leq(R) - leq(L - 1);
}

/* =====================================================================
   sumOfMaxOverAllSubSubarrays : sum over EVERY outer subarray of the
   sum of max of ALL its sub-subarrays.
   = sum over inner (l..r) of max(l..r) * (l+1) * (n-r)  [outer choices]
   separable per max-contribution block.                               O(n)
   ===================================================================== */
ll sumOfMaxOverAllSubSubarrays(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] <= a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] < a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) {
        ll Sl = 0, Sr = 0;
        ll l1 = L[i] + 1, l2 = i;                     // lefts (L, i]
        Sl = (l1 + 1 + l2 + 1) * (l2 - l1 + 1) / 2;    // sum of (l+1)
        ll r1 = i, r2 = R[i] - 1;                     // rights [i, R)
        Sr = ((n - r1) + (n - r2)) * (r2 - r1 + 1) / 2; // sum of (n-r)
        r += a[i] * Sl * Sr;
    }
    return r;
}

/* =====================================================================
   countSubarraysUniqueMax : #subarrays whose maximum appears EXACTLY
   once.  lefts (prevGE, i], rights [i, nextGE).                       O(n)
   ===================================================================== */
ll countSubarraysUniqueMax(const vector<ll>& a) {
    int n = a.size();
    vector<int> L(n), R(n);
    stack<int> st;
    for (int i = 0; i < n; i++) { while (st.size() && a[st.top()] < a[i]) st.pop(); L[i] = st.size() ? st.top() : -1; st.push(i); }
    while (st.size()) st.pop();
    for (int i = n - 1; i >= 0; i--) { while (st.size() && a[st.top()] < a[i]) st.pop(); R[i] = st.size() ? st.top() : n; st.push(i); }
    ll r = 0;
    for (int i = 0; i < n; i++) r += (i - L[i]) * 1LL * (R[i] - i);
    return r;
}

/* =====================================================================
   sumOfPeaks / sumOfValleys : sum over subarrays of (#peaks) inside.
   a[i] is a peak iff a[i-1] < a[i] > a[i+1]; it lies in i * (n-1-i)
   subarrays (choose left end <= i-1, right end >= i+1).               O(n)
   ===================================================================== */
ll sumOfPeaks(const vector<ll>& a) {
    int n = a.size();
    ll r = 0;
    for (int i = 1; i + 1 < n; i++)
        if (a[i] > a[i - 1] && a[i] > a[i + 1]) r += a[i] * 1LL * i * (n - 1 - i);
    return r;
}
ll sumOfValleys(const vector<ll>& a) {
    int n = a.size();
    ll r = 0;
    for (int i = 1; i + 1 < n; i++)
        if (a[i] < a[i - 1] && a[i] < a[i + 1]) r += a[i] * 1LL * i * (n - 1 - i);
    return r;
}

/* =====================================================================
   SparseGcd : O(1) range gcd after O(n log n) build.
   ===================================================================== */
struct SparseGcd {
    int n, LOG = 1;
    vector<vector<ll>> st;
    SparseGcd(const vector<ll>& a) {
        n = a.size();
        while ((1 << LOG) <= n) LOG++;
        st.assign(LOG, vector<ll>(n));
        st[0] = a;
        for (int j = 1; j < LOG; j++)
            for (int i = 0; i + (1 << j) <= n; i++)
                st[j][i] = gcd(st[j - 1][i], st[j - 1][i + (1 << (j - 1))]);
    }
    ll query(int l, int r) {
        int k = 31 - __builtin_clz(r - l + 1);
        return gcd(st[k][l], st[k][r - (1 << k) + 1]);
    }
};

/* =====================================================================
   countGcdGt1 : #subarrays with gcd > 1.  gcd only shrinks when the
   window grows -> valid lefts form a suffix -> two pointers + SparseGcd.
   O(n log M)
   ===================================================================== */
ll countGcdGt1(const vector<ll>& a) {
    int n = a.size();
    if (!n) return 0;
    SparseGcd sp(a);
    ll r = 0; int i = 0;
    for (int j = 0; j < n; j++) {
        while (i <= j && sp.query(i, j) == 1) i++;
        r += j - i + 1;
    }
    return r;
}

/* =====================================================================
   longestGcdGt1 : longest subarray with gcd > 1.                       O(n log M)
   ===================================================================== */
int longestGcdGt1(const vector<ll>& a) {
    int n = a.size();
    if (!n) return 0;
    SparseGcd sp(a);
    int best = 0, i = 0;
    for (int j = 0; j < n; j++) {
        while (i <= j && sp.query(i, j) == 1) i++;
        best = max(best, j - i + 1);
    }
    return best;
}

/* =====================================================================
   countGcdOneSub : #subarrays with gcd == 1 = total - countGcdGt1.     O(n log M)
   ===================================================================== */
ll countGcdOneSub(const vector<ll>& a) {
    ll n = a.size();
    return n * (n + 1) / 2 - countGcdGt1(a);
}

/* =====================================================================
   maxAvgLenGeqK : maximum AVERAGE of a subarray with length >= K.
   binary search on answer + prefix of (a - mid).                      O(n log eps)
   ===================================================================== */
double maxAvgLenGeqK(const vector<ll>& a, ll K) {
    int n = a.size();
    double lo = *min_element(a.begin(), a.end()), hi = *max_element(a.begin(), a.end());
    for (int it = 0; it < 60; it++) {
        double mid = (lo + hi) / 2;
        vector<double> P(n + 1, 0);
        for (int i = 0; i < n; i++) P[i + 1] = P[i] + a[i] - mid;
        double mn = P[0];
        bool ok = false;
        for (int j = K; j <= n; j++) {
            mn = min(mn, P[j - K]);
            if (P[j] - mn >= 0) { ok = true; break; }
        }
        if (ok) lo = mid; else hi = mid;
    }
    return lo;
}

/* =====================================================================
   PersistTrie : persistent binary trie over prefix XORs.
   maxSubXorLenRange : max subarray XOR with length in [L, R].
   subarray (i..j] uses prefix P_i; we need i in [j-R, j-L]:
   query P_j against (version[j-L+1] minus version[max(0,j-R)]).       O(n log C)
   ===================================================================== */
struct PersistTrie {
    vector<array<int, 2>> ch; vector<int> cnt;
    PersistTrie() { ch.push_back({ -1, -1 }); cnt.push_back(0); }
    int cget(int u) { return u < 0 ? 0 : cnt[u]; }
    int gget(int u, int d) { return u < 0 ? -1 : ch[u][d]; }
    int insert(int prev, ll x) {
        int root = ch.size(); ch.push_back({ -1, -1 }); cnt.push_back(cget(prev) + 1);
        int u = root, p = prev;
        for (int b = 30; b >= 0; b--) {
            int d = (x >> b) & 1;
            int nu = ch.size(); ch.push_back({ -1, -1 });
            cnt.push_back(cget(gget(p, d)) + 1);
            ch[u][d] = nu; ch[u][1 - d] = gget(p, 1 - d);
            u = nu; p = gget(p, d);
        }
        return root;
    }
    ll maxXorAgainst(int hi, int lo, ll x) {          // cnt(hi) - cnt(lo) = the set
        int u = hi, v = lo; ll r = 0;
        for (int b = 30; b >= 0; b--) {
            int d = (x >> b) & 1, want = 1 - d;
            int cu = gget(u, want), cv = gget(v, want);
            if (cget(cu) - cget(cv) > 0) { r |= 1LL << b; u = cu; v = cv; }
            else { u = gget(u, d); v = gget(v, d); }
        }
        return r;
    }
};
ll maxSubXorLenRange(const vector<ll>& a, ll L, ll R) {
    int n = a.size();
    vector<ll> P(n + 1, 0);
    for (int i = 0; i < n; i++) P[i + 1] = P[i] ^ a[i];
    PersistTrie tr;
    vector<int> ver(n + 2, 0);                        // ver[t] = prefixes P_0..P_{t-1}
    for (int t = 1; t <= n + 1; t++) ver[t] = tr.insert(ver[t - 1], P[t - 1]);
    ll best = LLONG_MIN;
    for (int j = 1; j <= n; j++) {
        int hi = j - L + 1, lo = max(0, (int)(j - R));
        if (hi <= lo) continue;
        best = max(best, tr.maxXorAgainst(ver[hi], ver[lo], P[j]));
    }
    return best;
}

/* =====================================================================
   SAM + countDistinctSubarrays : #DISTINCT subarrays (= substrings).
   each extend adds len[cur] - len[link[cur]].                         O(n) expected
   ===================================================================== */
struct SAM {
    vector<unordered_map<ll, int>> nxt; vector<int> link, len; int last;
    SAM() { nxt.push_back({}); link.push_back(-1); len.push_back(0); last = 0; }
    ll extend(ll c) {
        int cur = nxt.size(); nxt.push_back({}); link.push_back(0); len.push_back(len[last] + 1);
        int p = last;
        while (p != -1 && !nxt[p].count(c)) { nxt[p][c] = cur; p = link[p]; }
        if (p == -1) link[cur] = 0;
        else {
            int q = nxt[p][c];
            if (len[p] + 1 == len[q]) link[cur] = q;
            else {
                int cl = nxt.size(); nxt.push_back(nxt[q]); link.push_back(link[q]); len.push_back(len[p] + 1);
                while (p != -1 && nxt[p][c] == q) { nxt[p][c] = cl; p = link[p]; }
                link[q] = link[cur] = cl;
            }
        }
        last = cur;
        return len[cur] - len[link[cur]];
    }
};
ll countDistinctSubarrays(const vector<ll>& a) {
    SAM sam; ll r = 0;
    for (ll x : a) r += sam.extend(x);
    return r;
}

/* =====================================================================
   countOrLeqK : #subarrays with OR <= K.  OR shrinks when the window
   shrinks -> valid lefts form a suffix; keep (value, leftmost) list.  O(n log C)
   ===================================================================== */
ll countOrLeqK(const vector<ll>& a, ll K) {
    vector<pair<ll, int>> cur;
    ll r = 0;
    for (int j = 0; j < (int)a.size(); j++) {
        vector<pair<ll, int>> nxt = { {a[j], j} };
        for (auto& [v, l] : cur) {
            ll nv = v | a[j];
            if (nxt.back().first == nv) nxt.back().second = l;
            else nxt.push_back({nv, l});
        }
        cur = move(nxt);
        int best = -1;
        for (auto& [v, l] : cur) if (v <= K) best = (best < 0 ? l : min(best, l));
        if (best >= 0) r += j - best + 1;
    }
    return r;
}
}
