// ==========================================
// SOS DP (Sum Over Subsets)
// Use Case: Count pairs or evaluate functions over bitmask subsets/supersets.
// Example: Count pairs (i, j) where (A[i] & A[j]) == A[i].
// Time Complexity: O(K * 2^K), where K is the number of bits (e.g., 20).
// ==========================================
const int K = 20; // Max bits
const int MAX_MASK = 1 << K;
long long freq[MAX_MASK];
long long sos_dp[MAX_MASK];

void build_sos_dp(int n, const vector<int>& arr) {
    // 1. Count frequencies of each mask
    fill(freq, freq + _MASK, 0);
    for (int x : arr) {
        freq[x]++;
    }
    
    // 2. Copy to SOS DP array
    for (int i = 0; i < MAX_MASK; i++) {
        sos_dp[i] = freq[i];
    }
    
    // 3. SOS DP Transitions
    // After this, sos_dp[mask] will contain the sum of freq[submask] 
    // for all submask such that (submask & mask) == submask
    for (int i = 0; i < K; i++) {
        for (int mask = 0; mask < MAX_MASK; mask++) {
            if (mask & (1 << i)) {
                sos_dp[mask] += sos_dp[mask ^ (1 << i)];
            }
        }
    }
}

// Example usage: Count pairs where (A[i] & A[j]) == A[i]
long long countSubsetPairs(const vector<int>& arr) {
    build_sos_dp(arr.size(), arr);
    long long total_pairs = 0;
    
    for (int x : arr) {
        // sos_dp[x] contains the count of all numbers in arr that are supersets of x
        // We subtract 1 to exclude the element itself (if we want i != j)
        total_pairs += (sos_dp[x] - 1); 
    }
    
    return total_pairs;
}
