#include <bits/stdc++.h>
#include <ext/pb_ds/assoc_container.hpp>
#include <ext/pb_ds/tree_policy.hpp>
using namespace std;
using namespace __gnu_pbds;

// --- Fast I/O ---
void fast_io() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    #ifndef ONLINE_JUDGE
        freopen("input.txt", "r", stdin);
        // freopen("output.txt", "w", stdout);
    #endif
}

// --- Order Statistics Tree (Policy Based Data Structure) ---
// Supports: order_of_key() and find_by_order() in O(log n)
typedef tree<pair<long long, int>, null_type, less<pair<long long, int>>, 
             rb_tree_tag, tree_order_statistics_node_update> ordered_set;

// ==========================================
// 1. Count Subarrays with Sum <= K (Works with NEGATIVE numbers)
// Use Case: Count subarrays where sum <= k (handles negative values)
// Time Complexity: O(n log n)
// Technique: Prefix Sum + Ordered Set
// ==========================================
long long countSubarraysSumLessThanK_Negative(vector<int>& arr, long long k) {
    int n = arr.size();
    ordered_set os;
    long long prefix_sum = 0;
    long long count = 0;
    
    // Insert initial 0 to handle subarrays starting from index 0
    os.insert({0, 0});
    
    for (int i = 0; i < n; i++) {
        prefix_sum += arr[i];
        
        // We need: prefix_sum[i] - prefix_sum[j] <= k
        // Which means: prefix_sum[j] >= prefix_sum[i] - k
        // So we count how many prefix_sums are >= (prefix_sum - k)
        long long target = prefix_sum - k;
        
        // order_of_key({target, 0}) gives count of elements < target
        // Total elements - elements < target = elements >= target
        int less_than_target = os.order_of_key({target, 0});
        int total_elements = os.size();
        count += (total_elements - less_than_target);
        
        os.insert({prefix_sum, i + 1});
    }
    
    return count;
}

// ==========================================
// 2. Count Pairs with XOR < K (Using Trie)
// Use Case: Count pairs (i, j) where arr[i] ^ arr[j] < k
// Time Complexity: O(n * 32) = O(n)
// Technique: Binary Trie
// ==========================================
struct TrieNode {
    TrieNode* children[2];
    int count;
    
    TrieNode() {
        children[0] = children[1] = nullptr;
        count = 0;
    }
};

class Trie {
    TrieNode* root;
    
public:
    Trie() {
        root = new TrieNode();
    }
    
    void insert(int num) {
        TrieNode* curr = root;
        for (int i = 31; i >= 0; i--) {
            int bit = (num >> i) & 1;
            if (!curr->children[bit]) {
                curr->children[bit] = new TrieNode();
            }
            curr = curr->children[bit];
            curr->count++;
        }
    }
    
    // Count how many numbers in trie XOR with num gives result < k
    int countLessThan(int num, int k) {
        TrieNode* curr = root;
        int count = 0;
        
        for (int i = 31; i >= 0; i--) {
            if (!curr) break;
            
            int bit_num = (num >> i) & 1;
            int bit_k = (k >> i) & 1;
            
            if (bit_k == 1) {
                // If k's bit is 1, all numbers with same bit as num will give XOR = 0 < 1
                if (curr->children[bit_num]) {
                    count += curr->children[bit_num]->count;
                }
                // Continue with opposite bit (XOR = 1, matches k's bit)
                curr = curr->children[1 - bit_num];
            } else {
                // If k's bit is 0, we must go with same bit (XOR = 0)
                curr = curr->children[bit_num];
            }
        }
        
        return count;
    }
};

long long countPairsXORLessThanK(vector<int>& arr, int k) {
    Trie trie;
    long long count = 0;
    
    for (int num : arr) {
        count += trie.countLessThan(num, k);
        trie.insert(num);
    }
    
    return count;
}

// ==========================================
// 3. Mo's Algorithm (Offline Query Processing)
// Use Case: Answer multiple queries about subarrays efficiently
// Time Complexity: O((n + q) * sqrt(n))
// Example: Count distinct elements in range [L, R]
// ==========================================
struct Query {
    int l, r, idx;
};

vector<int> moAlgorithm(vector<int>& arr, vector<pair<int, int>>& queries) {
    int n = arr.size();
    int q = queries.size();
    int block_size = max(1, (int)(n / sqrt(q)));
    
    vector<Query> sorted_queries(q);
    for (int i = 0; i < q; i++) {
        sorted_queries[i] = {queries[i].first, queries[i].second, i};
    }
    
    // Sort queries by Mo's order
    sort(sorted_queries.begin(), sorted_queries.end(), 
         [block_size](const Query& a, const Query& b) {
             int block_a = a.l / block_size;
             int block_b = b.l / block_size;
             if (block_a != block_b) return block_a < block_b;
             return (block_a & 1) ? (a.r < b.r) : (a.r > b.r);
         });
    
    vector<int> answers(q);
    int curr_l = 0, curr_r = -1;
    unordered_map<int, int> freq;
    int distinct_count = 0;
    
    for (const Query& query : sorted_queries) {
        int l = query.l, r = query.r, idx = query.idx;
        
        // Expand/shrink window to match query range
        while (curr_r < r) {
            curr_r++;
            if (freq[arr[curr_r]]++ == 0) distinct_count++;
        }
        while (curr_l > l) {
            curr_l--;
            if (freq[arr[curr_l]]++ == 0) distinct_count++;
        }
        while (curr_r > r) {
            if (--freq[arr[curr_r]] == 0) distinct_count--;
            curr_r--;
        }
        while (curr_l < l) {
            if (--freq[arr[curr_l]] == 0) distinct_count--;
            curr_l++;
        }
        
        answers[idx] = distinct_count;
    }
    
    return answers;
}

// ==========================================
// 4. Count Subarrays with Sum in Range [L, R] (Advanced)
// Use Case: Count subarrays where L <= sum <= R (handles negatives)
// Time Complexity: O(n log n)
// Technique: Prefix Sum + Ordered Set
// ==========================================
long long countSubarraysSumInRange(vector<int>& arr, long long L, long long R) {
    int n = arr.size();
    ordered_set os;
    long long prefix_sum = 0;
    long long count = 0;
    
    os.insert({0, 0});
    
    for (int i = 0; i < n; i++) {
        prefix_sum += arr[i];
        
        // We need: L <= prefix_sum[i] - prefix_sum[j] <= R
        // Which means: prefix_sum[i] - R <= prefix_sum[j] <= prefix_sum[i] - L
        
        long long lower_bound = prefix_sum - R;
        long long upper_bound = prefix_sum - L;
        
        // Count elements in range [lower_bound, upper_bound]
        int less_than_lower = os.order_of_key({lower_bound, 0});
        int less_than_upper_plus_1 = os.order_of_key({upper_bound + 1, 0});
        
        count += (less_than_upper_plus_1 - less_than_lower);
        
        os.insert({prefix_sum, i + 1});
    }
    
    return count;
}

int main() {
    fast_io();
    
    // Example usage
    int t;
    if (cin >> t) {
        while (t--) {
            int n;
            cin >> n;
            vector<int> arr(n);
            for (int i = 0; i < n; i++) cin >> arr[i];
            
            // Example 1: Count subarrays with sum <= k (with negatives)
            // long long k; cin >> k;
            // cout << countSubarraysSumLessThanK_Negative(arr, k) << "\n";
            
            // Example 2: Count pairs with XOR < k
            // int k; cin >> k;
            // cout << countPairsXORLessThanK(arr, k) << "\n";
            
            // Example 3: Mo's algorithm for range queries
            // int q; cin >> q;
            // vector<pair<int, int>> queries(q);
            // for (int i = 0; i < q; i++) cin >> queries[i].first >> queries[i].second;
            // vector<int> ans = moAlgorithm(arr, queries);
            // for (int x : ans) cout << x << "\n";
            
            // Example 4: Count subarrays with sum in range [L, R]
            // long long L, R; cin >> L >> R;
            // cout << countSubarraysSumInRange(arr, L, R) << "\n";
        }
    }
    
    return 0;
}
