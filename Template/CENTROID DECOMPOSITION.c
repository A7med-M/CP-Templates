// ==========================================
// CENTROID DECOMPOSITION
// ==========================================
//
// PROBLEM IT SOLVES:
// ------------------
// Given a tree with N nodes, answer queries about pairs of nodes (u, v).
//
// Example problems:
// 1. Count pairs (u, v) where distance(u, v) <= K
// 2. For each node, find the nearest node with a specific property (e.g., marked node)
// 3. Count pairs (u, v) where path from u to v satisfies some condition
//
// WHY IT'S HARD:
// -------------
// Naive approach: O(N^2) to check all pairs - too slow for N = 10^5
// LCA approach: O(N^2 log N) - still too slow
//
// CENTROID DECOMPOSITION APPROACH:
// --------------------------------
// 1. Find the centroid of the tree (node that splits tree into components of size <= N/2)
// 2. Solve the problem for paths passing through the centroid
// 3. Remove the centroid and recursively solve for each subtree
// 4. Total time: O(N log^2 N) or O(N log N) depending on implementation
//
// KEY INSIGHT:
// -----------
// Any path in the tree passes through exactly one centroid at some level of decomposition.
// By processing paths through centroids, we avoid double counting.
//
// ==========================================

const int MAXN = 200005;
vector<int> adj[MAXN];
int subtree_size[MAXN];
int parent_centroid[MAXN];
bool removed[MAXN];

// Step 1: Calculate subtree sizes
void calc_size(int u, int p) {
    subtree_size[u] = 1;
    for (int v : adj[u]) {
        if (v != p && !removed[v]) {
            calc_size(v, u);
            subtree_size[u] += subtree_size[v];
        }
    }
}

// Step 2: Find centroid
int find_centroid(int u, int p, int tree_size) {
    for (int v : adj[u]) {
        if (v != p && !removed[v] && subtree_size[v] > tree_size / 2) {
            return find_centroid(v, u, tree_size);
        }
    }
    return u;
}

// Step 3: Build centroid tree
void build_centroid_tree(int u, int p_centroid) {
    calc_size(u, -1);
    int centroid = find_centroid(u, -1, subtree_size[u]);
    parent_centroid[centroid] = p_centroid;
    removed[centroid] = true;

    for (int v : adj[centroid]) {
        if (!removed[v]) {
            build_centroid_tree(v, centroid);
        }
    }
}

// ==========================================
// EXAMPLE 1: Count pairs with distance <= K
// ==========================================
//
// PROBLEM:
// Given a tree with N nodes and weighted edges, count pairs (u, v) where dist(u, v) <= K
//
// APPROACH:
// For each centroid, collect distances from centroid to all nodes in its component.
// Count pairs where dist(u, centroid) + dist(v, centroid) <= K
// Use sorting + two pointers or BIT to count efficiently.
//
// ==========================================

int depth[MAXN];
vector<int> distances;

void collect_distances(int u, int p, int d) {
    if (removed[u]) return;
    distances.push_back(d);
    for (int v : adj[u]) {
        if (v != p && !removed[v]) {
            collect_distances(v, u, d + 1);
        }
    }
}

long long count_pairs_with_distance_at_most_K(vector<int>& dists, int K) {
    sort(dists.begin(), dists.end());
    long long count = 0;
    int left = 0, right = (int)dists.size() - 1;

    while (left < right) {
        if (dists[left] + dists[right] <= K) {
            count += (right - left);
            left++;
        } else {
            right--;
        }
    }
    return count;
}

long long solve_pairs_distance_k(int u, int K) {
    calc_size(u, -1);
    int centroid = find_centroid(u, -1, subtree_size[u]);

    // Collect distances from centroid to all nodes in component
    distances.clear();
    collect_distances(centroid, -1, 0);

    // Count pairs passing through centroid
    long long count = count_pairs_with_distance_at_most_K(distances, K);

    // Subtract pairs within same subtree (to avoid double counting)
    removed[centroid] = true;
    for (int v : adj[centroid]) {
        if (!removed[v]) {
            distances.clear();
            collect_distances(v, centroid, 1);
            count -= count_pairs_with_distance_at_most_K(distances, K);
            count += solve_pairs_distance_k(v, K);
        }
    }

    return count;
}

// ==========================================
// EXAMPLE 2: Nearest marked node for each node
// ==========================================
//
// PROBLEM:
// Given a tree with some marked nodes, for each node find distance to nearest marked node
//
// APPROACH:
// Process centroids in bottom-up order (leaves first).
// For each centroid, collect marked nodes in its component.
// For each node in component, update answer with min distance to any marked node through centroid.
//
// ==========================================

int ans_nearest[MAXN];
bool is_marked[MAXN];
vector<pair<int, int>> marked_nodes; // {distance, node}

void collect_marked(int u, int p, int d) {
    if (removed[u]) return;
    if (is_marked[u]) {
        marked_nodes.push_back({d, u});
    }
    for (int v : adj[u]) {
        if (v != p && !removed[v]) {
            collect_marked(v, u, d + 1);
        }
    }
}

void update_answers(int u, int p, int d_centroid) {
    if (removed[u]) return;
    // Update answer for node u with distance through centroid
    for (auto& [d_marked, marked_node] : marked_nodes) {
        ans_nearest[u] = min(ans_nearest[u], d_centroid + d_marked);
    }
    for (int v : adj[u]) {
        if (v != p && !removed[v]) {
            update_answers(v, u, d_centroid + 1);
        }
    }
}

void solve_nearest_marked(int u) {
    calc_size(u, -1);
    int centroid = find_centroid(u, -1, subtree_size[u]);

    // Collect marked nodes in component
    marked_nodes.clear();
    collect_marked(centroid, -1, 0);

    // Update answers for all nodes in component
    update_answers(centroid, -1, 0);

    // Recurse on subtrees
    removed[centroid] = true;
    for (int v : adj[centroid]) {
        if (!removed[v]) {
            solve_nearest_marked(v);
        }
    }
}

// ==========================================
// MAIN FUNCTION
// ==========================================

int main() {
    fast_io();

    int n;
    if (!(cin >> n)) return 0;

    for (int i = 0; i < n - 1; i++) {
        int u, v;
        cin >> u >> v;
        adj[u].push_back(v);
        adj[v].push_back(u);
    }

    // Example 1: Count pairs with distance <= K
    // int K;
    // cin >> K;
    // fill(removed, removed + n + 1, false);
    // long long ans = solve_pairs_distance_k(1, K);
    // cout << ans << "\n";

    // Example 2: Nearest marked node
    // int num_marked;
    // cin >> num_marked;
    // fill(is_marked, is_marked + n + 1, false);
    // for (int i = 0; i < num_marked; i++) {
    //     int u; cin >> u;
    //     is_marked[u] = true;
    // }
    // fill(removed, removed + n + 1, false);
    // fill(ans_nearest, ans_nearest + n + 1, 1e9);
    // solve_nearest_marked(1);
    // for (int i = 1; i <= n; i++) {
    //     cout << ans_nearest[i] << " \n"[i == n];
    // }

    return 0;
}
