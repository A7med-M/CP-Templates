// ==========================================
// CDQ Divide and Conquer (3D Partial Order)
// Use Case: Count pairs (i, j) such that i < j, A[i] <= A[j], and B[i] <= B[j].
// Time Complexity: O(N log^2 N)
// Note: Sort by first dimension initially, then CDQ handles the rest.
// ==========================================
struct Element {
    int a, b, id;
    bool operator<(const Element& other) const {
        if (a != other.a) return a < other.a;
        if (b != other.b) return b < other.b;
        return id < other.id;
    }
};

const int MAXN = 200005;
int bit[MAXN];
int max_b;

void add(int idx, int val) {
    for (; idx <= max_b; idx += idx & -idx) bit[idx] += val;
}

int query(int idx) {
    int sum = 0;
    for (; idx > 0; idx -= idx & -idx) sum += bit[idx];
    return sum;
}

int ans[MAXN];
Element temp[MAXN];

void cdq(int l, int r, vector<Element>& arr) {
    if (l == r) return;
    int mid = l + (r - l) / 2;
    
    cdq(l, mid, arr);
    cdq(mid + 1, r, arr);
    
    // Merge step: count valid pairs where left element <= right element in 'b'
    int i = l, j = mid + 1, k = l;
    while (i <= mid && j <= r) {
        if (arr[i].b <= arr[j].b) {
            add(arr[i].b, 1);
            temp[k++] = arr[i++];
        } else {
            ans[arr[j].id] += query(arr[j].b);
            temp[k++] = arr[j++];
        }
    }
    while (j <= r) {
        ans[arr[j].id] += query(arr[j].b);
        temp[k++] = arr[j++];
    }
    
    // Cleanup BIT
    for (int x = l; x < i; x++) {
        add(arr[x].b, -1);
    }
    
    while (i <= mid) temp[k++] = arr[i++];
    for (int x = l; x <= r; x++) arr[x] = temp[x];
}

// Wrapper function
long long solve3DPairs(vector<Element>& arr) {
    sort(arr.begin(), arr.end()); // Sort by 'a' primarily
    long long total_pairs = 0;
    cdq(0, (int)arr.size() - 1, arr);
    for (int i = 0; i < (int)arr.size(); i++) {
        total_pairs += ans[i];
    }
    return total_pairs;
}
