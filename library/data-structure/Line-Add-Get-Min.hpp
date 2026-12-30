#pragma once

// 整数 x (|x| < 2^LOG) に対する直線追加と最小値 (true) / 最大値 (false) 取得。
// 空なら最小値は LLONG_MAX、最大値は LLONG_MIN。
// 定義域全体で a*x と a*x+b が long long に収まること。
// 追加 償却 O(LOG)、取得 O(LOG + BLOCK)、空間 O(2^HEIGHT * BLOCK + 追加本数)。
template<bool MINIMIZE = true, int LOG = 30, int HEIGHT = 13, int BLOCK = 32>
struct LineAddGetMinMax {
private:
    static_assert(1 <= HEIGHT && HEIGHT <= LOG && LOG <= 30 && BLOCK > 0);
    static constexpr int radius = 1 << LOG, buckets = 1 << HEIGHT;
    static constexpr long long worst = MINIMIZE ? LLONG_MAX : LLONG_MIN;

    static bool better(long long a, long long b) {
        return MINIMIZE ? a < b : a > b;
    }
    static long long best(long long a, long long b) {
        return better(a, b) ? a : b;
    }

    struct Line {
        long long a, b;
        long long operator()(int x) const { return a * x + b; }
    };
    struct Bucket {
        int count, root;
        long long left, right;
        Line lines[BLOCK];
        Bucket() : count(0), root(-1), left(worst), right(worst) {}
    };
    struct Node {
        Line line;
        int child[2];
    };
    vector<Line> top;
    vector<Bucket> bottom;
    vector<Node> nodes;

    // (mid-step, mid+step) の中央で勝つ方を g に残す。
    // もう一方が勝ち得る側を返す。候補から除外できたら -1。
    static int descend(Line& g, Line& f, int mid, int step, bool prune = true) {
        if (better(f(mid), g(mid))) swap(f, g);
        bool right = better(f.a, g.a);
        if (!prune) return int(right);
        int x = right ? mid + step - 1 : mid - step + 1;
        return better(f(x), g(x)) ? int(right) : -1;
    }

public:
    LineAddGetMinMax() : top(buckets, {0, worst}), bottom(buckets) {}

    // (傾き, 切片) の列から一括構築する。入力は変更しない。作業バッファは最大 1 MiB。
    template<class A, class B>
    explicit LineAddGetMinMax(const vector<pair<A, B>>& lines) : LineAddGetMinMax() {
        if (lines.size() <= 32) {
            for (auto [a, b] : lines) add(a, b);
            return;
        }
        size_t len = min<size_t>(lines.size(), 1 << 15);
        unique_ptr<Line[]> buf(new Line[2 * len]);
        for (size_t i = 0; i < lines.size(); i += len) {
            int count = min(len, lines.size() - i);
            distribute(count, buf.get(), buf.get() + len, 1, 0, radius, lines.data() + i);
        }
    }

    void add(long long a, long long b) {
        Line f{a, b};
        int mid = 0, step = radius, k = 1;
        // 上位 2 層で枝刈りし、中間層は端点の評価を省く。
        while (k < min(4, buckets)) {
            int right = descend(top[k], f, mid, step);
            if (right < 0) return;
            k = 2 * k + right;
            step >>= 1;
            mid += right ? step : -step;
        }
        for (int depth = 2; depth < HEIGHT; ++depth) {
            Line& g = top[k];
            if (better(f(mid), g(mid))) swap(f, g);
            bool right = better(f.a, g.a);
            k = 2 * k + right;
            step >>= 1;
            mid += right ? step : -step;
        }
        if (f.b != worst) add_bucket(k, mid, step, f);
    }

private:
    template<class Input>
    void distribute(int n, Line* out, Line* tmp, int k, int mid, int step, const Input* lines) {
        auto next = [&] {
            auto [a, b] = *lines++;
            return Line{a, b};
        };
        Line g = top[k];
        if (g.b == worst) {
            g = next();
            --n;
        }
        Line* left = out;
        Line* right = out + n;
        for (int i = 0; i < n; ++i) {
            Line f = next();
            int dir = descend(g, f, mid, step, k < 4);
            if (dir < 0) continue;
            // 両端に書いて採用する側だけ進め、左右の振り分けでの分岐を避ける。
            *left = f;
            right[-1] = f;
            left += !dir;
            right -= dir;
        }
        top[k] = g;
        step >>= 1;
        add_batch(out, tmp, left - out, 2 * k, mid - step, step);
        add_batch(right, tmp, out + n - right, 2 * k + 1, mid + step, step);
    }

    void add_batch(Line* lines, Line* tmp, int n, int k, int mid, int step) {
        if (!n) return;
        if (k >= buckets) {
            for (int i = 0; i < n; ++i) add_bucket(k, mid, step, lines[i]);
            return;
        }
        // 読み終えた入力領域を子の作業領域として再利用する。
        distribute(n, tmp, lines, k, mid, step, lines);
    }

    void add_bucket(int k, int mid, int step, Line f) {
        Bucket& bucket = bottom[k - buckets];
        long long l = f(mid - step + 1), r = f(mid + step - 1);
        // 両端で f が最適なら、区間全体で古い候補を捨てられる。
        if (!better(bucket.left, l) && !better(bucket.right, r)) {
            bucket.count = 0;
            bucket.root = -1;
        }
        bucket.left = best(bucket.left, l);
        bucket.right = best(bucket.right, r);
        if (bucket.count < BLOCK) {
            bucket.lines[bucket.count++] = f;
            return;
        }
        // 同一区間に集中した場合は、あふれた分だけ動的 Li Chao 木に入れる。
        int* link = &bucket.root;
        while (*link != -1) {
            Node& node = nodes[*link];
            int right = descend(node.line, f, mid, step);
            if (right < 0) return;
            link = &node.child[right];
            step >>= 1;
            mid += right ? step : -step;
        }
        *link = nodes.size();
        nodes.push_back({f, {-1, -1}});
    }

public:
    long long query(int x) const {
        assert(-radius < x && x < radius);
        int path = x + radius;
        int k = path >> (LOG + 1 - HEIGHT);
        long long ans = worst;
        for (int i = 1; i <= HEIGHT; ++i) ans = best(ans, top[(k + buckets) >> i](x));
        const Bucket& bucket = bottom[k];
        for (int i = 0; i < bucket.count; ++i) ans = best(ans, bucket.lines[i](x));
        int bit = radius >> HEIGHT;
        for (int i = bucket.root; i != -1; ) {
            const Node& node = nodes[i];
            ans = best(ans, node.line(x));
            i = node.child[(path & bit) != 0];
            bit >>= 1;
        }
        return ans;
    }
};

// 従来のテンプレート引数順も使える。
template<int LOG = 30, int HEIGHT = 13, int BLOCK = 32, bool MINIMIZE = true>
using LineAddGetMin = LineAddGetMinMax<MINIMIZE, LOG, HEIGHT, BLOCK>;
