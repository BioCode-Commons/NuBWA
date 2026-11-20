#ifndef BWAOPT_CHAIN_DIRECTORY_H
#define BWAOPT_CHAIN_DIRECTORY_H

#include "compact_chain_tree.h"

#include <limits>

// Use the frozen node primitives. The separate forest owns its own roots,
// bump cursor, and one append-only pool of chain descriptors.
namespace compact_chain {
struct TreeTestAccess {
    static int lower_bound(const Node &n, int64_t pos) { return Tree::lower_bound(n, pos); }
    static int put_slot(const Node &n, int64_t pos) { return Tree::put_slot(n, pos); }
    static void put_key(Node &n, int slot, int64_t pos, uint32_t ordinal) {
        Tree::put_key(n, slot, pos, ordinal);
    }
    static size_t bytes(const Tree &tree) {
        return tree.capacity_
            ? Tree::max_nodes(tree.capacity_) * sizeof(Node) + tree.capacity_ * sizeof(mem_chain_t)
            : 0;
    }
};
}

namespace chain_directory {

struct Stats {
    uint64_t admitted = 0, skipped = 0, allocation_failures = 0;
    uint64_t empty = 0, single = 0, multi = 0, near = 0, bound = 0;
    uint64_t promotions = 0, splits = 0, root_splits = 0, words = 0;
    uint64_t duplicate_migrations = 0, invalid_migrations = 0, migrated_descriptors = 0;
    uint64_t accepted = 0, contained = 0, inserts = 0, migrated_merges = 0;
    size_t retained = 0, simultaneous = 0, migration_bytes = 0, compact_fallback_bytes = 0;
};

#ifdef CHAIN_DIRECTORY_AUDIT
extern thread_local Stats stats;
extern thread_local bool force_failure;
#define CD_AUDIT(x) do { x; } while (false)
#else
#define CD_AUDIT(x) do {} while (false)
#endif

class Directory {
    using Node = compact_chain::Node;
    using Key = compact_chain::TreeTestAccess;
    static constexpr uint32_t subtree = 1u << 31;
    static constexpr uint32_t missing = UINT32_MAX;
    static constexpr unsigned words = 1024, groups = 16;

    struct Bitmaps {
        uint32_t entry[65536];
        uint64_t occupied[words];
        uint64_t nonempty[groups];
        uint64_t top;
    };
    static_assert(sizeof(Bitmaps) == 270472);
    static_assert(sizeof(Bitmaps) % alignof(Node) == 0);

    Bitmaps *map_ = nullptr;
    Node *nodes_ = nullptr;
    mem_chain_t *payload_ = nullptr;
    // Reserve before the first event, so neither a duplicate nor a guarded
    // coordinate ever has to allocate migration storage after seed mutation.
    compact_chain::Tree native_;
    uint32_t capacity_ = 0, limit_ = 0, count_ = 0, next_node_ = 0;
    unsigned shift_ = 0;
    uint64_t doubled_ = 0, read_limit_ = 0, offset_limit_ = 0, drift_ = 0;
    bool migrated_ = false;

    static uint64_t below(unsigned bit) { return (uint64_t{1} << bit) - 1; }
    static unsigned highest(uint64_t bits) { return 63u - __builtin_clzll(bits); }
    static unsigned lowest(uint64_t bits) { return __builtin_ctzll(bits); }

    static size_t forest_bytes(uint32_t capacity) {
        return sizeof(Bitmaps) + (capacity / 2) * sizeof(Node) + capacity * sizeof(mem_chain_t);
    }

    uint32_t make_node() {
        assert(next_node_ < capacity_ / 2);
        const uint32_t id = next_node_++;
        ::new (nodes_ + id) Node{};
        return id;
    }

    bool has(unsigned bucket) const {
        const unsigned word = bucket >> 6, group = word >> 6;
        return ((map_->top >> group) & 1) &&
            ((map_->nonempty[group] >> (word & 63)) & 1) &&
            ((map_->occupied[word] >> (bucket & 63)) & 1);
    }

    void bind(unsigned bucket, uint32_t value) {
        const unsigned word = bucket >> 6, group = word >> 6;
        const uint64_t g = uint64_t{1} << group, w = uint64_t{1} << (word & 63);
        if (!(map_->top & g)) {
            map_->top |= g;
            map_->nonempty[group] = 0;
        }
        if (!(map_->nonempty[group] & w)) {
            map_->nonempty[group] |= w;
            map_->occupied[word] = 0;
        }
        map_->occupied[word] |= uint64_t{1} << (bucket & 63);
        map_->entry[bucket] = value;
    }

    uint32_t previous_bucket(unsigned bucket) const {
        unsigned word = bucket >> 6, group = word >> 6;
        if ((map_->top >> group) & 1) {
            const uint64_t word_bits = map_->nonempty[group];
            if ((word_bits >> (word & 63)) & 1) {
                const uint64_t buckets = map_->occupied[word] & below(bucket & 63);
                if (buckets) return (word << 6) + highest(buckets);
            }
            const uint64_t earlier_words = word_bits & below(word & 63);
            if (earlier_words) {
                word = (group << 6) + highest(earlier_words);
                return (word << 6) + highest(map_->occupied[word]);
            }
        }
        const uint64_t earlier_groups = map_->top & below(group);
        if (!earlier_groups) return missing;
        group = highest(earlier_groups);
        word = (group << 6) + highest(map_->nonempty[group]);
        return (word << 6) + highest(map_->occupied[word]);
    }

    mem_chain_t *rightmost(unsigned bucket) {
        const uint32_t entry = map_->entry[bucket];
        if (!(entry & subtree)) return payload_ + entry;
        const Node *node = nodes_ + (entry & ~subtree);
        while (node->internal) node = nodes_ + node->child[node->count];
        return payload_ + node->payload[node->count - 1];
    }

    void split(uint32_t parent_id, int slot, uint32_t left_id) {
        const uint32_t right_id = make_node();
        auto &parent = nodes_[parent_id], &left = nodes_[left_id], &right = nodes_[right_id];
        constexpr int degree = compact_chain::degree;
        right.count = left.count = degree - 1;
        right.internal = left.internal;
        memcpy(right.pos, left.pos + degree, sizeof(*right.pos) * right.count);
        memcpy(right.payload, left.payload + degree, sizeof(*right.payload) * right.count);
        if (right.internal)
            memcpy(right.child, left.child + degree, sizeof(*right.child) * degree);
        memmove(parent.child + slot + 2, parent.child + slot + 1,
                (parent.count - slot) * sizeof(*parent.child));
        parent.child[slot + 1] = right_id;
        Key::put_key(parent, slot, left.pos[degree - 1], left.payload[degree - 1]);
        CD_AUDIT(++stats.splits);
    }

    void ordered(uint32_t id, mem_chain_v &out) const {
        const auto &node = nodes_[id];
        for (int i = 0; i < node.count; ++i) {
            if (node.internal) ordered(node.child[i], out);
            out.a[out.n++] = payload_[node.payload[i]];
        }
        if (node.internal) ordered(node.child[node.count], out);
    }

public:
    struct Lookup {
        mem_chain_t *lower = nullptr;
        uint32_t leaf = missing;
        int slot = 0;
        compact_chain::Tree::Lookup native;
    };

    Directory() = default;
    Directory(const Directory &) = delete;
    Directory &operator=(const Directory &) = delete;
    ~Directory() { free(map_); }

    bool reset(size_t slots, int64_t l_pac, int read_length, const mem_opt_t &opt) {
        if (slots <= compact_chain::keys || slots > compact_chain::Tree::max_occurrences ||
            l_pac <= 0 || l_pac > INT64_MAX / 2 || read_length <= 0 ||
            opt.w < 0 || opt.max_chain_gap < 0 || opt.min_seed_len <= 0) {
            CD_AUDIT(++stats.skipped);
            return false;
        }
#ifdef CHAIN_DIRECTORY_AUDIT
        if (force_failure) {
            force_failure = false;
            ++stats.allocation_failures;
            return false;
        }
#endif
#ifdef CHAIN_DIRECTORY_AUDIT
        const size_t old_native_bytes = Key::bytes(native_);
#endif
        if (!native_.reset(slots)) {
            CD_AUDIT(++stats.allocation_failures);
            return false;
        }
        CD_AUDIT(stats.migration_bytes = Key::bytes(native_));
        CD_AUDIT(if (stats.migration_bytes > old_native_bytes)
            stats.simultaneous = std::max(stats.simultaneous, stats.retained + old_native_bytes +
                                          stats.migration_bytes + stats.compact_fallback_bytes));
        if (slots > capacity_) {
            uint32_t next_capacity = capacity_ ? capacity_ : 64;
            while (next_capacity < slots) next_capacity *= 2;
            void *storage = malloc(forest_bytes(next_capacity));
            if (!storage) {
                CD_AUDIT(++stats.allocation_failures);
                return false;
            }
            CD_AUDIT(stats.simultaneous = std::max(stats.simultaneous,
                forest_bytes(next_capacity) + (map_ ? forest_bytes(capacity_) : 0) +
                stats.migration_bytes + stats.compact_fallback_bytes));
            free(map_);
            map_ = ::new (storage) Bitmaps;
            nodes_ = reinterpret_cast<Node *>(map_ + 1);
            payload_ = reinterpret_cast<mem_chain_t *>(
                reinterpret_cast<unsigned char *>(nodes_) + (next_capacity / 2) * sizeof(Node));
            capacity_ = next_capacity;
            CD_AUDIT(stats.retained = forest_bytes(capacity_));
        }
        doubled_ = static_cast<uint64_t>(l_pac) * 2;
        const unsigned bits = 64u - __builtin_clzll(doubled_ - 1);
        shift_ = bits > 16 ? bits - 16 : 0;
        read_limit_ = read_length;
        offset_limit_ = read_limit_ + static_cast<uint64_t>(opt.w);
        limit_ = slots;
        count_ = next_node_ = 0;
        drift_ = 0;
        map_->top = 0;
        migrated_ = false;
        CD_AUDIT(++stats.admitted);
        return true;
    }

    bool valid(const mem_seed_t &seed) const {
        return seed.rbeg >= 0 && uint64_t(seed.rbeg) < doubled_ && seed.len > 0 &&
            uint64_t(seed.len) <= doubled_ - uint64_t(seed.rbeg) &&
            seed.qbeg >= 0 && uint64_t(seed.qbeg) + uint64_t(seed.len) <= read_limit_;
    }

    bool migrated() const { return migrated_; }

    void migrate(bool duplicate) {
        assert(!migrated_);
        for (uint32_t i = 0; i < count_; ++i) {
            // Transfer current descriptors, including grown seed pointers,
            // exactly once in the original global insertion order.
            native_.put(payload_[i], native_.find(payload_[i]));
        }
        migrated_ = true;
        CD_AUDIT(stats.migrated_descriptors += count_);
        CD_AUDIT(++(duplicate ? stats.duplicate_migrations : stats.invalid_migrations));
    }

    Lookup find(const mem_chain_t &key) {
        if (migrated_) {
            const auto native = native_.find(key);
            return {native.lower, missing, 0, native};
        }
        const unsigned bucket = uint64_t(key.pos) >> shift_;
        Lookup result;
        if (has(bucket)) {
            const uint32_t entry = map_->entry[bucket];
            if (!(entry & subtree)) {
                CD_AUDIT(++stats.single);
                if (payload_[entry].pos <= key.pos) result.lower = payload_ + entry;
            } else {
                CD_AUDIT(++stats.multi);
                uint32_t id = entry & ~subtree;
                bool nonfull = true;
                for (;;) {
                    const auto &node = nodes_[id];
                    const int i = Key::lower_bound(node, key.pos);
                    if (i < node.count && node.pos[i] == key.pos) {
                        result.lower = payload_ + node.payload[i];
                        return result;
                    }
                    if (i) result.lower = payload_ + node.payload[i - 1];
                    nonfull &= node.count != compact_chain::keys;
                    if (!node.internal) {
                        if (nonfull) {
                            result.leaf = id;
                            result.slot = i;
                        }
                        break;
                    }
                    id = node.child[i];
                }
            }
        } else {
            CD_AUDIT(++stats.empty);
        }
        if (result.lower) return result;
        const uint64_t within = uint64_t(key.pos) - (uint64_t(bucket) << shift_);
        // Any earlier bucket's origin is below this bucket's lower edge.
        // Both the growth and containment bounds use its furthest seed.
        if (within >= drift_ + offset_limit_) {
            CD_AUDIT(++stats.bound);
            return result;
        }
        CD_AUDIT(++stats.near);
        const uint32_t previous = previous_bucket(bucket);
        if (previous != missing) result.lower = rightmost(previous);
        return result;
    }

    void accepted(const mem_chain_t &chain, int before) {
        assert(!migrated_);
        CD_AUDIT(++stats.accepted);
        if (before == chain.n) {
            CD_AUDIT(++stats.contained);
            return;
        }
        const uint64_t seen = uint64_t(chain.seeds[chain.n - 1].rbeg) - uint64_t(chain.pos);
        drift_ = std::max(drift_, seen);
    }

    void put(const mem_chain_t &chain, const Lookup &lookup) {
        CD_AUDIT(++stats.inserts);
        if (migrated_) {
            native_.put(chain, lookup.native);
            return;
        }
        assert(count_ < limit_);
        const uint32_t ordinal = count_++;
        ::new (payload_ + ordinal) mem_chain_t(chain);
        const unsigned bucket = uint64_t(chain.pos) >> shift_;
        if (lookup.leaf != missing) {
            Key::put_key(nodes_[lookup.leaf], lookup.slot, chain.pos, ordinal);
            return;
        }
        if (!has(bucket)) {
            bind(bucket, ordinal);
            return;
        }
        uint32_t &entry = map_->entry[bucket];
        if (!(entry & subtree)) {
            const uint32_t id = make_node();
            auto &node = nodes_[id];
            const auto &old = payload_[entry];
            assert(old.pos != chain.pos);
            Key::put_key(node, 0, old.pos, entry);
            Key::put_key(node, old.pos < chain.pos, chain.pos, ordinal);
            entry = subtree | id;
            CD_AUDIT(++stats.promotions);
            return;
        }
        uint32_t root = entry & ~subtree;
        if (nodes_[root].count == compact_chain::keys) {
            const uint32_t previous = root;
            root = make_node();
            nodes_[root].internal = true;
            nodes_[root].child[0] = previous;
            split(root, 0, previous);
            entry = subtree | root;
            CD_AUDIT(++stats.root_splits);
        }
        uint32_t id = root;
        while (nodes_[id].internal) {
            int slot = Key::put_slot(nodes_[id], chain.pos);
            if (nodes_[nodes_[id].child[slot]].count == compact_chain::keys) {
                split(id, slot, nodes_[id].child[slot]);
                if (chain.pos > nodes_[id].pos[slot]) ++slot;
            }
            id = nodes_[id].child[slot];
        }
        Key::put_key(nodes_[id], Key::put_slot(nodes_[id], chain.pos), chain.pos, ordinal);
    }

    int size() const { return migrated_ ? native_.size() : count_; }

    void materialize(mem_chain_v &out) const {
        if (migrated_) {
            native_.materialize(out);
            return;
        }
        for (uint64_t g = map_->top; g; g &= g - 1) {
            const unsigned group = lowest(g);
            for (uint64_t w = map_->nonempty[group]; w; w &= w - 1) {
                const unsigned word = (group << 6) + lowest(w);
                CD_AUDIT(++stats.words);
                for (uint64_t b = map_->occupied[word]; b; b &= b - 1) {
                    const uint32_t entry = map_->entry[(word << 6) + lowest(b)];
                    if (entry & subtree) ordered(entry & ~subtree, out);
                    else out.a[out.n++] = payload_[entry];
                }
            }
        }
    }
};

}  // namespace chain_directory
#endif
