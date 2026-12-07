#ifndef BWAOPT_COMPACT_CHAIN_TREE_H
#define BWAOPT_COMPACT_CHAIN_TREE_H

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <immintrin.h>
#include <new>
#include <type_traits>

#include "bwamem.h"
#include "kbtree.h"

namespace compact_chain {

constexpr int stock_bytes = KB_DEFAULT_SIZE + 8;
constexpr int degree = ((stock_bytes - 4 - sizeof(void *)) /
                        (sizeof(void *) + sizeof(mem_chain_t)) + 1) >> 1;
constexpr int keys = 2 * degree - 1;
static_assert(degree == 5 && keys == 9 && sizeof(mem_chain_t) == 48);

struct Node {
    int64_t pos[keys];
    uint32_t payload[keys];
    uint32_t child[keys + 1];
    uint8_t count;
    bool internal;
};
static_assert(sizeof(Node) == 152 && sizeof(Node) % alignof(mem_chain_t) == 0 &&
              std::is_trivially_destructible<mem_chain_t>::value);

class Tree {
    friend struct TreeTestAccess;
    static constexpr uint32_t missing = UINT32_MAX;
    void *arena_ = nullptr;
    Node *nodes_ = nullptr;
    mem_chain_t *payload_ = nullptr;
    uint32_t capacity_ = 0, limit_ = 0;
    uint32_t root_ = 0, node_count_ = 0, count_ = 0;

    // A nonroot node always has at least degree - 1 keys after any split.
    // An internal root has at least one. The insert's final node count
    // bounds the transient count during top-down splitting.
    static constexpr uint32_t max_nodes(uint32_t capacity) {
        return 1 + (capacity - 1) / (degree - 1);
    }

    uint32_t new_node() {
        assert(node_count_ < max_nodes(capacity_));
        const uint32_t id = node_count_++;
        ::new (nodes_ + id) Node{};
        return id;
    }

    static int lower_bound(const Node &node, int64_t pos) {
        const unsigned valid = (1u << std::min<int>(node.count, 8)) - 1u;
        const unsigned below = _mm512_mask_cmp_epi64_mask(
            valid, _mm512_loadu_si512(node.pos), _mm512_set1_epi64(pos), _MM_CMPINT_LT);
        return __builtin_popcount(below) + (node.count == keys && node.pos[8] < pos);
    }

    static int put_slot(const Node &node, int64_t pos) {
        const int i = lower_bound(node, pos);
        return i + (i < node.count && node.pos[i] == pos);
    }

    static void put_key(Node &node, int i, int64_t pos, uint32_t payload) {
        memmove(node.pos + i + 1, node.pos + i, (node.count - i) * sizeof(*node.pos));
        memmove(node.payload + i + 1, node.payload + i,
                (node.count - i) * sizeof(*node.payload));
        node.pos[i] = pos;
        node.payload[i] = payload;
        ++node.count;
    }

    void split(uint32_t parent_id, int i, uint32_t left_id) {
        const uint32_t right_id = new_node();
        auto &parent = nodes_[parent_id], &left = nodes_[left_id], &right = nodes_[right_id];
        right.count = left.count = degree - 1;
        right.internal = left.internal;
        memcpy(right.pos, left.pos + degree, sizeof(*right.pos) * right.count);
        memcpy(right.payload, left.payload + degree, sizeof(*right.payload) * right.count);
        if (right.internal)
            memcpy(right.child, left.child + degree, sizeof(*right.child) * degree);
        memmove(parent.child + i + 2, parent.child + i + 1,
                (parent.count - i) * sizeof(*parent.child));
        parent.child[i + 1] = right_id;
        put_key(parent, i, left.pos[degree - 1], left.payload[degree - 1]);
    }

    void traverse(uint32_t id, mem_chain_v &out) const {
        const auto &node = nodes_[id];
        if (!node.internal) {
            for (int i = 0; i < node.count; ++i)
                out.a[out.n++] = payload_[node.payload[i]];
            return;
        }
        for (int i = 0; i < node.count; ++i) {
            traverse(node.child[i], out);
            out.a[out.n++] = payload_[node.payload[i]];
        }
        traverse(node.child[node.count], out);
    }

public:
    static constexpr uint32_t max_occurrences = 4096;
    struct Lookup {
        mem_chain_t *lower = nullptr;
        uint32_t leaf = missing;
        int slot = 0;
    };

    Tree() = default;
    Tree(const Tree &) = delete;
    Tree &operator=(const Tree &) = delete;
    ~Tree() { free(arena_); }

    bool reset(size_t occurrences) {
        if (!occurrences || occurrences > max_occurrences) return false;
        if (occurrences > capacity_) {
            uint32_t grown = capacity_ ? capacity_ : 64;
            while (grown < occurrences) grown *= 2;
            const size_t node_bytes = max_nodes(grown) * sizeof(Node);
            void *next = malloc(node_bytes + grown * sizeof(mem_chain_t));
            if (!next) return false;
            free(arena_);
            arena_ = next;
            nodes_ = static_cast<Node *>(next);
            payload_ = reinterpret_cast<mem_chain_t *>(static_cast<unsigned char *>(next) + node_bytes);
            capacity_ = grown;
        }
        node_count_ = count_ = 0;
        limit_ = occurrences;
        root_ = new_node();
        return true;
    }

    int size() const { return count_; }

    Lookup find(const mem_chain_t &key) {
        if (!count_) return {nullptr, root_, 0};
        Lookup result;
        uint32_t id = root_;
        bool nonfull = true;
        for (;;) {
            const auto &node = nodes_[id];
            const int i = lower_bound(node, key.pos);
            if (i < node.count && node.pos[i] == key.pos) {
                result.lower = &payload_[node.payload[i]];
                return result;
            }
            if (i != 0) result.lower = &payload_[node.payload[i - 1]];
            nonfull &= node.count != keys;
            if (!node.internal) {
                if (nonfull) {
                    result.leaf = id;
                    result.slot = i;
                }
                return result;
            }
            id = node.child[i];
        }
    }

    void put(const mem_chain_t &key, Lookup current) {
        assert(count_ < limit_);
        const uint32_t ordinal = count_++;
        ::new (payload_ + ordinal) mem_chain_t(key);
        // Reuse only the immediately preceding non-splitting miss. Duplicate
        // keys and any full ancestor require the original top-down descent.
        if (current.leaf != missing) {
            put_key(nodes_[current.leaf], current.slot, key.pos, ordinal);
            return;
        }
        if (nodes_[root_].count == keys) {
            const uint32_t previous = root_;
            root_ = new_node();
            nodes_[root_].internal = true;
            nodes_[root_].child[0] = previous;
            split(root_, 0, previous);
        }
        uint32_t id = root_;
        while (nodes_[id].internal) {
            int i = put_slot(nodes_[id], key.pos);
            if (nodes_[nodes_[id].child[i]].count == keys) {
                split(id, i, nodes_[id].child[i]);
                if (key.pos > nodes_[id].pos[i]) ++i;
            }
            id = nodes_[id].child[i];
        }
        put_key(nodes_[id], put_slot(nodes_[id], key.pos), key.pos, ordinal);
    }

    void materialize(mem_chain_v &out) const { traverse(root_, out); }

};

} // namespace compact_chain

#endif
