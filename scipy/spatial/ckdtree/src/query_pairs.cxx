#include "ckdtree_decl.h"
#include "ordered_pair.h"
#include "rectangle.h"

#include <cmath>
#include <cstdlib>
#include <cstring>

#include <vector>
#include <string>
#include <sstream>
#include <new>
#include <typeinfo>
#include <stdexcept>
#include <ios>


static void
traverse_no_checking(const ckdtree *self,
                     std::vector<ordered_pair> *results,
                     const ckdtreenode *node1, const ckdtreenode *node2)
{
    const ckdtreenode *lnode1;
    const ckdtreenode *lnode2;
    ckdtree_intp_t i, j, min_j;
    const ckdtree_intp_t *indices = self->raw_indices;

    if (node1->split_dim == -1) { /* leaf node */
        lnode1 = node1;

        if (node2->split_dim == -1) { /* leaf node */
            lnode2 = node2;

            const ckdtree_intp_t start1 = lnode1->start_idx;
            const ckdtree_intp_t start2 = lnode2->start_idx;
            const ckdtree_intp_t end1 = lnode1->end_idx;
            const ckdtree_intp_t end2 = lnode2->end_idx;

            for (i = start1; i < end1; ++i) {

                /* Special care here to avoid duplicate pairs */
                if (node1 == node2)
                    min_j = i + 1;
                else
                    min_j = start2;

                for (j = min_j; j < end2; ++j)
                    add_ordered_pair(results, indices[i], indices[j]);
            }
        }
        else {
            traverse_no_checking(self, results, node1, node2->less);
            traverse_no_checking(self, results, node1, node2->greater);
        }
    }
    else {
        if (node1 == node2) {
            /*
             * Avoid traversing (node1->less, node2->greater) and
             * (node1->greater, node2->less) (it's the same node pair twice
             * over, which is the source of the complication in the
             * original KDTree.query_pairs)
             */
            traverse_no_checking(self, results, node1->less, node2->less);
            traverse_no_checking(self, results, node1->less, node2->greater);
            traverse_no_checking(self, results, node1->greater, node2->greater);
        }
        else {
            traverse_no_checking(self, results, node1->less, node2);
            traverse_no_checking(self, results, node1->greater, node2);
        }
    }
}


template <typename MinMaxDist> static void
traverse_checking(const ckdtree *self,
                  std::vector<ordered_pair> *results,
                  const ckdtreenode *node1, const ckdtreenode *node2,
                  RectRectDistanceTracker<MinMaxDist> *tracker)
{
    const ckdtreenode *lnode1;
    const ckdtreenode *lnode2;
    double d;
    ckdtree_intp_t i, j, min_j;

    if (tracker->min_distance > tracker->upper_bound * tracker->epsfac)
        return;
    else if (tracker->max_distance < tracker->upper_bound / tracker->epsfac)
        traverse_no_checking(self, results, node1, node2);
    else if (node1->split_dim == -1) { /* 1 is leaf node */
        lnode1 = node1;

        if (node2->split_dim == -1) {  /* 1 & 2 are leaves */
            lnode2 = node2;

            /* brute-force */
            const double p = tracker->p;
            const double tub = tracker->upper_bound;
            const double *data = self->raw_data;
            const double epsfac = tracker->epsfac;
            const ckdtree_intp_t *indices = self->raw_indices;
            const ckdtree_intp_t m = self->m;
            const ckdtree_intp_t start1 = lnode1->start_idx;
            const ckdtree_intp_t start2 = lnode2->start_idx;
            const ckdtree_intp_t end1 = lnode1->end_idx;
            const ckdtree_intp_t end2 = lnode2->end_idx;


            for(i = start1; i < end1; ++i) {

                /* Special care here to avoid duplicate pairs */
                if (node1 == node2)
                    min_j = i + 1;
                else
                    min_j = start2;

                for (j = min_j; j < end2; ++j) {

                    d = MinMaxDist::point_point_p(
                            self,
                            data + indices[i] * m,
                            data + indices[j] * m,
                            p, m, tub);

                    if (d <= tub/epsfac)
                        add_ordered_pair(results, indices[i], indices[j]);
                }
            }
        }
        else {  /* 1 is a leaf node, 2 is inner node */
            tracker->push_less_of(2, node2);
            traverse_checking(self, results, node1, node2->less, tracker);
            tracker->pop();

            tracker->push_greater_of(2, node2);
            traverse_checking(self, results, node1, node2->greater, tracker);
            tracker->pop();
        }
    }
    else {  /* 1 is an inner node */
        if (node2->split_dim == -1) { /* 1 is an inner node, 2 is a leaf node */
            tracker->push_less_of(1, node1);
            traverse_checking(self, results, node1->less, node2, tracker);
            tracker->pop();

            tracker->push_greater_of(1, node1);
            traverse_checking(self, results, node1->greater, node2, tracker);
            tracker->pop();
        }
        else { /* 1 and 2 are inner nodes */
            tracker->push_less_of(1, node1);
            tracker->push_less_of(2, node2);
            traverse_checking(self, results, node1->less, node2->less, tracker);
            tracker->pop();

            tracker->push_greater_of(2, node2);
            traverse_checking(self, results, node1->less, node2->greater,
                tracker);
            tracker->pop();
            tracker->pop();

            tracker->push_greater_of(1, node1);
            if (node1 != node2) {
                /*
                 * Avoid traversing (node1->less, node2->greater) and
                 * (node1->greater, node2->less) (it's the same node pair
                 * twice over, which is the source of the complication in
                 * the original KDTree.query_pairs)
                 */
                tracker->push_less_of(2, node2);
                traverse_checking(self, results, node1->greater, node2->less,
                    tracker);
                tracker->pop();
            }
            tracker->push_greater_of(2, node2);
            traverse_checking(self, results, node1->greater, node2->greater,
                tracker);
            tracker->pop();
            tracker->pop();
        }
    }
}


#include <iostream>

int
query_pairs(const ckdtree *self,
            const double r, const double p, const double eps,
            std::vector<ordered_pair> *results)
{

#define HANDLE(cond, kls) \
    if(cond) { \
        RectRectDistanceTracker<kls> tracker(self, r1, r2, p, eps, r);\
        traverse_checking(self, results, self->ctree, self->ctree, \
            &tracker); \
    } else

    Rectangle r1(self->m, self->raw_mins, self->raw_maxes);
    Rectangle r2(self->m, self->raw_mins, self->raw_maxes);

    if (self->raw_boxsize_data == NULL) {
        HANDLE(p == 2, MinkowskiDistP2)
        HANDLE(p == 1, MinkowskiDistP1)
        HANDLE(std::isinf(p), MinkowskiDistPinf)
        HANDLE(1, MinkowskiDistPp)
        {}
    } else {
        HANDLE(p == 2, BoxMinkowskiDistP2)
        HANDLE(p == 1, BoxMinkowskiDistP1)
        HANDLE(std::isinf(p), BoxMinkowskiDistPinf)
        HANDLE(1, BoxMinkowskiDistPp)
        {}
    }

    return 0;
}


// Private experimental resumable traversal. Each frame owns the tracker
// pushes made on entry. A leaf cursor
// is retained across calls, so a single leaf pair can span many chunks.
struct query_pairs_stream_state {
    virtual ~query_pairs_stream_state() = default;
    virtual ckdtree_intp_t fill(ckdtree_intp_t *out,
                              ckdtree_intp_t capacity) = 0;
};

template <typename MinMaxDist>
struct query_pairs_stream_impl final : query_pairs_stream_state {
    struct Frame {
        const ckdtreenode *a, *b;
        int pushes;
        bool bulk;
        int stage = -1;
        ckdtree_intp_t i = 0, j = 0;
        Frame(const ckdtreenode *a, const ckdtreenode *b,
              int pushes, bool bulk)
            : a(a), b(b), pushes(pushes), bulk(bulk) {}
    };

    const ckdtree *tree;
    RectRectDistanceTracker<MinMaxDist> tracker;
    std::vector<Frame> frames;

    query_pairs_stream_impl(const ckdtree *tree, double r, double p, double eps)
        : tree(tree),
          tracker(tree, Rectangle(tree->m, tree->raw_mins, tree->raw_maxes),
                        Rectangle(tree->m, tree->raw_mins, tree->raw_maxes),
                        p, eps, r)
    {
        frames.emplace_back(tree->ctree, tree->ctree, 0, false);
    }

    void pop_frame()
    {
        int pushes = frames.back().pushes;
        frames.pop_back();
        while (pushes-- > 0)
            tracker.pop();
    }

    ckdtree_intp_t fill(ckdtree_intp_t *out, ckdtree_intp_t capacity) override
    {
        ckdtree_intp_t used = 0;
        const auto *indices = tree->raw_indices;
        const auto *data = tree->raw_data;
        const auto m = tree->m;
        while (used < capacity && !frames.empty()) {
            Frame &f = frames.back();
            const auto *a = f.a;
            const auto *b = f.b;
            const bool a_leaf = a->split_dim == -1;
            const bool b_leaf = b->split_dim == -1;

            if (f.stage == -1) {
                if (!f.bulk && tracker.min_distance > tracker.upper_bound * tracker.epsfac) {
                    pop_frame();
                    continue;
                }
                f.bulk = f.bulk || tracker.max_distance < tracker.upper_bound / tracker.epsfac;
                f.stage = 0;
                if (a_leaf && b_leaf) {
                    f.i = a->start_idx;
                    f.j = a == b ? f.i + 1 : b->start_idx;
                }
            }

            if (a_leaf && b_leaf) {
                while (f.i < a->end_idx && used < capacity) {
                    while (f.j < b->end_idx && used < capacity) {
                        const auto x = indices[f.i];
                        const auto y = indices[f.j++];
                        if (f.bulk || MinMaxDist::point_point_p(
                                tree, data + x*m, data + y*m, tracker.p, m,
                                tracker.upper_bound) <= tracker.upper_bound / tracker.epsfac) {
                            out[2*used] = x < y ? x : y;
                            out[2*used + 1] = x < y ? y : x;
                            ++used;
                        }
                    }
                    if (f.j >= b->end_idx) {
                        ++f.i;
                        f.j = a == b ? f.i + 1 : b->start_idx;
                    }
                }
                if (f.i >= a->end_idx)
                    pop_frame();
                continue;
            }

            // Follow the original checking traversal's child order. For
            // identical nodes the mirrored (greater, less) pair is skipped.
            const int n_children = (a_leaf || b_leaf) ? 2 : 4;
            if (f.stage >= n_children) {
                pop_frame();
                continue;
            }
            const int child = f.stage++;
            if (a == b && child == 2)
                continue;
            const bool bulk = f.bulk;
            int pushes = 0;
            const ckdtreenode *next_a = a, *next_b = b;
            if (!a_leaf) {
                const bool greater = b_leaf ? child == 1 : child >= 2;
                next_a = greater ? a->greater : a->less;
                if (!bulk) {
                    if (greater)
                        tracker.push_greater_of(1, a);
                    else
                        tracker.push_less_of(1, a);
                    ++pushes;
                }
            }
            if (!b_leaf) {
                const bool greater = child % 2 == 1;
                next_b = greater ? b->greater : b->less;
                if (!bulk) {
                    if (greater)
                        tracker.push_greater_of(2, b);
                    else
                        tracker.push_less_of(2, b);
                    ++pushes;
                }
            }
            frames.emplace_back(next_a, next_b, pushes, bulk);
        }
        return used;
    }
};

query_pairs_stream_state *
query_pairs_stream_create(const ckdtree *tree, double r, double p, double eps)
{
    if (tree->raw_boxsize_data == NULL) {
        if (p == 2.)
            return new query_pairs_stream_impl<MinkowskiDistP2>(tree, r, p, eps);
        if (p == 1.)
            return new query_pairs_stream_impl<MinkowskiDistP1>(tree, r, p, eps);
        if (std::isinf(p))
            return new query_pairs_stream_impl<MinkowskiDistPinf>(tree, r, p, eps);
        return new query_pairs_stream_impl<MinkowskiDistPp>(tree, r, p, eps);
    }
    if (p == 2.)
        return new query_pairs_stream_impl<BoxMinkowskiDistP2>(tree, r, p, eps);
    if (p == 1.)
        return new query_pairs_stream_impl<BoxMinkowskiDistP1>(tree, r, p, eps);
    if (std::isinf(p))
        return new query_pairs_stream_impl<BoxMinkowskiDistPinf>(tree, r, p, eps);
    return new query_pairs_stream_impl<BoxMinkowskiDistPp>(tree, r, p, eps);
}

ckdtree_intp_t
query_pairs_stream_fill(query_pairs_stream_state *state,
                        ckdtree_intp_t *out, ckdtree_intp_t capacity)
{
    return state->fill(out, capacity);
}

void
query_pairs_stream_destroy(query_pairs_stream_state *state)
{
    delete state;
}
