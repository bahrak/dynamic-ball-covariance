#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace bcov {

using i128 = __int128_t;
using u128 = __uint128_t;
using i64 = std::int64_t;

std::string to_string_i128(i128 x);
long double to_long_double(i128 x);

struct StructuralCounters {
    std::uint64_t splits{0};
    std::uint64_t merges{0};
    std::uint64_t epoch_rebuilds{0};
};
void reset_structural_counters();
StructuralCounters structural_counters();
void set_structural_counters_enabled(bool enabled);
bool structural_counters_enabled();

struct Exp3 { int a,b,c; };

// Safe-width block/tree state for crossover experiments.
//
// Default profile (16K): N_max <= 16400 and block target B <= 127.  This
// keeps every persistent subtree at <=255 records, so even the degree-4
// a^2 b^2 subtree sum fits in uint64_t through an insertion from n=16384.
//
// Optional 32K profile (-DBCOV_PROFILE_32K): N_max <= 32768, normal sqrt
// blocks, and a uint128 degree-4 field.  Degree-0/1 sums use uint32_t and
// degree-2/3 sums use uint64_t in both profiles.  Translation arithmetic and
// all layer/global caches use signed 128-bit intermediates.
#ifdef BCOV_PROFILE_32K
inline constexpr int BCOV_NMAX_CERT = 32768;
inline constexpr int BCOV_BLOCK_TARGET_CAP = 0;
using MomentHigh = u128;
#else
inline constexpr int BCOV_NMAX_CERT = 16400;
inline constexpr int BCOV_BLOCK_TARGET_CAP = 127;
using MomentHigh = std::uint64_t;
#endif

struct Moment14 {
    std::array<std::uint32_t,4> small{};   // 1,a,b,c
    std::array<std::uint64_t,9> mid{};     // degree 2 and 3 moments
    MomentHigh high{0};                    // a^2 b^2
    i128 get(int i) const {
        if(i<4) return (i128)small[(std::size_t)i];
        if(i<13) return (i128)mid[(std::size_t)(i-4)];
        return (i128)high;
    }
    void set(int i,i128 x){
        if(x<0) throw std::overflow_error("negative moment");
        if(i<4){
            if((u128)x>std::numeric_limits<std::uint32_t>::max()) throw std::overflow_error("32-bit small moment overflow");
            small[(std::size_t)i]=(std::uint32_t)x;
        }else if(i<13){
            if((u128)x>std::numeric_limits<std::uint64_t>::max()) throw std::overflow_error("64-bit mid moment overflow");
            mid[(std::size_t)(i-4)]=(std::uint64_t)x;
        }else{
#ifdef BCOV_PROFILE_32K
            high=(u128)x;
#else
            if((u128)x>std::numeric_limits<std::uint64_t>::max()) throw std::overflow_error("64-bit degree-4 moment overflow");
            high=(std::uint64_t)x;
#endif
        }
    }
};

class Basis14 {
public:
    static constexpr int D = 14;
    using Vec = Moment14;
    static constexpr std::array<Exp3,D> exps = {{
        {0,0,0},{1,0,0},{0,1,0},{0,0,1},
        {2,0,0},{0,2,0},{0,0,2},{1,1,0},{1,0,1},{0,1,1},
        {2,1,0},{1,2,0},{1,1,1},{2,2,0}
    }};

    static constexpr int I_ONE=0,I_A=1,I_B=2,I_C=3,I_A2=4,I_B2=5,I_C2=6,
                         I_AB=7,I_AC=8,I_BC=9,I_A2B=10,I_AB2=11,I_ABC=12,I_A2B2=13;
    static Vec zero();
    static Vec phi(std::int64_t a,std::int64_t b,std::int64_t c);
    static void add_inplace(Vec& x,const Vec& y);
    static Vec translate(const Vec& v,std::int64_t da,std::int64_t db,std::int64_t dc);
};

struct Record {
    // Reordered to keep the per-pair payload at 24 bytes in the <=32K profile.
    double x{0}, y{0};
    std::uint16_t rid{0}, a{0}, b{0}, c{0};
    Record() = default;
    Record(std::uint32_t rid_, double x_, double y_, std::uint16_t a_, std::uint16_t b_, std::uint16_t c_)
        : x(x_), y(y_), rid((std::uint16_t)rid_), a(a_), b(b_), c(c_) {
        if (rid_ > std::numeric_limits<std::uint16_t>::max()) throw std::overflow_error("record id overflow");
    }
};

std::vector<Record> build_rank_records(const std::vector<std::tuple<int,double,double>>& raw);

// Compact balanced y-BST.  Unlike the original treap it uses one contiguous
// vector allocation per x-block, no per-record new/delete, and no priorities.
class YTree {
public:
    struct Node {
        Basis14::Vec sum{};          // dominant per-node field
        double x{0}, y{0};
        std::uint32_t rid{0};
        std::uint16_t a{0}, b{0}, c{0};
        std::int32_t la{0}, lb{0}, lc{0};
        std::int16_t left{-1}, right{-1}, sz{1};
    };
private:
    std::vector<Node> nodes_;
    std::int16_t root_{-1};

    static int sz(const std::vector<Node>& v,int i){ return i<0?0:v[(std::size_t)i].sz; }
    void apply(int i,int da,int db,int dc);
    void push(int i);
    void pull(int i);
    int build_rec(const std::vector<Record>& ysorted,int l,int r);
    void suffix_rec(int i,double y0,int da,int db,int dc);
    int count_y_le_rec(int i,double y0);
    void collect_rec(int i,std::vector<Record>& out);
public:
    YTree()=default;
    explicit YTree(const std::vector<Record>& recs){ rebuild(recs); }
    void rebuild(const std::vector<Record>& recs);
    void apply_all(int da,int db,int dc){ if(root_>=0) apply(root_,da,db,dc); }
    void y_suffix(double y0,int da,int db,int dc){ if(root_>=0) suffix_rec(root_,y0,da,db,dc); }
    int count_y_le(double y0){ return root_<0?0:count_y_le_rec(root_,y0); }
    std::vector<Record> materialize();
    Basis14::Vec total() const { return root_<0?Basis14::zero():nodes_[(std::size_t)root_].sum; }
    int size() const { return root_<0?0:nodes_[(std::size_t)root_].sz; }
    const std::vector<Node>& nodes() const { return nodes_; }
};

class Block {
public:
#ifndef BCOV_CHUNK_SIZE
#define BCOV_CHUNK_SIZE 16
#endif
    static constexpr int CHUNK_SIZE = BCOV_CHUNK_SIZE;
    struct AggregateNode {
        Basis14::Vec sum{};
        std::int32_t la{0}, lb{0}, lc{0};
    };
private:
    // Raw records are immutable in y-order except for the rank counters.  A
    // lazy segment tree is built over groups of CHUNK_SIZE consecutive records.
    // Thus only O(B/CHUNK_SIZE) nodes carry 14-moment aggregates instead of
    // one aggregate per radius record.
    std::vector<Record> recs_;
    std::vector<std::uint16_t> xorder_;
    std::vector<AggregateNode> seg_;  // 1-indexed recursive tree over chunks
    int nchunks_{0};
    std::uint16_t stable_id_{std::numeric_limits<std::uint16_t>::max()};
    std::uint16_t pos_{0};
    friend class RankLayer;

    void check_tag(std::int64_t x) const;
    Basis14::Vec chunk_sum(int ck) const;
    void build_seg(int v,int l,int r);
    void apply_node(int v,int da,int db,int dc);
    void push_node(int v);
    void pull_node(int v);
    void range_apply(int v,int l,int r,int ql,int qr,int da,int db,int dc);
    void materialize_leaf(int v,int l,int r,int ck);
    void materialize_all_rec(int v,int l,int r);
    void reset_leaf_from_records(int v,int l,int r,int ck);
public:
    double minx{0}, maxx{0};
    Block()=default;
    explicit Block(const std::vector<Record>& recs){ rebuild(recs); }
    void rebuild(const std::vector<Record>& recs);
    int size() const { return (int)recs_.size(); }
    bool empty() const { return recs_.empty(); }
    int count_y_le(double y) const;
    void apply_all(int da,int db,int dc){ if(nchunks_) apply_node(1,da,db,dc); }
    void y_suffix(double y,int da,int db,int dc);
    std::vector<Record> materialize();
    Basis14::Vec total() const { return nchunks_?seg_[1].sum:Basis14::zero(); }
    void explicit_update(double x0,std::optional<double> ythr,int da,int db,int dc);
    void insert_boundary_update(double x0,double y0,const Record& q);
    int count_x_le(double x0) const;
    int count_xy_le_boundary(double x0,double y0) const;
    template<class F> void for_each_rid(F&& f) const { for(const auto& r:recs_) f((int)r.rid); }
    static constexpr std::size_t aggregate_node_bytes(){ return sizeof(AggregateNode); }
};

class RankLayer {
    static constexpr std::uint16_t INVALID_BLOCK=std::numeric_limits<std::uint16_t>::max();
    std::vector<std::unique_ptr<Block>> blocks_;
    std::vector<Block*> block_by_id_;
    std::vector<std::uint16_t> free_block_ids_;
    std::vector<std::uint16_t> idblock_;
    int epoch_{1};
    int B_{1};
    std::array<i128,3> qru_cache_{{0,0,0}};

    static std::array<i128,3> extract_qru(const Basis14::Vec& v);
    void adjust_cache(const Basis14::Vec& before,const Basis14::Vec& after);

    std::uint16_t alloc_block_id(Block* b);
    void release_block_id(Block* b);
    std::unique_ptr<Block> make_block(const std::vector<Record>& recs);
    void refresh_positions(std::size_t start=0);
    void set_idblock(Block* b);
    void build_blocks(std::vector<Record> recs);
    void epoch_rebuild_if_needed();
    void split_if_needed(std::size_t k);
    void merge_if_needed(std::size_t k);
    void x_suffix(double x0,int da,int db,int dc,std::optional<double> ythr=std::nullopt);
    void y_suffix(double y0,int da,int db,int dc);

public:
    RankLayer()=default;
    explicit RankLayer(const std::vector<std::tuple<int,double,double>>& raw);
    int size() const;
    int count_x_le(double x0) const;
    int count_y_le(double y0);
    int count_xy_le(double x0,double y0);
    void insert(int rid,double x,double y);
    void erase(int rid);
    std::array<i128,3> qru() const;
    std::vector<Record> materialized_records();
    void validate();
};

class DynamicBCov {
    std::vector<std::unique_ptr<RankLayer>> layers_;
    std::vector<char> active_;
    int next_id_{0};
    int active_count_{0};
    std::array<i128,3> global_qru_{{0,0,0}};
public:
    DynamicBCov()=default;
    static DynamicBCov from_matrices(const std::vector<std::vector<double>>& DX,
                                     const std::vector<std::vector<double>>& DY);
    static DynamicBCov from_observations(const std::vector<struct Observation>& obs);
    int n() const;
    std::vector<int> ids() const;
    int insert_row_dense(const std::vector<double>& rowx,const std::vector<double>& rowy,int new_id=-1);
    int insert_row(const std::unordered_map<int,double>& rowx,
                   const std::unordered_map<int,double>& rowy,int new_id=-1);
    void erase(int rid);
    i128 numerator() const;
    long double bcov_squared() const;
    void validate_layers();
};

struct Observation {
    std::vector<double> x;
    std::vector<double> y;
};

double sqeuclidean(const std::vector<double>& a,const std::vector<double>& b);
std::pair<std::vector<std::vector<double>>,std::vector<std::vector<double>>>
distance_matrices(const std::vector<Observation>& obs);

i128 static_bcov_numerator_from_matrices(const std::vector<std::vector<double>>& DX,
                                         const std::vector<std::vector<double>>& DY);
i128 static_bcov_numerator(const std::vector<Observation>& obs);

std::vector<Observation> gen_dataset(const std::string& kind,int n,std::uint64_t seed,int dim=2);

} // namespace bcov
