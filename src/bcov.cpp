#include "bcov.hpp"
#include <sstream>

namespace bcov {

static StructuralCounters g_structural_counters{};
static bool g_structural_counters_enabled=true;
void reset_structural_counters(){ g_structural_counters = {}; }
StructuralCounters structural_counters(){ return g_structural_counters; }
void set_structural_counters_enabled(bool enabled){ g_structural_counters_enabled=enabled; }
bool structural_counters_enabled(){ return g_structural_counters_enabled; }

std::string to_string_i128(i128 x){
    if(x==0) return "0";
    bool neg=x<0; if(neg) x=-x;
    std::string s; while(x){ int d=int(x%10); s.push_back(char('0'+d)); x/=10; }
    if(neg) s.push_back('-'); std::reverse(s.begin(),s.end()); return s;
}
long double to_long_double(i128 x){ return static_cast<long double>(x); }

static inline i64 narrow64(i128 x){
#ifndef NDEBUG
    if(x > std::numeric_limits<i64>::max() || x < std::numeric_limits<i64>::min())
        throw std::overflow_error("64-bit moment overflow");
#endif
    return (i64)x;
}

static inline int choose_block_size(int epoch){
    int b=std::max(1,(int)std::ceil(std::sqrt((double)std::max(1,epoch))));
    if(BCOV_BLOCK_TARGET_CAP>0) b=std::min(b,BCOV_BLOCK_TARGET_CAP);
    return b;
}

Basis14::Vec Basis14::zero(){ return Vec{}; }
Basis14::Vec Basis14::phi(std::int64_t a,std::int64_t b,std::int64_t c){
    i128 aa=i128(a)*a, bb=i128(b)*b, cc=i128(c)*c; Vec v{};
    v.set(I_ONE,1); v.set(I_A,a); v.set(I_B,b); v.set(I_C,c);
    v.set(I_A2,aa); v.set(I_B2,bb); v.set(I_C2,cc);
    v.set(I_AB,i128(a)*b); v.set(I_AC,i128(a)*c); v.set(I_BC,i128(b)*c);
    v.set(I_A2B,aa*b); v.set(I_AB2,i128(a)*bb); v.set(I_ABC,i128(a)*b*c); v.set(I_A2B2,aa*bb);
    return v;
}
void Basis14::add_inplace(Vec& x,const Vec& y){ for(int i=0;i<D;++i) x.set(i,x.get(i)+y.get(i)); }
Basis14::Vec Basis14::translate(const Vec& v,std::int64_t da,std::int64_t db,std::int64_t dc){
    const i128 A=da,B=db,C=dc,A2=A*A,B2=B*B,C2=C*C; std::array<i128,D> o{};
    auto g=[&](int i)->i128{return v.get(i);};
    o[I_ONE]=g(I_ONE);
    o[I_A]=g(I_A)+A*g(I_ONE); o[I_B]=g(I_B)+B*g(I_ONE); o[I_C]=g(I_C)+C*g(I_ONE);
    o[I_A2]=g(I_A2)+2*A*g(I_A)+A2*g(I_ONE);
    o[I_B2]=g(I_B2)+2*B*g(I_B)+B2*g(I_ONE);
    o[I_C2]=g(I_C2)+2*C*g(I_C)+C2*g(I_ONE);
    o[I_AB]=g(I_AB)+B*g(I_A)+A*g(I_B)+A*B*g(I_ONE);
    o[I_AC]=g(I_AC)+C*g(I_A)+A*g(I_C)+A*C*g(I_ONE);
    o[I_BC]=g(I_BC)+C*g(I_B)+B*g(I_C)+B*C*g(I_ONE);
    o[I_A2B]=g(I_A2B)+B*g(I_A2)+2*A*g(I_AB)+2*A*B*g(I_A)+A2*g(I_B)+A2*B*g(I_ONE);
    o[I_AB2]=g(I_AB2)+A*g(I_B2)+2*B*g(I_AB)+2*A*B*g(I_B)+B2*g(I_A)+A*B2*g(I_ONE);
    o[I_ABC]=g(I_ABC)+A*g(I_BC)+B*g(I_AC)+C*g(I_AB)+A*B*g(I_C)+A*C*g(I_B)+B*C*g(I_A)+A*B*C*g(I_ONE);
    o[I_A2B2]=g(I_A2B2)+2*B*g(I_A2B)+B2*g(I_A2)+2*A*g(I_AB2)+4*A*B*g(I_AB)+2*A*B2*g(I_A)+A2*g(I_B2)+2*A2*B*g(I_B)+A2*B2*g(I_ONE);
    Vec out{}; for(int i=0;i<D;++i) out.set(i,o[i]); return out;
}

struct Fenwick {
    std::vector<int> bit; explicit Fenwick(int n):bit(n+1,0){}
    void add(int i,int d){ for(;i<(int)bit.size();i+=i&-i) bit[i]+=d; }
    int sum(int i) const { int s=0; for(;i>0;i-=i&-i) s+=bit[i]; return s; }
};

std::vector<Record> build_rank_records(const std::vector<std::tuple<int,double,double>>& raw){
    int n=(int)raw.size(); if(!n) return {};
    if(n>BCOV_NMAX_CERT) throw std::invalid_argument("wide crossover build exceeds certified N_max");
    std::vector<double> xs,ys; xs.reserve(n); ys.reserve(n);
    int maxrid=0; for(auto [rid,x,y]:raw){ xs.push_back(x); ys.push_back(y); maxrid=std::max(maxrid,rid); }
    std::sort(xs.begin(),xs.end()); std::sort(ys.begin(),ys.end());
    std::vector<std::uint16_t> A((std::size_t)maxrid+1),B((std::size_t)maxrid+1),C((std::size_t)maxrid+1);
    for(auto [rid,x,y]:raw){ A[rid]=(std::uint16_t)(std::upper_bound(xs.begin(),xs.end(),x)-xs.begin()); B[rid]=(std::uint16_t)(std::upper_bound(ys.begin(),ys.end(),y)-ys.begin()); }
    std::vector<double> yuniq=ys; yuniq.erase(std::unique(yuniq.begin(),yuniq.end()),yuniq.end());
    auto ord=raw;
    std::sort(ord.begin(),ord.end(),[](auto& p,auto& q){ if(std::get<1>(p)!=std::get<1>(q))return std::get<1>(p)<std::get<1>(q); if(std::get<2>(p)!=std::get<2>(q))return std::get<2>(p)<std::get<2>(q); return std::get<0>(p)<std::get<0>(q); });
    Fenwick fw((int)yuniq.size());
    for(int p=0;p<n;){ int q=p; double x0=std::get<1>(ord[p]); while(q<n&&std::get<1>(ord[q])==x0)++q;
        for(int i=p;i<q;++i){auto [rid,x,y]=ord[i]; int yr=(int)(std::lower_bound(yuniq.begin(),yuniq.end(),y)-yuniq.begin())+1; fw.add(yr,1);}
        for(int i=p;i<q;++i){auto [rid,x,y]=ord[i]; int yr=(int)(std::upper_bound(yuniq.begin(),yuniq.end(),y)-yuniq.begin()); C[rid]=(std::uint16_t)fw.sum(yr);} p=q; }
    std::vector<Record> out; out.reserve(n); for(auto [rid,x,y]:raw) out.push_back({(std::uint32_t)rid,x,y,A[rid],B[rid],C[rid]}); return out;
}

void YTree::apply(int i,int da,int db,int dc){
    if(i<0)return; auto& n=nodes_[(std::size_t)i]; n.sum=Basis14::translate(n.sum,da,db,dc);
    int na=(int)n.a+da, nb=(int)n.b+db, nc=(int)n.c+dc;
    if(na<0||nb<0||nc<0||na>65535||nb>65535||nc>65535) throw std::overflow_error("rank count out of compact range");
    n.a=(std::uint16_t)na; n.b=(std::uint16_t)nb; n.c=(std::uint16_t)nc;
    std::int64_t la=(std::int64_t)n.la+da, lb=(std::int64_t)n.lb+db, lc=(std::int64_t)n.lc+dc;
    if(std::llabs(la)>BCOV_NMAX_CERT || std::llabs(lb)>BCOV_NMAX_CERT || std::llabs(lc)>BCOV_NMAX_CERT)
        throw std::overflow_error("lazy tag exceeds certified N_max");
    n.la=(std::int32_t)la; n.lb=(std::int32_t)lb; n.lc=(std::int32_t)lc;
}
void YTree::push(int i){ if(i<0)return; auto& n=nodes_[(std::size_t)i]; if(n.la||n.lb||n.lc){ int da=n.la,db=n.lb,dc=n.lc; apply(n.left,da,db,dc); apply(n.right,da,db,dc); n.la=n.lb=n.lc=0; } }
void YTree::pull(int i){ if(i<0)return; auto& n=nodes_[(std::size_t)i]; n.sz=(std::int16_t)(1+sz(nodes_,n.left)+sz(nodes_,n.right)); n.sum=Basis14::phi(n.a,n.b,n.c); if(n.left>=0)Basis14::add_inplace(n.sum,nodes_[(std::size_t)n.left].sum); if(n.right>=0)Basis14::add_inplace(n.sum,nodes_[(std::size_t)n.right].sum); }
int YTree::build_rec(const std::vector<Record>& ysorted,int l,int r){ if(l>=r)return -1; int m=(l+r)/2; int idx=(int)nodes_.size(); if(idx>32760)throw std::overflow_error("block too large for compact node indices"); const auto& q=ysorted[(std::size_t)m]; Node n; n.x=q.x;n.y=q.y;n.rid=q.rid;n.a=q.a;n.b=q.b;n.c=q.c;n.sum=Basis14::phi(q.a,q.b,q.c); nodes_.push_back(n); int li=build_rec(ysorted,l,m),ri=build_rec(ysorted,m+1,r); nodes_[(std::size_t)idx].left=(std::int16_t)li; nodes_[(std::size_t)idx].right=(std::int16_t)ri; pull(idx); return idx; }
void YTree::rebuild(const std::vector<Record>& recs){ auto ys=recs; std::sort(ys.begin(),ys.end(),[](const Record&a,const Record&b){return a.y<b.y||(a.y==b.y&&a.rid<b.rid);}); nodes_.clear(); nodes_.reserve(ys.size()); root_=(std::int16_t)build_rec(ys,0,(int)ys.size()); }
void YTree::suffix_rec(int i,double y0,int da,int db,int dc){ if(i<0)return; push(i); auto& n=nodes_[(std::size_t)i]; if(n.y<y0){ suffix_rec(n.right,y0,da,db,dc); pull(i); return; } if(n.right>=0) apply(n.right,da,db,dc); int na=(int)n.a+da,nb=(int)n.b+db,nc=(int)n.c+dc; n.a=(std::uint16_t)na;n.b=(std::uint16_t)nb;n.c=(std::uint16_t)nc; suffix_rec(n.left,y0,da,db,dc); pull(i); }
int YTree::count_y_le_rec(int i,double y0){ if(i<0)return 0; push(i); auto& n=nodes_[(std::size_t)i]; if(n.y<=y0)return sz(nodes_,n.left)+1+count_y_le_rec(n.right,y0); return count_y_le_rec(n.left,y0); }
void YTree::collect_rec(int i,std::vector<Record>& out){ if(i<0)return; push(i); auto& n=nodes_[(std::size_t)i]; collect_rec(n.left,out); out.push_back({n.rid,n.x,n.y,n.a,n.b,n.c}); collect_rec(n.right,out); pull(i); }
std::vector<Record> YTree::materialize(){ std::vector<Record> out; out.reserve(size()); collect_rec(root_,out); return out; }

void Block::check_tag(std::int64_t x) const {
    if(std::llabs(x)>BCOV_NMAX_CERT) throw std::overflow_error("block lazy tag exceeds certified N_max");
}
Basis14::Vec Block::chunk_sum(int ck) const {
    Basis14::Vec out=Basis14::zero();
    int b=ck*CHUNK_SIZE, e=std::min((int)recs_.size(),b+CHUNK_SIZE);
    for(int i=b;i<e;++i) Basis14::add_inplace(out,Basis14::phi(recs_[(std::size_t)i].a,recs_[(std::size_t)i].b,recs_[(std::size_t)i].c));
    return out;
}
void Block::build_seg(int v,int l,int r){
    seg_[(std::size_t)v].la=seg_[(std::size_t)v].lb=seg_[(std::size_t)v].lc=0;
    if(r-l==1){ seg_[(std::size_t)v].sum=chunk_sum(l); return; }
    int m=(l+r)/2; build_seg(v*2,l,m); build_seg(v*2+1,m,r);
    seg_[(std::size_t)v].sum=seg_[(std::size_t)(v*2)].sum; Basis14::add_inplace(seg_[(std::size_t)v].sum,seg_[(std::size_t)(v*2+1)].sum);
}
void Block::apply_node(int v,int da,int db,int dc){
    auto& n=seg_[(std::size_t)v]; n.sum=Basis14::translate(n.sum,da,db,dc);
    std::int64_t a=(std::int64_t)n.la+da,b=(std::int64_t)n.lb+db,c=(std::int64_t)n.lc+dc;
    check_tag(a);check_tag(b);check_tag(c);n.la=(std::int32_t)a;n.lb=(std::int32_t)b;n.lc=(std::int32_t)c;
}
void Block::push_node(int v){
    auto& n=seg_[(std::size_t)v]; if(!(n.la||n.lb||n.lc)) return;
    apply_node(v*2,n.la,n.lb,n.lc); apply_node(v*2+1,n.la,n.lb,n.lc); n.la=n.lb=n.lc=0;
}
void Block::pull_node(int v){
    auto& n=seg_[(std::size_t)v]; n.sum=seg_[(std::size_t)(v*2)].sum; Basis14::add_inplace(n.sum,seg_[(std::size_t)(v*2+1)].sum);
}
void Block::range_apply(int v,int l,int r,int ql,int qr,int da,int db,int dc){
    if(qr<=l||r<=ql) return; if(ql<=l&&r<=qr){apply_node(v,da,db,dc);return;}
    push_node(v);int m=(l+r)/2;range_apply(v*2,l,m,ql,qr,da,db,dc);range_apply(v*2+1,m,r,ql,qr,da,db,dc);pull_node(v);
}
void Block::reset_leaf_from_records(int v,int l,int r,int ck){
    if(r-l==1){ if(l!=ck) throw std::runtime_error("leaf mismatch"); auto& n=seg_[(std::size_t)v]; n.la=n.lb=n.lc=0;n.sum=chunk_sum(ck);return; }
    push_node(v);int m=(l+r)/2;if(ck<m)reset_leaf_from_records(v*2,l,m,ck);else reset_leaf_from_records(v*2+1,m,r,ck);pull_node(v);
}
void Block::materialize_leaf(int v,int l,int r,int ck){
    if(r-l==1){
        if(l!=ck) throw std::runtime_error("leaf mismatch"); auto& n=seg_[(std::size_t)v];
        if(n.la||n.lb||n.lc){int b=ck*CHUNK_SIZE,e=std::min((int)recs_.size(),b+CHUNK_SIZE);for(int i=b;i<e;++i){auto&r0=recs_[(std::size_t)i];int a=(int)r0.a+n.la,bv=(int)r0.b+n.lb,c=(int)r0.c+n.lc;if(a<0||bv<0||c<0||a>65535||bv>65535||c>65535)throw std::overflow_error("rank count out of compact range");r0.a=(std::uint16_t)a;r0.b=(std::uint16_t)bv;r0.c=(std::uint16_t)c;}n.la=n.lb=n.lc=0;n.sum=chunk_sum(ck);} return;
    }
    push_node(v);int m=(l+r)/2;if(ck<m)materialize_leaf(v*2,l,m,ck);else materialize_leaf(v*2+1,m,r,ck);pull_node(v);
}
void Block::materialize_all_rec(int v,int l,int r){
    if(r-l==1){auto& n=seg_[(std::size_t)v];if(n.la||n.lb||n.lc){int b=l*CHUNK_SIZE,e=std::min((int)recs_.size(),b+CHUNK_SIZE);for(int i=b;i<e;++i){auto&r0=recs_[(std::size_t)i];int a=(int)r0.a+n.la,bv=(int)r0.b+n.lb,c=(int)r0.c+n.lc;if(a<0||bv<0||c<0||a>65535||bv>65535||c>65535)throw std::overflow_error("rank count out of compact range");r0.a=(std::uint16_t)a;r0.b=(std::uint16_t)bv;r0.c=(std::uint16_t)c;}n.la=n.lb=n.lc=0;n.sum=chunk_sum(l);}return;}
    push_node(v);int m=(l+r)/2;materialize_all_rec(v*2,l,m);materialize_all_rec(v*2+1,m,r);pull_node(v);
}
void Block::rebuild(const std::vector<Record>& recs){
    recs_=recs;std::sort(recs_.begin(),recs_.end(),[](const Record&a,const Record&b){return a.y<b.y||(a.y==b.y&&a.rid<b.rid);});
    xorder_.clear();xorder_.reserve(recs_.size());for(std::size_t i=0;i<recs_.size();++i)xorder_.push_back((std::uint16_t)i);
    std::sort(xorder_.begin(),xorder_.end(),[&](auto ia,auto ib){const auto&A=recs_[ia];const auto&B=recs_[ib];return A.x<B.x||(A.x==B.x&&A.rid<B.rid);});
    if(!xorder_.empty()){minx=recs_[xorder_.front()].x;maxx=recs_[xorder_.back()].x;}
    nchunks_=(int)((recs_.size()+CHUNK_SIZE-1)/CHUNK_SIZE);seg_.assign((std::size_t)std::max(2,4*nchunks_+4),AggregateNode{});if(nchunks_)build_seg(1,0,nchunks_);
}
int Block::count_y_le(double y0) const {return (int)(std::upper_bound(recs_.begin(),recs_.end(),y0,[](double y,const Record&r){return y<r.y;})-recs_.begin());}
void Block::y_suffix(double y0,int da,int db,int dc){
    auto it=std::lower_bound(recs_.begin(),recs_.end(),y0,[](const Record&r,double y){return r.y<y;});int p=(int)(it-recs_.begin());if(p>=size())return;int ck=p/CHUNK_SIZE,cb=ck*CHUNK_SIZE;
    if(p==cb) range_apply(1,0,nchunks_,ck,nchunks_,da,db,dc);
    else {
        materialize_leaf(1,0,nchunks_,ck);int ce=std::min(size(),cb+CHUNK_SIZE);for(int i=p;i<ce;++i){auto&r=recs_[(std::size_t)i];r.a=(std::uint16_t)((int)r.a+da);r.b=(std::uint16_t)((int)r.b+db);r.c=(std::uint16_t)((int)r.c+dc);}reset_leaf_from_records(1,0,nchunks_,ck);if(ck+1<nchunks_)range_apply(1,0,nchunks_,ck+1,nchunks_,da,db,dc);
    }
}
std::vector<Record> Block::materialize(){if(nchunks_)materialize_all_rec(1,0,nchunks_);return recs_;}
int Block::count_x_le(double x0) const {int lo=0,hi=(int)xorder_.size();while(lo<hi){int m=(lo+hi)/2;if(recs_[xorder_[(std::size_t)m]].x<=x0)lo=m+1;else hi=m;}return lo;}
int Block::count_xy_le_boundary(double x0,double y0) const {int ans=0;for(auto idx:xorder_){const auto&r=recs_[idx];if(r.x>x0)break;if(r.y<=y0)++ans;}return ans;}
void Block::explicit_update(double x0,std::optional<double> ythr,int da,int db,int dc){
    if(nchunks_)materialize_all_rec(1,0,nchunks_);for(auto&r:recs_)if(r.x>=x0&&(!ythr||r.y>=*ythr)){r.a=(std::uint16_t)((int)r.a+da);r.b=(std::uint16_t)((int)r.b+db);r.c=(std::uint16_t)((int)r.c+dc);}if(nchunks_)build_seg(1,0,nchunks_);
}
void Block::insert_boundary_update(double x0,double y0,const Record& q){auto v=materialize();for(auto&r:v){bool ax=r.x>=x0,by=r.y>=y0;if(ax)++r.a;if(by)++r.b;if(ax&&by)++r.c;}v.push_back(q);rebuild(v);}

std::uint16_t RankLayer::alloc_block_id(Block* b){ std::uint16_t id; if(!free_block_ids_.empty()){id=free_block_ids_.back();free_block_ids_.pop_back();block_by_id_[id]=b;} else {if(block_by_id_.size()>=INVALID_BLOCK)throw std::overflow_error("too many blocks");id=(std::uint16_t)block_by_id_.size();block_by_id_.push_back(b);} b->stable_id_=id;return id; }
void RankLayer::release_block_id(Block* b){ if(!b)return;auto id=b->stable_id_;if(id!=INVALID_BLOCK&&id<block_by_id_.size()){block_by_id_[id]=nullptr;free_block_ids_.push_back(id);}b->stable_id_=INVALID_BLOCK; }
std::unique_ptr<Block> RankLayer::make_block(const std::vector<Record>& recs){ auto b=std::make_unique<Block>(recs);alloc_block_id(b.get());return b; }
void RankLayer::refresh_positions(std::size_t start){ for(std::size_t i=start;i<blocks_.size();++i)blocks_[i]->pos_=(std::uint16_t)i; }
void RankLayer::set_idblock(Block* b){ b->for_each_rid([&](int rid){if(rid>=(int)idblock_.size())idblock_.resize((std::size_t)rid+1,INVALID_BLOCK);idblock_[(std::size_t)rid]=b->stable_id_;}); }
std::array<i128,3> RankLayer::extract_qru(const Basis14::Vec& v){
    return {i128(v.get(Basis14::I_C2)),i128(v.get(Basis14::I_ABC)),i128(v.get(Basis14::I_A2B2))};
}
void RankLayer::adjust_cache(const Basis14::Vec& before,const Basis14::Vec& after){
    auto a=extract_qru(before), b=extract_qru(after);
    for(int k=0;k<3;++k) qru_cache_[(std::size_t)k]+=b[(std::size_t)k]-a[(std::size_t)k];
}

RankLayer::RankLayer(const std::vector<std::tuple<int,double,double>>& raw){ auto recs=build_rank_records(raw); epoch_=std::max(1,(int)recs.size()); B_=choose_block_size(epoch_); build_blocks(std::move(recs)); }
int RankLayer::size() const { int s=0;for(auto&b:blocks_)s+=b->size();return s; }
void RankLayer::build_blocks(std::vector<Record> recs){
    std::sort(recs.begin(),recs.end(),[](const Record&a,const Record&b){return a.x<b.x||(a.x==b.x&&a.rid<b.rid);});
    blocks_.clear(); block_by_id_.clear(); free_block_ids_.clear(); std::fill(idblock_.begin(),idblock_.end(),INVALID_BLOCK);
    qru_cache_={0,0,0};
    for(int i=0;i<(int)recs.size();i+=B_){
        int j=std::min((int)recs.size(),i+B_); std::vector<Record> part(recs.begin()+i,recs.begin()+j);
        auto b=make_block(part); auto q=extract_qru(b->total()); for(int z=0;z<3;++z)qru_cache_[z]+=q[z];
        blocks_.push_back(std::move(b)); set_idblock(blocks_.back().get());
    }
    refresh_positions();
}
void RankLayer::epoch_rebuild_if_needed(){ int m=size();if(m==0){blocks_.clear();block_by_id_.clear();free_block_ids_.clear();epoch_=1;B_=1;return;} if(m>2*epoch_||2*m<epoch_){if(g_structural_counters_enabled) ++g_structural_counters.epoch_rebuilds;std::vector<Record> all;all.reserve(m);for(auto&b:blocks_){auto v=b->materialize();all.insert(all.end(),v.begin(),v.end());}epoch_=m;B_=choose_block_size(m);build_blocks(std::move(all));} }
int RankLayer::count_x_le(double x0) const {int ans=0;for(auto&bp:blocks_){auto&b=*bp;if(b.maxx<=x0)ans+=b.size();else if(b.minx>x0)break;else{ans+=b.count_x_le(x0);break;}}return ans;}
int RankLayer::count_y_le(double y0){int ans=0;for(auto&b:blocks_)ans+=b->count_y_le(y0);return ans;}
int RankLayer::count_xy_le(double x0,double y0){int ans=0;for(auto&bp:blocks_){auto&b=*bp;if(b.maxx<=x0)ans+=b.count_y_le(y0);else if(b.minx>x0)break;else{ans+=b.count_xy_le_boundary(x0,y0);break;}}return ans;}
void RankLayer::x_suffix(double x0,int da,int db,int dc,std::optional<double> ythr){
    for(auto&bp:blocks_){auto&b=*bp;if(b.maxx<x0)continue; auto before=b.total();
        if(b.minx>=x0){if(ythr)b.y_suffix(*ythr,da,db,dc);else b.apply_all(da,db,dc);}else{b.explicit_update(x0,ythr,da,db,dc);set_idblock(&b);} adjust_cache(before,b.total());}
}
void RankLayer::y_suffix(double y0,int da,int db,int dc){for(auto&b:blocks_){auto before=b->total();b->y_suffix(y0,da,db,dc);adjust_cache(before,b->total());}}
void RankLayer::split_if_needed(std::size_t k){if(k>=blocks_.size()||blocks_[k]->size()<=2*B_)return;if(g_structural_counters_enabled) ++g_structural_counters.splits;auto recs=blocks_[k]->materialize();std::sort(recs.begin(),recs.end(),[](const Record&a,const Record&b){return a.x<b.x||(a.x==b.x&&a.rid<b.rid);});int mid=(int)recs.size()/2;release_block_id(blocks_[k].get());blocks_.erase(blocks_.begin()+k);std::vector<Record>a(recs.begin(),recs.begin()+mid),b(recs.begin()+mid,recs.end());auto b1=make_block(a),b2=make_block(b);blocks_.insert(blocks_.begin()+k,std::move(b2));blocks_.insert(blocks_.begin()+k,std::move(b1));set_idblock(blocks_[k].get());set_idblock(blocks_[k+1].get());refresh_positions(k);}
void RankLayer::merge_if_needed(std::size_t k){if(blocks_.empty()||k>=blocks_.size())return;if(blocks_.size()==1)return;if(blocks_[k]->size()>=std::max(1,B_/2))return;if(g_structural_counters_enabled) ++g_structural_counters.merges;std::size_t j=k>0?k-1:k+1,lo=std::min(k,j),hi=std::max(k,j);auto a=blocks_[lo]->materialize(),b=blocks_[hi]->materialize();a.insert(a.end(),b.begin(),b.end());std::sort(a.begin(),a.end(),[](const Record&p,const Record&q){return p.x<q.x||(p.x==q.x&&p.rid<q.rid);});release_block_id(blocks_[lo].get());release_block_id(blocks_[hi].get());blocks_.erase(blocks_.begin()+lo,blocks_.begin()+hi+1);if((int)a.size()<=2*B_){auto nb=make_block(a);blocks_.insert(blocks_.begin()+lo,std::move(nb));set_idblock(blocks_[lo].get());}else{int mid=(int)a.size()/2;std::vector<Record>a1(a.begin(),a.begin()+mid),a2(a.begin()+mid,a.end());auto b1=make_block(a1),b2=make_block(a2);blocks_.insert(blocks_.begin()+lo,std::move(b2));blocks_.insert(blocks_.begin()+lo,std::move(b1));set_idblock(blocks_[lo].get());set_idblock(blocks_[lo+1].get());}refresh_positions(lo);}
void RankLayer::insert(int rid,double x,double y){
    if(size()>=BCOV_NMAX_CERT)throw std::overflow_error("certified N_max exhausted");

    // Compute all three pre-insertion ranks in one block sweep.  y-counts are
    // reused for c on blocks lying fully to the left of x.
    int ax=0, by=0, cxy=0; bool xdone=false;
    for(auto& bp:blocks_){
        auto& b=*bp;
        int yle=b.count_y_le(y); by+=yle;
        if(xdone) continue;
        if(b.maxx<=x){ ax+=b.size(); cxy+=yle; continue; }
        if(b.minx>x){ xdone=true; continue; }
        ax+=b.count_x_le(x); cxy+=b.count_xy_le_boundary(x,y); xdone=true;
    }
    int aq=1+ax,bq=1+by,cq=1+cxy;
    Record q{(std::uint32_t)rid,x,y,(std::uint16_t)aq,(std::uint16_t)bq,(std::uint16_t)cq};
    if(rid>=(int)idblock_.size())idblock_.resize((std::size_t)rid+1,INVALID_BLOCK);

    if(blocks_.empty()){
        auto nb=make_block(std::vector<Record>{q}); auto qq=extract_qru(nb->total()); for(int z=0;z<3;++z)qru_cache_[z]+=qq[z];
        blocks_.push_back(std::move(nb)); set_idblock(blocks_.back().get()); refresh_positions();
        epoch_rebuild_if_needed(); return;
    }

    // Pick the block that contains x, or the closest endpoint block when x is
    // in a gap/outside the current range.  This is also the only block rebuilt.
    std::size_t k=0; while(k<blocks_.size() && blocks_[k]->maxx<x) ++k; if(k==blocks_.size()) --k;

    for(std::size_t i=0;i<blocks_.size();++i){
        auto& b=*blocks_[i]; auto before=b.total();
        if(i==k){
            b.insert_boundary_update(x,y,q);
            set_idblock(&b);
        }else if(b.maxx<x){
            // x-left: only the b-counter changes on the y suffix.
            b.y_suffix(y,0,1,0);
        }else{
            // x-right: a changes everywhere; on the y suffix b and c change too.
            b.apply_all(1,0,0);
            b.y_suffix(y,0,1,1);
        }
        adjust_cache(before,b.total());
    }
    split_if_needed(k);
    epoch_rebuild_if_needed();
}

void RankLayer::erase(int rid){
    if(rid<0||rid>=(int)idblock_.size()||idblock_[(std::size_t)rid]==INVALID_BLOCK)throw std::invalid_argument("rid not in layer");
    auto bid=idblock_[(std::size_t)rid];Block*bp=bid<block_by_id_.size()?block_by_id_[bid]:nullptr;if(!bp)throw std::runtime_error("block map corrupt");
    std::size_t k=bp->pos_; auto before=bp->total(); auto recs=bp->materialize(); auto it=std::find_if(recs.begin(),recs.end(),[&](const Record&r){return (int)r.rid==rid;});if(it==recs.end())throw std::runtime_error("rid missing");
    Record q=*it; recs.erase(it); idblock_[(std::size_t)rid]=INVALID_BLOCK;
    if(recs.empty()){ Basis14::Vec zero=Basis14::zero(); adjust_cache(before,zero); release_block_id(bp);blocks_.erase(blocks_.begin()+k);refresh_positions(k);if(k>0)--k; }
    else { bp->rebuild(recs); adjust_cache(before,bp->total()); set_idblock(bp); }
    if(!blocks_.empty()){x_suffix(q.x,-1,0,0);y_suffix(q.y,0,-1,0);x_suffix(q.x,0,0,-1,q.y);merge_if_needed(std::min(k,blocks_.size()-1));}
    epoch_rebuild_if_needed();
}
std::array<i128,3> RankLayer::qru() const { return qru_cache_; }
std::vector<Record> RankLayer::materialized_records(){std::vector<Record>all;for(auto&b:blocks_){auto v=b->materialize();all.insert(all.end(),v.begin(),v.end());b->rebuild(v);}return all;}
void RankLayer::validate(){std::vector<std::tuple<int,double,double>>raw;std::vector<Record>got;for(auto&b:blocks_){auto v=b->materialize();for(auto&r:v){raw.push_back({(int)r.rid,r.x,r.y});got.push_back(r);}b->rebuild(v);}auto want=build_rank_records(raw);auto key=[](const Record&r){return std::tuple<std::uint32_t,double,double,std::uint16_t,std::uint16_t,std::uint16_t>{r.rid,r.x,r.y,r.a,r.b,r.c};};std::sort(got.begin(),got.end(),[&](auto&a,auto&b){return key(a)<key(b);});std::sort(want.begin(),want.end(),[&](auto&a,auto&b){return key(a)<key(b);});if(got.size()!=want.size())throw std::runtime_error("validate size mismatch");for(size_t i=0;i<got.size();++i)if(key(got[i])!=key(want[i]))throw std::runtime_error("rank layer validation failed");}

DynamicBCov DynamicBCov::from_matrices(const std::vector<std::vector<double>>&DX,const std::vector<std::vector<double>>&DY){
    int n=(int)DX.size();if((int)DY.size()!=n)throw std::invalid_argument("size mismatch");if(n>BCOV_NMAX_CERT)throw std::invalid_argument("initial sample exceeds certified N_max");DynamicBCov d;d.layers_.resize(n);d.active_.assign(n,1);d.next_id_=n;d.active_count_=n;
    for(int i=0;i<n;++i){std::vector<std::tuple<int,double,double>>raw;raw.reserve(n);for(int j=0;j<n;++j)raw.push_back({j,DX[i][j],DY[i][j]});d.layers_[i]=std::make_unique<RankLayer>(raw);auto q=d.layers_[i]->qru();for(int z=0;z<3;++z)d.global_qru_[z]+=q[z];}return d;
}
DynamicBCov DynamicBCov::from_observations(const std::vector<Observation>&obs){
    int n=(int)obs.size();if(n>BCOV_NMAX_CERT)throw std::invalid_argument("initial sample exceeds certified N_max");DynamicBCov d;d.layers_.resize(n);d.active_.assign(n,1);d.next_id_=n;d.active_count_=n;std::vector<std::tuple<int,double,double>>raw;raw.reserve(n);
    for(int i=0;i<n;++i){raw.clear();for(int j=0;j<n;++j){double dx=i==j?0.0:sqeuclidean(obs[i].x,obs[j].x);double dy=i==j?0.0:sqeuclidean(obs[i].y,obs[j].y);raw.push_back({j,dx,dy});}d.layers_[i]=std::make_unique<RankLayer>(raw);auto q=d.layers_[i]->qru();for(int z=0;z<3;++z)d.global_qru_[z]+=q[z];}return d;
}
int DynamicBCov::n() const{return active_count_;}
std::vector<int> DynamicBCov::ids() const{std::vector<int>v;v.reserve(active_count_);for(int i=0;i<(int)active_.size();++i)if(active_[i])v.push_back(i);return v;}
int DynamicBCov::insert_row_dense(const std::vector<double>&rowx,const std::vector<double>&rowy,int new_id){
    auto old=ids();if(active_count_>=BCOV_NMAX_CERT)throw std::overflow_error("insertion would exceed certified N_max");if(new_id<0)new_id=next_id_++;else next_id_=std::max(next_id_,new_id+1);if(new_id>=(int)layers_.size()){layers_.resize((std::size_t)new_id+1);active_.resize((std::size_t)new_id+1,0);}if(active_[new_id])throw std::invalid_argument("id active");if(rowx.size()<layers_.size()-1||rowy.size()<layers_.size()-1)throw std::invalid_argument("dense row too short");
    for(int rid:old){auto before=layers_[rid]->qru();layers_[rid]->insert(new_id,rowx[(std::size_t)rid],rowy[(std::size_t)rid]);auto after=layers_[rid]->qru();for(int z=0;z<3;++z)global_qru_[z]+=after[z]-before[z];}
    std::vector<std::tuple<int,double,double>>raw;raw.reserve(old.size()+1);for(int rid:old)raw.push_back({rid,rowx[(std::size_t)rid],rowy[(std::size_t)rid]});raw.push_back({new_id,0,0});layers_[new_id]=std::make_unique<RankLayer>(raw);auto q=layers_[new_id]->qru();for(int z=0;z<3;++z)global_qru_[z]+=q[z];active_[new_id]=1;++active_count_;return new_id;
}
int DynamicBCov::insert_row(const std::unordered_map<int,double>&rowx,const std::unordered_map<int,double>&rowy,int new_id){auto old=ids();int maxid=std::max(next_id_,new_id<0?next_id_:new_id)+1;std::vector<double>x((std::size_t)maxid),y((std::size_t)maxid);for(int id:old){x[id]=rowx.at(id);y[id]=rowy.at(id);}return insert_row_dense(x,y,new_id);}
void DynamicBCov::erase(int rid){
    if(rid<0||rid>=(int)active_.size()||!active_[rid])throw std::invalid_argument("inactive id"); if(active_count_<=1) throw std::invalid_argument("cannot delete the last observation"); auto old=ids();
    auto doomed=layers_[rid]->qru();for(int z=0;z<3;++z)global_qru_[z]-=doomed[z];
    for(int c:old)if(c!=rid){auto before=layers_[c]->qru();layers_[c]->erase(rid);auto after=layers_[c]->qru();for(int z=0;z<3;++z)global_qru_[z]+=after[z]-before[z];}
    layers_[rid].reset();active_[rid]=0;--active_count_;
}
i128 DynamicBCov::numerator() const{i128 nn=active_count_;return nn*nn*global_qru_[0]-2*nn*global_qru_[1]+global_qru_[2];}
long double DynamicBCov::bcov_squared() const{int nn=active_count_;if(!nn)return 0;long double den=1;for(int i=0;i<6;++i)den*=nn;return to_long_double(numerator())/den;}
void DynamicBCov::validate_layers(){for(int i=0;i<(int)active_.size();++i)if(active_[i])layers_[i]->validate();}

double sqeuclidean(const std::vector<double>&a,const std::vector<double>&b){if(a.size()!=b.size())throw std::invalid_argument("dimension mismatch");double s=0;for(size_t i=0;i<a.size();++i){double d=a[i]-b[i];s+=d*d;}return s;}
std::pair<std::vector<std::vector<double>>,std::vector<std::vector<double>>> distance_matrices(const std::vector<Observation>&obs){int n=(int)obs.size();std::vector<std::vector<double>>DX(n,std::vector<double>(n)),DY(n,std::vector<double>(n));for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){DX[i][j]=DX[j][i]=sqeuclidean(obs[i].x,obs[j].x);DY[i][j]=DY[j][i]=sqeuclidean(obs[i].y,obs[j].y);}return {DX,DY};}
i128 static_bcov_numerator_from_matrices(const std::vector<std::vector<double>>&DX,const std::vector<std::vector<double>>&DY){int n=(int)DX.size();i128 total=0;for(int i=0;i<n;++i){std::vector<std::tuple<int,double,double>>raw;raw.reserve(n);for(int j=0;j<n;++j)raw.push_back({j,DX[i][j],DY[i][j]});auto recs=build_rank_records(raw);for(auto&r:recs){i128 t=i128(n)*r.c-i128(r.a)*r.b;total+=t*t;}}return total;}
i128 static_bcov_numerator(const std::vector<Observation>&obs){auto [DX,DY]=distance_matrices(obs);return static_bcov_numerator_from_matrices(DX,DY);}
std::vector<Observation> gen_dataset(const std::string&kind,int n,std::uint64_t seed,int dim){std::mt19937_64 rng(seed);std::normal_distribution<double>N(0,1);std::uniform_real_distribution<double>U(-2,2);std::vector<Observation>out;out.reserve(n);if(kind=="independent"){for(int i=0;i<n;++i){Observation o;for(int d=0;d<dim;++d){o.x.push_back(N(rng));o.y.push_back(N(rng));}out.push_back(std::move(o));}}else if(kind=="dependent"){for(int i=0;i<n;++i){Observation o;for(int d=0;d<dim;++d){double x=N(rng);o.x.push_back(x);o.y.push_back(x+0.15*N(rng));}out.push_back(std::move(o));}}else if(kind=="nonlinear"){for(int i=0;i<n;++i){double t=U(rng);out.push_back({{t},{t*t+0.05*N(rng)}});}}else if(kind=="ties"){std::uniform_int_distribution<int>I(0,7);for(int i=0;i<n;++i)out.push_back({{double(I(rng))},{double(I(rng))}});}else throw std::invalid_argument("unknown dataset");return out;}

} // namespace bcov
