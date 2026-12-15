#include "bcov.hpp"
#include "explicit_scan.hpp"
#include "mem_usage.hpp"
#include <algorithm>
#include <chrono>
#include <deque>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <sys/resource.h>
#include <unistd.h>

using namespace bcov;
using Clock=std::chrono::steady_clock;

static double quantile(std::vector<double> v,double p){
    if(v.empty()) return 0;
    std::sort(v.begin(),v.end()); double x=(v.size()-1)*p; std::size_t i=(std::size_t)x; double f=x-i;
    return i+1==v.size()?v[i]:v[i]*(1-f)+v[i+1]*f;
}
struct Args{
    std::string mode="sliding", method="dynamic", dataset="dependent", distance_mode="cached";
    int n=1024, ops=100;
    std::uint64_t seed=20261003;
    bool instrument=false;
};
static Args parse(int argc,char**argv){
    Args a;
    for(int i=1;i<argc;++i){ std::string s=argv[i]; auto need=[&](){ if(i+1>=argc) throw std::runtime_error("missing arg"); return std::string(argv[++i]); };
        if(s=="--mode")a.mode=need(); else if(s=="--method")a.method=need(); else if(s=="--dataset")a.dataset=need();
        else if(s=="--distance-mode")a.distance_mode=need(); else if(s=="--n")a.n=std::stoi(need()); else if(s=="--ops")a.ops=std::stoi(need());
        else if(s=="--seed")a.seed=std::stoull(need()); else if(s=="--instrument")a.instrument=std::stoi(need())!=0; else throw std::runtime_error("unknown arg "+s);
    }
    if(a.method!="dynamic"&&a.method!="incremental_scan")throw std::runtime_error("bad method");
    if(a.mode!="sliding"&&a.mode!="epoch")throw std::runtime_error("bad mode");
    if(a.distance_mode!="cached"&&a.distance_mode!="end_to_end")throw std::runtime_error("bad distance mode");
    if(a.n<2||a.n>BCOV_NMAX_CERT)throw std::runtime_error("n outside certified range");
    if(a.mode=="epoch" && 2*a.n+1>BCOV_NMAX_CERT)throw std::runtime_error("epoch wave would exceed certified N_max");
    return a;
}

template<class DS>
static void fill_row(const DS& ds,const std::vector<Observation>& by_id,const Observation& q,std::vector<double>& rx,std::vector<double>& ry){
    for(int id:ds.ids()){
        rx[(std::size_t)id]=sqeuclidean(by_id[(std::size_t)id].x,q.x);
        ry[(std::size_t)id]=sqeuclidean(by_id[(std::size_t)id].y,q.y);
    }
}

struct Summary{
    std::vector<double> lat;
    i128 checksum{0};
    double build_s{0};
};

template<class DS>
static Summary run_sliding(DS& ds,const Args& a,const std::vector<Observation>& init,const std::vector<Observation>& future){
    std::vector<Observation> by_id((std::size_t)a.n+(std::size_t)a.ops);
    std::deque<int> order;
    for(int i=0;i<a.n;++i){by_id[(std::size_t)i]=init[(std::size_t)i]; order.push_back(i);}
    int next=a.n;
    Summary out; out.lat.reserve((std::size_t)a.ops);
    for(int k=0;k<a.ops;++k){
        Observation q=future[(std::size_t)k]; int del=order.front(); order.pop_front(); by_id[(std::size_t)next]=q;
        std::vector<double> rx((std::size_t)a.n+(std::size_t)a.ops),ry(rx.size());
        if(a.distance_mode=="cached"){
            // Compute the row against the post-delete survivor set outside timing.
            // The deleted observation is excluded explicitly.
            for(int id:ds.ids()) if(id!=del){ rx[(std::size_t)id]=sqeuclidean(by_id[(std::size_t)id].x,q.x); ry[(std::size_t)id]=sqeuclidean(by_id[(std::size_t)id].y,q.y); }
        }
        auto t=Clock::now();
        ds.erase(del);
        if(a.distance_mode=="end_to_end") fill_row(ds,by_id,q,rx,ry);
        if constexpr (std::is_same_v<DS,DynamicBCov>) ds.insert_row_dense(rx,ry,next); else ds.insert_dense(rx,ry,next);
        out.lat.push_back(std::chrono::duration<double>(Clock::now()-t).count());
        order.push_back(next); ++next;
    }
    out.checksum=ds.numerator(); return out;
}

template<class DS>
static Summary run_epoch(DS& ds,const Args& a,const std::vector<Observation>& init,const std::vector<Observation>& future){
    int add=a.n+1;
    std::vector<Observation> by_id((std::size_t)a.n+(std::size_t)add);
    for(int i=0;i<a.n;++i)by_id[(std::size_t)i]=init[(std::size_t)i];
    int next=a.n; std::vector<int> inserted; inserted.reserve(add); Summary out; out.lat.reserve((std::size_t)2*add);
    for(int k=0;k<add;++k){
        Observation q=future[(std::size_t)k]; by_id[(std::size_t)next]=q;
        std::vector<double> rx((std::size_t)a.n+(std::size_t)add),ry(rx.size());
        if(a.distance_mode=="cached") fill_row(ds,by_id,q,rx,ry);
        auto t=Clock::now();
        if(a.distance_mode=="end_to_end") fill_row(ds,by_id,q,rx,ry);
        if constexpr (std::is_same_v<DS,DynamicBCov>) ds.insert_row_dense(rx,ry,next); else ds.insert_dense(rx,ry,next);
        out.lat.push_back(std::chrono::duration<double>(Clock::now()-t).count()); inserted.push_back(next); ++next;
    }
    for(auto it=inserted.rbegin();it!=inserted.rend();++it){ auto t=Clock::now(); ds.erase(*it); out.lat.push_back(std::chrono::duration<double>(Clock::now()-t).count()); }
    out.checksum=ds.numerator(); return out;
}

int main(int argc,char**argv){
    auto a=parse(argc,argv); set_structural_counters_enabled(a.instrument); reset_structural_counters();
    int future_n=a.mode=="sliding"?a.ops:a.n+1;
    auto init=gen_dataset(a.dataset,a.n,a.seed); auto future=gen_dataset(a.dataset,future_n,a.seed+1);
    double peak_before=peak_rss_mib_proc(); Summary s;
    if(a.method=="dynamic"){
        auto t=Clock::now(); auto ds=DynamicBCov::from_observations(init); s.build_s=std::chrono::duration<double>(Clock::now()-t).count();
        auto tmp=a.mode=="sliding"?run_sliding(ds,a,init,future):run_epoch(ds,a,init,future); tmp.build_s=s.build_s; s=std::move(tmp);
    }else{
        auto t=Clock::now(); auto ds=ExplicitScan::from_observations(init); s.build_s=std::chrono::duration<double>(Clock::now()-t).count();
        auto tmp=a.mode=="sliding"?run_sliding(ds,a,init,future):run_epoch(ds,a,init,future); tmp.build_s=s.build_s; s=std::move(tmp);
    }
    double total=std::accumulate(s.lat.begin(),s.lat.end(),0.0); auto st=structural_counters();
    std::cout<<"mode,method,dataset,distance_mode,n,ops,seed,instrument,build_s,total_update_s,mean_s,median_s,p95_s,max_s,current_rss_mib,peak_rss_mib,peak_increment_mib,checksum,splits,merges,epoch_rebuilds,Nmax_cert\n";
    std::cout<<a.mode<<','<<a.method<<','<<a.dataset<<','<<a.distance_mode<<','<<a.n<<','<<s.lat.size()<<','<<a.seed<<','<<(a.instrument?1:0)<<','
             <<std::setprecision(12)<<s.build_s<<','<<total<<','<<(total/s.lat.size())<<','<<quantile(s.lat,.5)<<','<<quantile(s.lat,.95)<<','<<*std::max_element(s.lat.begin(),s.lat.end())<<','
             <<current_rss_mib_proc()<<','<<peak_rss_mib_proc()<<','<<(peak_rss_mib_proc()-peak_before)<<','<<to_string_i128(s.checksum)<<','<<st.splits<<','<<st.merges<<','<<st.epoch_rebuilds<<','<<BCOV_NMAX_CERT<<"\n";
}
