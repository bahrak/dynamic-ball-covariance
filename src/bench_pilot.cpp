#include "bcov.hpp"
#include "explicit_scan.hpp"
#include "mem_usage.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <sys/resource.h>
#include <unistd.h>
#include <sys/time.h>

using namespace bcov;
using Clock=std::chrono::steady_clock;

static double ru_cpu_seconds(const rusage& r){
    return r.ru_utime.tv_sec + 1e-6*r.ru_utime.tv_usec + r.ru_stime.tv_sec + 1e-6*r.ru_stime.tv_usec;
}
static double load1(){ double x=0.0; return getloadavg(&x,1)==1?x:-1.0; }

struct Args{
    int n=4096;
    std::string dataset="dependent";
    std::string method="dynamic";
    std::string operation="insert";
    std::string distance_mode="cached";
    std::uint64_t seed=20261003;
    bool instrument=false;
};
static Args parse(int argc,char**argv){
    Args a;
    for(int i=1;i<argc;++i){
        std::string s=argv[i];
        auto need=[&](){ if(i+1>=argc) throw std::runtime_error("missing argument after "+s); return std::string(argv[++i]); };
        if(s=="--n") a.n=std::stoi(need());
        else if(s=="--dataset") a.dataset=need();
        else if(s=="--method") a.method=need();
        else if(s=="--operation") a.operation=need();
        else if(s=="--distance-mode") a.distance_mode=need();
        else if(s=="--seed") a.seed=std::stoull(need());
        else if(s=="--instrument") a.instrument=std::stoi(need())!=0;
        else throw std::runtime_error("unknown argument "+s);
    }
    if(a.n<2 || a.n>BCOV_NMAX_CERT) throw std::runtime_error("n outside certified range");
    if(a.operation!="insert" && a.operation!="replace") throw std::runtime_error("operation must be insert or replace");
    if(a.method!="dynamic" && a.method!="incremental_scan") throw std::runtime_error("method must be dynamic or incremental_scan");
    if(a.distance_mode!="cached" && a.distance_mode!="end_to_end") throw std::runtime_error("distance-mode must be cached or end_to_end");
    if(a.operation=="insert" && a.n==BCOV_NMAX_CERT) throw std::runtime_error("insert would exceed certified N_max");
    return a;
}

static void fill_row(const std::vector<int>& ids,
                     const std::vector<Observation>& by_id,
                     const Observation& q,
                     std::vector<double>& rx,std::vector<double>& ry){
    for(int id:ids){
        rx[(std::size_t)id]=sqeuclidean(by_id[(std::size_t)id].x,q.x);
        ry[(std::size_t)id]=sqeuclidean(by_id[(std::size_t)id].y,q.y);
    }
}

int main(int argc,char**argv){
    auto a=parse(argc,argv);
    set_structural_counters_enabled(a.instrument);
    reset_structural_counters();

    // The generated dataset and update are deterministic functions of seed.
    auto all=gen_dataset(a.dataset,a.n+1,a.seed);
    std::vector<Observation> initial(all.begin(),all.begin()+a.n);
    Observation q=all.back();
    int new_id=a.n;
    int del_id=0;

    std::vector<Observation> by_id((std::size_t)a.n+1);
    for(int i=0;i<a.n;++i) by_id[(std::size_t)i]=initial[(std::size_t)i];
    by_id[(std::size_t)new_id]=q;

    std::vector<double> cached_rx((std::size_t)a.n+1),cached_ry((std::size_t)a.n+1);
    if(a.distance_mode=="cached"){
        std::vector<int> ids; ids.reserve(a.n);
        for(int i=0;i<a.n;++i) if(a.operation=="insert" || i!=del_id) ids.push_back(i);
        fill_row(ids,by_id,q,cached_rx,cached_ry);
    }

    double peak_before=peak_rss_mib_proc();
    double build_s=0.0, update_s=0.0, update_cpu_s=0.0, load_before=0.0, load_after=0.0;
    long minflt_delta=0, majflt_delta=0, nvcsw_delta=0, nivcsw_delta=0;
    i128 checksum=0;

    if(a.method=="dynamic"){
        auto tb=Clock::now();
        auto ds=DynamicBCov::from_observations(initial);
        build_s=std::chrono::duration<double>(Clock::now()-tb).count();

        rusage ru0{},ru1{}; getrusage(RUSAGE_SELF,&ru0); load_before=load1();
        auto tu=Clock::now();
        if(a.operation=="insert"){
            std::vector<double> rx,ry;
            if(a.distance_mode=="cached"){ rx=cached_rx; ry=cached_ry; }
            else { rx.assign((std::size_t)a.n+1,0.0); ry.assign((std::size_t)a.n+1,0.0); fill_row(ds.ids(),by_id,q,rx,ry); }
            ds.insert_row_dense(rx,ry,new_id);
        }else{
            ds.erase(del_id);
            std::vector<double> rx,ry;
            if(a.distance_mode=="cached"){ rx=cached_rx; ry=cached_ry; }
            else { rx.assign((std::size_t)a.n+1,0.0); ry.assign((std::size_t)a.n+1,0.0); fill_row(ds.ids(),by_id,q,rx,ry); }
            ds.insert_row_dense(rx,ry,new_id);
        }
        update_s=std::chrono::duration<double>(Clock::now()-tu).count();
        getrusage(RUSAGE_SELF,&ru1); load_after=load1(); update_cpu_s=ru_cpu_seconds(ru1)-ru_cpu_seconds(ru0);
        minflt_delta=ru1.ru_minflt-ru0.ru_minflt; majflt_delta=ru1.ru_majflt-ru0.ru_majflt; nvcsw_delta=ru1.ru_nvcsw-ru0.ru_nvcsw; nivcsw_delta=ru1.ru_nivcsw-ru0.ru_nivcsw;
        checksum=ds.numerator();
    }else{
        auto tb=Clock::now();
        auto ds=ExplicitScan::from_observations(initial);
        build_s=std::chrono::duration<double>(Clock::now()-tb).count();

        rusage ru0{},ru1{}; getrusage(RUSAGE_SELF,&ru0); load_before=load1();
        auto tu=Clock::now();
        if(a.operation=="insert"){
            std::vector<double> rx,ry;
            if(a.distance_mode=="cached"){ rx=cached_rx; ry=cached_ry; }
            else { rx.assign((std::size_t)a.n+1,0.0); ry.assign((std::size_t)a.n+1,0.0); fill_row(ds.ids(),by_id,q,rx,ry); }
            ds.insert_dense(rx,ry,new_id);
        }else{
            ds.erase(del_id);
            std::vector<double> rx,ry;
            if(a.distance_mode=="cached"){ rx=cached_rx; ry=cached_ry; }
            else { rx.assign((std::size_t)a.n+1,0.0); ry.assign((std::size_t)a.n+1,0.0); fill_row(ds.ids(),by_id,q,rx,ry); }
            ds.insert_dense(rx,ry,new_id);
        }
        update_s=std::chrono::duration<double>(Clock::now()-tu).count();
        getrusage(RUSAGE_SELF,&ru1); load_after=load1(); update_cpu_s=ru_cpu_seconds(ru1)-ru_cpu_seconds(ru0);
        minflt_delta=ru1.ru_minflt-ru0.ru_minflt; majflt_delta=ru1.ru_majflt-ru0.ru_majflt; nvcsw_delta=ru1.ru_nvcsw-ru0.ru_nvcsw; nivcsw_delta=ru1.ru_nivcsw-ru0.ru_nivcsw;
        checksum=ds.numerator();
    }

    auto st=structural_counters();
    std::cout << "n,dataset,method,operation,distance_mode,seed,build_s,update_s,update_cpu_s,cpu_efficiency,minflt_delta,majflt_delta,nvcsw_delta,nivcsw_delta,load1_before,load1_after,current_rss_mib,peak_rss_mib,peak_increment_mib,checksum,splits,merges,epoch_rebuilds,node_bytes,record_bytes,chunk_size,Nmax_cert\n";
    std::cout << a.n << ',' << a.dataset << ',' << a.method << ',' << a.operation << ',' << a.distance_mode << ',' << a.seed << ','
              << std::setprecision(12) << build_s << ',' << update_s << ',' << update_cpu_s << ',' << (update_s>0?update_cpu_s/update_s:0.0) << ','
              << minflt_delta << ',' << majflt_delta << ',' << nvcsw_delta << ',' << nivcsw_delta << ',' << load_before << ',' << load_after << ','
              << current_rss_mib_proc() << ',' << peak_rss_mib_proc() << ',' << (peak_rss_mib_proc()-peak_before) << ',' << to_string_i128(checksum) << ','
              << st.splits << ',' << st.merges << ',' << st.epoch_rebuilds << ',' << sizeof(Block::AggregateNode) << ',' << sizeof(Record) << ',' << Block::CHUNK_SIZE << ',' << BCOV_NMAX_CERT << "\n";
}
