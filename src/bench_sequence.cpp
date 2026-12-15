#include "bcov.hpp"
#include <algorithm>
#include <chrono>
#include <deque>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace bcov; using Clock=std::chrono::steady_clock;

static double quantile(std::vector<double> v,double p){std::sort(v.begin(),v.end());double x=(v.size()-1)*p;size_t i=(size_t)x;double f=x-i;return i+1==v.size()?v[i]:v[i]*(1-f)+v[i+1]*f;}
static void print_stats(const std::string& name,const std::vector<double>& lat){
    double sum=std::accumulate(lat.begin(),lat.end(),0.0);
    auto st=structural_counters();
    std::cout<<name<<","<<lat.size()<<","<<sum/lat.size()<<","<<quantile(lat,.5)<<","<<quantile(lat,.95)<<","<<*std::max_element(lat.begin(),lat.end())<<","<<st.splits<<","<<st.merges<<","<<st.epoch_rebuilds<<"\n";
}

int main(int argc,char**argv){
    std::string mode="sliding"; int n0=1024,ops=100; std::uint64_t seed=20261003;
    for(int i=1;i<argc;++i){std::string s=argv[i];auto need=[&](){return std::string(argv[++i]);};if(s=="--mode")mode=need();else if(s=="--n")n0=std::stoi(need());else if(s=="--ops")ops=std::stoi(need());else if(s=="--seed")seed=std::stoull(need());}
    std::cout<<"workload,operations,mean_s,median_s,p95_s,max_s,splits,merges,epoch_rebuilds\n"; reset_structural_counters();
    if(mode=="sliding"){
        auto init=gen_dataset("dependent",n0,seed); auto future=gen_dataset("dependent",ops,seed+1); auto dyn=DynamicBCov::from_observations(init);
        std::unordered_map<int,Observation> active; std::deque<int> order; for(int i=0;i<n0;++i){active[i]=init[i];order.push_back(i);} int next=n0; std::vector<double> lat;lat.reserve(ops);
        for(int k=0;k<ops;++k){int del=order.front();order.pop_front();Observation q=future[k];auto t=Clock::now();dyn.erase(del);active.erase(del);std::vector<double> rx((std::size_t)next+1),ry((std::size_t)next+1);for(int id:dyn.ids()){rx[id]=sqeuclidean(active[id].x,q.x);ry[id]=sqeuclidean(active[id].y,q.y);}dyn.insert_row_dense(rx,ry,next);active[next]=q;order.push_back(next);++next;lat.push_back(std::chrono::duration<double>(Clock::now()-t).count());}
        // untimed exact end-state check
        std::vector<Observation> cur;for(int id:dyn.ids())cur.push_back(active[id]);if(dyn.numerator()!=static_bcov_numerator(cur))throw std::runtime_error("final sliding mismatch");print_stats("sliding_replace",lat);
    } else if(mode=="epoch"){
        // Start at n0, cross >2*n0 to force a growth rebuild, then below half the
        // new epoch size to force a shrink rebuild. The sequence also causes splits/merges.
        auto init=gen_dataset("dependent",n0,seed); int add=n0+1; auto future=gen_dataset("dependent",add,seed+1); auto dyn=DynamicBCov::from_observations(init);std::unordered_map<int,Observation> active;for(int i=0;i<n0;++i)active[i]=init[i];int next=n0;std::vector<int> inserted;std::vector<double> lat;
        for(int k=0;k<add;++k){Observation q=future[k];std::vector<double> rx((std::size_t)next+1),ry((std::size_t)next+1);for(int id:dyn.ids()){rx[id]=sqeuclidean(active[id].x,q.x);ry[id]=sqeuclidean(active[id].y,q.y);}auto t=Clock::now();dyn.insert_row_dense(rx,ry,next);lat.push_back(std::chrono::duration<double>(Clock::now()-t).count());active[next]=q;inserted.push_back(next);++next;}
        // after growth epoch ~= 2*n0+1; delete until active size n0 (well below half only at n0? for epoch=2n0+1, 2*n0 < epoch, so rebuild occurs on final delete)
        for(auto it=inserted.rbegin();it!=inserted.rend();++it){auto t=Clock::now();dyn.erase(*it);lat.push_back(std::chrono::duration<double>(Clock::now()-t).count());active.erase(*it);}
        std::vector<Observation> cur;for(int id:dyn.ids())cur.push_back(active[id]);if(dyn.numerator()!=static_bcov_numerator(cur))throw std::runtime_error("final epoch mismatch");print_stats("epoch_wave",lat);
    } else throw std::runtime_error("bad mode");
}
