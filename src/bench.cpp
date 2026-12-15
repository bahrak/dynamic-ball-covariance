#include "bcov.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
#include <sys/resource.h>
using namespace bcov;
using Clock=std::chrono::steady_clock;

static long rss_kb(){ struct rusage r{}; getrusage(RUSAGE_SELF,&r); return r.ru_maxrss; }
struct Args{int n=256;std::string dataset="dependent",method="dynamic_full",op="insert";std::uint64_t seed=20261003;};
Args parse(int argc,char**argv){Args a;for(int i=1;i<argc;++i){std::string s=argv[i];auto need=[&](){if(i+1>=argc)throw std::runtime_error("missing arg");return std::string(argv[++i]);};if(s=="--n")a.n=std::stoi(need());else if(s=="--dataset")a.dataset=need();else if(s=="--method")a.method=need();else if(s=="--operation")a.op=need();else if(s=="--seed")a.seed=std::stoull(need());}return a;}

int main(int argc,char**argv){
    auto a=parse(argc,argv); int baseN=a.n; if(baseN>BCOV_NMAX_CERT) throw std::runtime_error("benchmark exceeds certified N_max");
    auto pts=gen_dataset(a.dataset,baseN+1,a.seed); long rss0=rss_kb(); i128 num=0; double sec=0;
    if(a.op=="insert"){
        std::vector<Observation> old(pts.begin(),pts.begin()+baseN); Observation q=pts.back();
        if(a.method.rfind("dynamic",0)==0){
            auto dyn=DynamicBCov::from_observations(old);
            std::vector<double> rx((std::size_t)baseN+1),ry((std::size_t)baseN+1);
            if(a.method=="dynamic_rank") for(int i=0;i<baseN;++i){rx[i]=sqeuclidean(old[i].x,q.x);ry[i]=sqeuclidean(old[i].y,q.y);}
            auto t=Clock::now();
            if(a.method=="dynamic_full") for(int i=0;i<baseN;++i){rx[i]=sqeuclidean(old[i].x,q.x);ry[i]=sqeuclidean(old[i].y,q.y);}
            dyn.insert_row_dense(rx,ry,baseN); num=dyn.numerator(); sec=std::chrono::duration<double>(Clock::now()-t).count();
        } else if(a.method=="static_full"){
            auto t=Clock::now(); num=static_bcov_numerator(pts); sec=std::chrono::duration<double>(Clock::now()-t).count();
        } else {
            auto [DX,DY]=distance_matrices(old); std::vector<double> rx(baseN),ry(baseN); for(int i=0;i<baseN;++i){rx[i]=sqeuclidean(old[i].x,q.x);ry[i]=sqeuclidean(old[i].y,q.y);} auto DX2=DX,DY2=DY; for(int i=0;i<baseN;++i){DX2[i].push_back(rx[i]);DY2[i].push_back(ry[i]);} DX2.push_back(rx);DY2.push_back(ry);DX2.back().push_back(0);DY2.back().push_back(0); auto t=Clock::now(); num=static_bcov_numerator_from_matrices(DX2,DY2); sec=std::chrono::duration<double>(Clock::now()-t).count();
        }
    } else if(a.op=="delete"){
        std::vector<Observation> cur(pts.begin(),pts.begin()+baseN); int del=baseN/2;
        if(a.method.rfind("dynamic",0)==0){ auto dyn=DynamicBCov::from_observations(cur); auto t=Clock::now(); dyn.erase(del); num=dyn.numerator(); sec=std::chrono::duration<double>(Clock::now()-t).count(); }
        else { std::vector<Observation> nxt; for(int i=0;i<baseN;++i)if(i!=del)nxt.push_back(cur[i]); auto t=Clock::now(); num=static_bcov_numerator(nxt); sec=std::chrono::duration<double>(Clock::now()-t).count(); }
    } else if(a.op=="replace"){
        std::vector<Observation> cur(pts.begin(),pts.begin()+baseN); Observation q=pts.back(); int del=baseN/2;
        if(a.method.rfind("dynamic",0)==0){ auto dyn=DynamicBCov::from_observations(cur); auto t=Clock::now(); dyn.erase(del); std::vector<double> rx((std::size_t)baseN+1),ry((std::size_t)baseN+1); for(int id:dyn.ids()){rx[id]=sqeuclidean(cur[id].x,q.x);ry[id]=sqeuclidean(cur[id].y,q.y);} dyn.insert_row_dense(rx,ry,baseN); num=dyn.numerator(); sec=std::chrono::duration<double>(Clock::now()-t).count(); }
        else { std::vector<Observation> nxt; for(int i=0;i<baseN;++i)if(i!=del)nxt.push_back(cur[i]);nxt.push_back(q); auto t=Clock::now(); num=static_bcov_numerator(nxt); sec=std::chrono::duration<double>(Clock::now()-t).count(); }
    } else throw std::runtime_error("bad operation");
    long rss1=rss_kb();
    std::cout<<"operation,n,dataset,method,seed,time_s,rss_peak_kb,numerator\n";
    std::cout<<a.op<<","<<a.n<<","<<a.dataset<<","<<a.method<<","<<a.seed<<","<<std::setprecision(12)<<sec<<","<<(rss1-rss0)<<","<<to_string_i128(num)<<"\n";
}
