#include "bcov.hpp"
#include <chrono>
#include <iostream>
#include <string>
#include <vector>
#include <sys/resource.h>
using namespace bcov;
using Clock=std::chrono::steady_clock;

static long rss_kb(){ struct rusage r{}; getrusage(RUSAGE_SELF,&r); return r.ru_maxrss; }
struct Args{int n=1024; std::string dataset="dependent",method="dynamic"; std::uint64_t seed=20261003;};
static Args parse(int argc,char**argv){Args a;for(int i=1;i<argc;++i){std::string s=argv[i];auto need=[&](){if(i+1>=argc)throw std::runtime_error("missing arg");return std::string(argv[++i]);};if(s=="--n")a.n=std::stoi(need());else if(s=="--dataset")a.dataset=need();else if(s=="--method")a.method=need();else if(s=="--seed")a.seed=std::stoull(need());}return a;}

struct ExplicitScan {
    std::vector<std::vector<Record>> layers;
    i128 Q=0,R=0,U=0;
    int n=0;

    static void add_contrib(i128& Q,i128& R,i128& U,const Record& z,int sign){
        i128 a=z.a,b=z.b,c=z.c;
        Q += sign*c*c;
        R += sign*a*b*c;
        U += sign*a*a*b*b;
    }

    static ExplicitScan from_observations(const std::vector<Observation>& obs){
        ExplicitScan d; d.n=(int)obs.size(); d.layers.resize(d.n);
        for(int i=0;i<d.n;++i){
            std::vector<std::tuple<int,double,double>> raw; raw.reserve(d.n);
            for(int j=0;j<d.n;++j){
                double dx=i==j?0.0:sqeuclidean(obs[i].x,obs[j].x);
                double dy=i==j?0.0:sqeuclidean(obs[i].y,obs[j].y);
                raw.push_back({j,dx,dy});
            }
            d.layers[i]=build_rank_records(raw);
            for(const auto& z:d.layers[i]) add_contrib(d.Q,d.R,d.U,z,+1);
        }
        return d;
    }

    void insert(const std::vector<double>& rowx,const std::vector<double>& rowy,int rid){
        int oldn=n;
        // Update all old center layers by explicitly scanning all records.
        for(int i=0;i<oldn;++i){
            double xq=rowx[i], yq=rowy[i];
            int aq=1,bq=1,cq=1;
            auto& L=layers[i];
            for(const auto& z:L){
                aq += (z.x<=xq); bq += (z.y<=yq); cq += (z.x<=xq && z.y<=yq);
            }
            for(auto& z:L){
                add_contrib(Q,R,U,z,-1);
                if(xq<=z.x) ++z.a;
                if(yq<=z.y) ++z.b;
                if(xq<=z.x && yq<=z.y) ++z.c;
                add_contrib(Q,R,U,z,+1);
            }
            Record q{(std::uint32_t)rid,xq,yq,(std::uint16_t)aq,(std::uint16_t)bq,(std::uint16_t)cq};
            L.push_back(q); add_contrib(Q,R,U,q,+1);
        }
        // Build the new center layer exactly in O(n log n).
        std::vector<std::tuple<int,double,double>> raw; raw.reserve(oldn+1);
        for(int j=0;j<oldn;++j) raw.push_back({j,rowx[j],rowy[j]});
        raw.push_back({rid,0.0,0.0});
        auto NL=build_rank_records(raw);
        for(const auto& z:NL) add_contrib(Q,R,U,z,+1);
        layers.push_back(std::move(NL)); ++n;
    }

    i128 numerator() const { i128 nn=n; return nn*nn*Q-2*nn*R+U; }
};

static i128 static_cached_after_insert(const std::vector<std::vector<double>>& DX,
                                       const std::vector<std::vector<double>>& DY,
                                       const std::vector<double>& rx,
                                       const std::vector<double>& ry){
    int n=(int)DX.size(); i128 total=0; std::vector<std::tuple<int,double,double>> raw; raw.reserve(n+1);
    for(int i=0;i<n;++i){
        raw.clear();
        for(int j=0;j<n;++j) raw.push_back({j,DX[i][j],DY[i][j]});
        raw.push_back({n,rx[i],ry[i]});
        auto recs=build_rank_records(raw);
        for(const auto& z:recs){i128 t=i128(n+1)*z.c-i128(z.a)*z.b; total+=t*t;}
    }
    raw.clear();
    for(int j=0;j<n;++j) raw.push_back({j,rx[j],ry[j]});
    raw.push_back({n,0.0,0.0});
    auto recs=build_rank_records(raw);
    for(const auto& z:recs){i128 t=i128(n+1)*z.c-i128(z.a)*z.b; total+=t*t;}
    return total;
}

int main(int argc,char**argv){
    auto a=parse(argc,argv); if(a.n>=BCOV_NMAX_CERT) throw std::runtime_error("insertion would exceed certified N_max");
    auto pts=gen_dataset(a.dataset,a.n+1,a.seed); std::vector<Observation> old(pts.begin(),pts.begin()+a.n); auto q=pts.back();
    std::vector<double> rx(a.n),ry(a.n); for(int i=0;i<a.n;++i){rx[i]=sqeuclidean(old[i].x,q.x); ry[i]=sqeuclidean(old[i].y,q.y);}
    i128 num=0; double sec=0; long r0=rss_kb();
    if(a.method=="dynamic"){
        auto dyn=DynamicBCov::from_observations(old);
        std::vector<double> dx((std::size_t)a.n+1),dy((std::size_t)a.n+1); for(int i=0;i<a.n;++i){dx[i]=rx[i];dy[i]=ry[i];}
        auto t=Clock::now(); dyn.insert_row_dense(dx,dy,a.n); num=dyn.numerator(); sec=std::chrono::duration<double>(Clock::now()-t).count();
    } else if(a.method=="incremental_scan"){
        auto dyn=ExplicitScan::from_observations(old);
        auto t=Clock::now(); dyn.insert(rx,ry,a.n); num=dyn.numerator(); sec=std::chrono::duration<double>(Clock::now()-t).count();
    } else if(a.method=="static_cached"){
        auto [DX,DY]=distance_matrices(old);
        auto t=Clock::now(); num=static_cached_after_insert(DX,DY,rx,ry); sec=std::chrono::duration<double>(Clock::now()-t).count();
    } else if(a.method=="static_full"){
        auto t=Clock::now(); num=static_bcov_numerator(pts); sec=std::chrono::duration<double>(Clock::now()-t).count();
    } else throw std::runtime_error("bad method");
    long r1=rss_kb();
    std::cout<<"n,dataset,method,seed,time_s,rss_peak_kb,numerator\n";
    std::cout<<a.n<<","<<a.dataset<<","<<a.method<<","<<a.seed<<","<<std::setprecision(12)<<sec<<","<<(r1-r0)<<","<<to_string_i128(num)<<"\n";
}
