#include "bcov.hpp"
#include <chrono>
using namespace bcov;

int main(int argc,char**argv){
    int trials=50,steps=40; if(argc>1) trials=std::stoi(argv[1]); if(argc>2) steps=std::stoi(argv[2]);
    std::mt19937_64 rng(20261003); std::vector<std::string> kinds={"independent","dependent","nonlinear","ties"}; int checks=0;
    for(int tr=0;tr<trials;++tr){
        int n0=2+(rng()%7); std::string kind=kinds[rng()%kinds.size()]; auto pts=gen_dataset(kind,n0,rng()); auto [DX,DY]=distance_matrices(pts); auto dyn=DynamicBCov::from_matrices(DX,DY);
        std::unordered_map<int,Observation> active; for(int i=0;i<n0;++i) active[i]=pts[i]; int next=n0;
        int current_step=-1;
        auto check=[&](){
            auto ids=dyn.ids(); std::vector<Observation> cur; cur.reserve(ids.size()); for(int id:ids) cur.push_back(active.at(id));
            try { dyn.validate_layers(); } catch(const std::exception& e){ std::cerr<<"Layer mismatch trial="<<tr<<" step="<<current_step<<" n="<<dyn.n()<<" : "<<e.what()<<"\n"; return false; }
            i128 got=dyn.numerator(), want=static_bcov_numerator(cur); if(got!=want){ std::cerr<<"Mismatch trial="<<tr<<" step="<<current_step<<" n="<<dyn.n()<<" got="<<to_string_i128(got)<<" want="<<to_string_i128(want)<<"\n"; return false; } ++checks; return true;
        };
        if(!check()) return 2;
        for(int s=0;s<steps;++s){ current_step=s;
            bool ins=dyn.n()<=2 || (rng()%100)<62;
            if(ins){ auto np=gen_dataset(kind,1,rng())[0]; std::unordered_map<int,double> rx,ry; for(int id:dyn.ids()){rx[id]=sqeuclidean(active[id].x,np.x); ry[id]=sqeuclidean(active[id].y,np.y);} dyn.insert_row(rx,ry,next); active[next]=np; ++next; }
            else { auto ids=dyn.ids(); int id=ids[rng()%ids.size()]; dyn.erase(id); active.erase(id); }
            if(!check()) return 3;
        }
    }
    std::cout<<"All C++ validation checks passed.\nExact dynamic states checked: "<<checks<<"\n";
}
