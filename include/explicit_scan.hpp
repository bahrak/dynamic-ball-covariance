#pragma once
#include "bcov.hpp"

namespace bcov {

// Exact O(n^2) dynamic baseline.  It stores every center-radius record
// contiguously by center and explicitly updates all affected rank triples.
class ExplicitScan {
public:
    std::vector<std::vector<Record>> layers;
    std::vector<char> active;
    i128 Q{0}, R{0}, U{0};
    int active_count{0};

    static void add_contrib(i128& Q,i128& R,i128& U,const Record& z,int sign){
        i128 a=z.a,b=z.b,c=z.c;
        Q += sign*c*c;
        R += sign*a*b*c;
        U += sign*a*a*b*b;
    }

    static ExplicitScan from_observations(const std::vector<Observation>& obs){
        if((int)obs.size()>BCOV_NMAX_CERT) throw std::invalid_argument("initial scan sample exceeds certified N_max");
        ExplicitScan d; d.active_count=(int)obs.size(); d.layers.resize(obs.size()); d.active.assign(obs.size(),1);
        for(int i=0;i<d.active_count;++i){
            std::vector<std::tuple<int,double,double>> raw; raw.reserve((std::size_t)d.active_count);
            for(int j=0;j<d.active_count;++j){
                double dx=i==j?0.0:sqeuclidean(obs[(std::size_t)i].x,obs[(std::size_t)j].x);
                double dy=i==j?0.0:sqeuclidean(obs[(std::size_t)i].y,obs[(std::size_t)j].y);
                raw.push_back({j,dx,dy});
            }
            d.layers[(std::size_t)i]=build_rank_records(raw);
            for(const auto& z:d.layers[(std::size_t)i]) add_contrib(d.Q,d.R,d.U,z,+1);
        }
        return d;
    }

    std::vector<int> ids() const {
        std::vector<int> out; out.reserve((std::size_t)active_count);
        for(int i=0;i<(int)active.size();++i) if(active[(std::size_t)i]) out.push_back(i);
        return out;
    }

    void insert_dense(const std::vector<double>& rowx,const std::vector<double>& rowy,int rid){
        if(active_count>=BCOV_NMAX_CERT) throw std::overflow_error("scan insertion would exceed certified N_max");
        auto old=ids();
        if(rid<0) throw std::invalid_argument("negative rid");
        if(rid>=(int)layers.size()){ layers.resize((std::size_t)rid+1); active.resize((std::size_t)rid+1,0); }
        if(active[(std::size_t)rid]) throw std::invalid_argument("scan rid already active");
        if(rowx.size()<active.size()-1 || rowy.size()<active.size()-1) throw std::invalid_argument("scan dense row too short");

        for(int i:old){
            double xq=rowx[(std::size_t)i], yq=rowy[(std::size_t)i];
            int aq=1,bq=1,cq=1;
            auto& L=layers[(std::size_t)i];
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

        std::vector<std::tuple<int,double,double>> raw; raw.reserve(old.size()+1);
        for(int j:old) raw.push_back({j,rowx[(std::size_t)j],rowy[(std::size_t)j]});
        raw.push_back({rid,0.0,0.0});
        auto NL=build_rank_records(raw);
        for(const auto& z:NL) add_contrib(Q,R,U,z,+1);
        layers[(std::size_t)rid]=std::move(NL); active[(std::size_t)rid]=1; ++active_count;
    }

    void erase(int rid){
        if(rid<0 || rid>=(int)active.size() || !active[(std::size_t)rid]) throw std::invalid_argument("scan inactive rid");
        if(active_count<=1) throw std::invalid_argument("cannot delete last scan observation");
        auto old=ids();

        // Remove the center layer whose center is rid.
        for(const auto& z:layers[(std::size_t)rid]) add_contrib(Q,R,U,z,-1);
        layers[(std::size_t)rid].clear();

        // Remove rid as a radius record from every surviving center and undo
        // exactly the three closed-ball rank increments it contributed.
        for(int c:old){
            if(c==rid) continue;
            auto& L=layers[(std::size_t)c];
            auto it=std::find_if(L.begin(),L.end(),[&](const Record& z){ return (int)z.rid==rid; });
            if(it==L.end()) throw std::runtime_error("scan erase record missing");
            Record q=*it;
            add_contrib(Q,R,U,q,-1);
            for(auto jt=L.begin();jt!=L.end();++jt){
                if(jt==it) continue;
                add_contrib(Q,R,U,*jt,-1);
                if(q.x<=jt->x) --jt->a;
                if(q.y<=jt->y) --jt->b;
                if(q.x<=jt->x && q.y<=jt->y) --jt->c;
                add_contrib(Q,R,U,*jt,+1);
            }
            L.erase(it);
        }
        active[(std::size_t)rid]=0; --active_count;
    }

    i128 numerator() const {
        i128 n=active_count;
        return n*n*Q - 2*n*R + U;
    }
};

} // namespace bcov
