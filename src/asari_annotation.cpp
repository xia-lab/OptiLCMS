// LC deconvolution adapted from Asari 2.1.22 and Khipu 3.0.1
// (extended.py, model.py, utils.py). See inst/ASARI-LICENSE and KHIPU-LICENSE.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

namespace {
using Ids = std::vector<int>;
using Values = std::vector<double>;
using Labels = std::vector<std::string>;
using Groups = std::vector<Ids>;
struct Edge { int a,b,tag; }; // positive isotope index or negative adduct index
struct Cell { int feature,iso,adduct,extra; };
using Cells = std::vector<Cell>;
struct Compound { int charge; double mass; Cells cells; Ids order; };

class Deconvolution {
    Values mz,rt,area,iso,adduct,extra;
    Ids track,order,nodes;
    Labels id;
    double tolerance,seconds,proton;
    bool tracing,ratio;
    int charge;
    std::vector<bool> assigned;
    std::vector<std::vector<Edge>> adj;
    std::vector<Compound> compounds;

    template<class F>
    void search(int i,double shift,F visit) const {
        double target=mz[i]+shift/charge,limit=target*tolerance;
        if (target<=0) return;
        auto it=std::lower_bound(order.begin(),order.end(),target-limit,
            [&](int j,double x){return mz[j]<x;});
        for (;it!=order.end() && mz[*it]<target+limit;++it) {
            int j=*it;
            if (j!=i && !assigned[j] && std::abs(mz[j]-target)<limit &&
                std::abs(rt[j]-rt[i])<=seconds) visit(j);
        }
    }

    void network() {
        nodes.clear();
        adj.assign(mz.size(),{});
        for (bool isotope:{true,false}) {
            const Values& pattern=isotope ? iso : adduct;
            for (int i=0;i<int(mz.size());++i) if (!assigned[i]) {
                if (i%2048==0) Rcpp::checkUserInterrupt();
                for (int k=1;k<int(pattern.size());++k) {
                    search(i,pattern[k],[&](int j){
                        if (isotope && ratio && !(area[j]>(k==4 ? 0.1 : 0.)*area[i] &&
                            area[j]<0.8*area[i])) return;
                        if (adj[i].empty()) nodes.push_back(i);
                        if (adj[j].empty()) nodes.push_back(j);
                        Edge e{i,j,isotope ? k : -k};
                        adj[i].push_back(e);
                        adj[j].push_back(e);
                    });
                }
            }
        }
    }

    // Preserve graph insertion order both within and between components.
    Groups components(const Ids& subset,bool isotopeOnly=false) const {
        std::map<int,int> membership;
        for (int i:subset) membership[i]=-1;
        Groups groups;
        for (int root:subset) if (membership[root]<0) {
            int index=groups.size();
            groups.emplace_back();
            Ids stack{root};
            membership[root]=index;
            while (!stack.empty()) {
                int i=stack.back(); stack.pop_back();
                for (auto e:adj[i]) {
                    if (isotopeOnly && e.tag<0) continue;
                    int j=e.a==i ? e.b : e.a;
                    auto it=membership.find(j);
                    if (it!=membership.end() && it->second<0) {
                        it->second=index;
                        stack.push_back(j);
                    }
                }
            }
        }
        for (int i:subset) groups[membership[i]].push_back(i);
        return groups;
    }

    double variance(const Ids& group) const {
        double mean=0,sum=0;
        for (int i:group) mean+=rt[i];
        mean/=group.size();
        for (int i:group) sum+=(rt[i]-mean)*(rt[i]-mean);
        return sum/group.size();
    }

    // One apex per mass track. The nearest apex changes only at midpoints
    // of adjacent retention times, so these intervals cover every optimum.
    Ids select(const Ids& group) const {
        Groups tracks;
        std::map<int,int> index;
        for (int i:group) {
            if (!index.count(track[i])) {
                index[track[i]]=tracks.size();
                tracks.emplace_back();
            }
            tracks[index[track[i]]].push_back(i);
        }

        std::set<double> boundaries;
        for (auto& g:tracks) {
            std::sort(g.begin(),g.end(),[&](int a,int b){return rt[a]<rt[b];});
            for (size_t k=1;k<g.size();++k) if (rt[g[k]]!=rt[g[k-1]])
                boundaries.insert((rt[g[k]]+rt[g[k-1]])/2);
        }
        Values centers;
        if (boundaries.empty()) centers.push_back(0);
        else {
            centers.push_back(*boundaries.begin()-1);
            for (auto it=std::next(boundaries.begin());it!=boundaries.end();++it)
                centers.push_back((*it+*std::prev(it))/2);
            centers.push_back(*boundaries.rbegin()+1);
        }
        double best=R_PosInf;
        Ids selected;
        for (double center:centers) {
            Ids candidate;
            for (auto& g:tracks) candidate.push_back(*std::min_element(g.begin(),g.end(),
                [&](int a,int b){
                    double x=std::abs(rt[a]-center),y=std::abs(rt[b]-center);
                    return x==y ? id[a]<id[b] : x<y;
                }));
            double v=variance(candidate);
            if (v<best || (v==best && std::lexicographical_compare(candidate.begin(),candidate.end(),
                selected.begin(),selected.end(),[&](int a,int b){return id[a]<id[b];}))) {
                best=v; selected=candidate;
            }
        }
        auto parts=components(selected);
        Ids kept;
        for (auto& part:parts)
            if (part.size()>kept.size() || (part.size()==kept.size() && variance(part)<variance(kept)))
                kept=part;
        return kept;
    }

    double offset(int row,int col) const {
        return iso[row]/charge+(col ? adduct[col]/charge+proton : proton/charge);
    }

    Cells fit(const Ids& group,const Ids& input) const {
        if (group.size()<2) return {};
        std::set<int> remaining(group.begin(),group.end());
        Ids branchNodes;
        std::set<int> seen;
        std::vector<Edge> edges;
        std::map<int,int> position;
        for (int i:input) {
            if (!remaining.erase(i)) continue;
            position[i]=position.size();
            for (auto e:adj[i]) {
                int j=e.a==i ? e.b : e.a;
                if (!remaining.count(j)) continue;
                if (e.tag<0) edges.push_back(e);
                else for (int n:{i,j}) if (seen.insert(n).second) branchNodes.push_back(n);
            }
        }
        if (edges.empty()) {
            if (branchNodes.empty()) return {};
            Ids sorted=group;
            std::sort(sorted.begin(),sorted.end(),[&](int a,int b){return mz[a]<mz[b];});
            Cells cells{{sorted[0],0,0,0}};
            for (size_t i=1;i<sorted.size();++i) {
                int row=0;
                double best=0.01;
                for (int r=1;r<int(iso.size());++r) {
                    double error=std::abs(mz[sorted[i]]-mz[sorted[0]]-iso[r]/charge);
                    if (error<=best) {row=r; best=error;}
                }
                if (!row) continue;
                auto it=std::find_if(cells.begin(),cells.end(),[&](Cell c){return c.iso==row;});
                if (it==cells.end()) cells.push_back({sorted[i],row,0,0});
                else it->feature=sorted[i];
            }
            return cells;
        }

        // Collapse each isotope series to one weighted node. The best
        // adduct root covers the most features in its outgoing branches.
        auto branches=components(branchNodes,true);
        std::map<int,int> label;
        std::map<int,int> weight,score;
        std::map<int,double> minimum;
        std::map<int,std::string> name;
        for (int i:group) {
            label[i]=i; weight[i]=1; minimum[i]=mz[i]; name[i]=id[i];
        }
        for (int k=0;k<int(branches.size());++k) {
            int key=-k-1;
            name[key]="B"+std::to_string(k);
            weight[key]=branches[k].size(); minimum[key]=R_PosInf;
            for (int i:branches[k]) {
                label[i]=key; minimum[key]=std::min(minimum[key],mz[i]);
            }
        }
        std::set<std::pair<int,int>> used;
        std::vector<Edge> trunk;
        for (auto e:edges) {
            // Khipu uses graph traversal order for adduct-only trunks,
            // and ascending m/z for mixed branches and isolated pairs.
            if (branches.empty() && input.size()>2 && position[e.a]>position[e.b])
                std::swap(e.a,e.b);
            int a=label[e.a],b=label[e.b];
            if (!used.insert(std::minmax(a,b)).second) continue;
            trunk.push_back({a,b,-e.tag});
            score[a]+=weight[b];
            score[b]+=0;
        }
        int root=score.begin()->first;
        for (auto v:score) {
            int i=v.first;
            if (std::make_pair(score[i]+weight[i],name[i])>
                std::make_pair(score[root]+weight[root],name[root])) root=i;
        }
        if (branches.empty()) {
            Cells cells{{root,0,0,0}};
            for (auto e:trunk) if (e.a==root) {
                auto it=std::find_if(cells.begin(),cells.end(),[&](Cell c){return c.adduct==e.tag;});
                if (it==cells.end()) cells.push_back({e.b,0,e.tag,0});
                else it->feature=e.b;
            }
            return cells;
        }
        Values roots{minimum[root]-offset(0,0)};
        for (auto e:trunk) if (e.a==root) roots.push_back(minimum[e.b]-offset(0,e.tag));
        Cells best;
        for (size_t k=0;k<roots.size();++k) {
            if (k && std::abs(roots[k]-roots[k-1])<=tolerance*roots[k]) continue;
            Cells cells;
            for (int i:group) {
                Cell cell{i,-1,0,0};
                double error=0.01;
                for (int r=0;r<int(iso.size());++r) for (int c=0;c<int(adduct.size());++c) {
                    double d=std::abs(mz[i]-roots[k]-offset(r,c));
                    if (d<error) {error=d; cell.iso=r; cell.adduct=c;}
                }
                if (cell.iso>=0) cells.push_back(cell);
            }
            if (cells.size()>=best.size()) best=std::move(cells);
        }
        return best;
    }

    void process(Ids initial) {
        std::deque<Ids> queue;
        queue.push_back(std::move(initial));
        while (!queue.empty()) {
            Ids group=std::move(queue.front()); queue.pop_front();
            if (group.size()<2) continue;
            size_t limit=iso.size()*adduct.size();
            if (group.size()>limit) {
                Ids rank=group;
                std::sort(rank.begin(),rank.end(),[&](int a,int b){
                    return area[a]==area[b] ? id[a]>id[b] : area[a]>area[b];
                });
                std::set<int> top(rank.begin(),rank.begin()+limit);
                group.erase(std::remove_if(group.begin(),group.end(),
                    [&](int i){return !top.count(i);}),group.end());
            }
            Ids chosen=group.size()==2 ? group : select(group);
            Cells cells=fit(chosen,group);
            if (!tracing) {
                // Natural carbon isotopologues must decrease without gaps.
                std::set<int> rejected;
                for (int c=0;c<int(adduct.size());++c) {
                    int series[4]={-1,-1,-1,-1};
                    for (auto cell:cells) if (cell.adduct==c && cell.iso<4) series[cell.iso]=cell.feature;
                    for (int k=1;k<=3;++k) if (series[k]>=0 &&
                        (series[k-1]<0 || area[series[k]]>=area[series[k-1]])) {
                        rejected.insert(series[k]); series[k]=-1;
                    }
                }
                cells.erase(std::remove_if(cells.begin(),cells.end(),
                    [&](Cell c){return rejected.count(c.feature);}),cells.end());
            }
            if (cells.empty()) continue;
            std::set<int> core;
            double sum=0;
            for (auto c:cells) {
                core.insert(c.feature);
                sum+=mz[c.feature]-offset(c.iso,c.adduct);
            }
            if (cells.size()>=2) {
                for (int i:core) assigned[i]=true;
                compounds.push_back({charge,charge*sum/cells.size(),cells,chosen});
            }
            Ids released;
            for (int i:group) if (!core.count(i)) released.push_back(i);
            if (released.size()>1) for (auto& part:components(released))
                if (part.size()>1) queue.push_back(std::move(part));
        }
    }

public:
    Deconvolution(Rcpp::DataFrame features,Rcpp::List patterns,double ppm,double seconds_,
                  double proton_,bool tracing_,bool ratio_):
        mz(Rcpp::as<Values>(features["mz"])),rt(Rcpp::as<Values>(features["rt"])),
        area(Rcpp::as<Values>(features["peak_area"])),iso(Rcpp::as<Values>(patterns["isotope"])),
        adduct(Rcpp::as<Values>(patterns["adduct"])),extra(Rcpp::as<Values>(patterns["extra"])),
        track(Rcpp::as<Ids>(features["parent_masstrack_id"])),order(mz.size()),
        id(Rcpp::as<Labels>(features["id_number"])),tolerance(ppm*1e-6),seconds(seconds_),
        proton(proton_),tracing(tracing_),ratio(ratio_),assigned(mz.size(),false) {
        if (iso.empty() || adduct.empty() || extra.empty() || id.size()!=mz.size() ||
            track.size()!=mz.size() || rt.size()!=mz.size() || area.size()!=mz.size())
            Rcpp::stop("Invalid Asari annotation input");
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return mz[a]<mz[b];});
    }

    Rcpp::List run() {
        for (charge=1;charge<=3;++charge) {
            network();
            for (auto& group:components(nodes)) process(std::move(group));
        }
        Ids index,number,charges,rows,cols,extensions;
        Values mass;
        for (size_t k=0;k<compounds.size();++k) {
            if (k%256==0) Rcpp::checkUserInterrupt();
            auto& cp=compounds[k];
            charge=cp.charge;
            // Use the same unassigned pool for every compound. An extended
            // adduct can legitimately have several candidate assignments.
            Cells additions;
            for (auto c:cp.cells) for (int a=1;a<int(extra.size());++a) {
                int best=-1;
                search(c.feature,extra[a],[&](int j){
                    double d=std::abs(rt[j]-rt[c.feature]);
                    if (best<0 || d<std::abs(rt[best]-rt[c.feature]) ||
                        (d==std::abs(rt[best]-rt[c.feature]) && id[j]<id[best])) best=j;
                });
                if (best<0) continue;
                Cell next{best,c.iso,c.adduct,a};
                auto it=std::find_if(additions.begin(),additions.end(),[&](Cell v){return v.feature==best;});
                if (it==additions.end()) additions.push_back(next);
                else *it=next;
            }
            // Extended search follows grid order. Output follows the
            // selected graph order, followed by the extended assignments.
            std::stable_sort(cp.cells.begin(),cp.cells.end(),[&](Cell a,Cell b){
                return std::find(cp.order.begin(),cp.order.end(),a.feature) <
                       std::find(cp.order.begin(),cp.order.end(),b.feature);
            });
            cp.cells.insert(cp.cells.end(),additions.begin(),additions.end());
            for (auto c:cp.cells) {
                index.push_back(c.feature+1); number.push_back(k+1); mass.push_back(cp.mass);
                charges.push_back(charge); rows.push_back(c.iso+1); cols.push_back(c.adduct+1);
                extensions.push_back(c.extra+1);
            }
        }
        using namespace Rcpp;
        return List::create(_["index"]=index,_["number"]=number,_["mass"]=mass,
            _["charge"]=charges,_["row"]=rows,_["column"]=cols,_["extension"]=extensions);
    }
};
}

// [[Rcpp::export]]
Rcpp::List asariDeconvolve(Rcpp::DataFrame features,Rcpp::List patterns,double ppm,
                           double seconds,double proton,bool tracing,bool ratio) {
    return Deconvolution(features,patterns,ppm,seconds,proton,tracing,ratio).run();
}
