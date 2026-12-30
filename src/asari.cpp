// Native LC-MS1 port of Asari 2.1.22 (70e849b), Shuzhao Li and contributors.
// See inst/ASARI-LICENSE. Source modules: chromatograms, constructors,
// mass_functions, peaks, experiment and main.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <map>
#include <set>
#include <numeric>
#include <dirent.h>
#include <memory>
using namespace Rcpp;

// Directory iteration, like os.listdir, deliberately avoids sorting.
// [[Rcpp::export]]
std::vector<std::string> asariDirectoryEntries(std::string directory) {
    std::vector<std::string> names;
    std::unique_ptr<DIR, decltype(&closedir)> dir(opendir(directory.c_str()), &closedir);
    if (dir) while (auto entry=readdir(dir.get())) names.emplace_back(entry->d_name);
    return names;
}

namespace {
struct Point { double mz, y; int scan; };
struct Ion { double mz; int sample, track; };
struct Peak { int apex, left, right; double sn, fit, height, area, selectivity; };
// scipy.ndimage.uniform_filter1d with nearest boundary extension.
using Vec = std::vector<double>;
Vec smooth(const Vec& y, int size, bool integer) {
    int n=y.size(), half=size/2;
    Vec out(n);
    auto at=[&](int i){return y[std::max(0,std::min(n-1,i))];};
    double sum=0;
    for (int i=-half; i<size-half; ++i) sum+=at(i);
    for (int i=0; i<n; ++i) {
        out[i]=integer ? std::trunc(sum/size) : double(float(sum/size));
        sum+=at(i+size-half)-at(i-half);
    }
    return out;
}

// Plateau midpoints, height threshold and distance suppression in height order.
std::vector<int> maxima(const Vec& y,int l,int r,double height,int distance) {
    std::vector<int> peaks;
    for (int i=l+1; i<r; ++i) {
        if (y[i]<height || y[i]<=y[i-1]) continue;
        int a=i;
        while (i<r && y[i+1]==y[i]) ++i;
        if (i<r && y[i]>y[i+1]) peaks.push_back((a+i)/2);
    }
    if (distance<=1 || peaks.size()<2) return peaks;
    std::sort(peaks.begin(),peaks.end(),[&](int i,int j){
        return y[i]==y[j] ? i>j : y[i]>y[j];
    });
    std::set<int> kept;
    for (int a:peaks) {
        auto it=kept.lower_bound(a);
        if (it!=kept.end() && *it-a<distance) continue;
        if (it!=kept.begin() && a-*std::prev(it)<distance) continue;
        kept.insert(a);
    }
    return {kept.begin(),kept.end()};
}

struct Track {
    double mz;
    std::map<int,double> values;
};

template<class T>
std::vector<size_t> massCuts(const std::vector<T>& pts,size_t begin,size_t end,double tol) {
    std::vector<size_t> cuts{begin};
    if (pts[end-1].mz-pts[begin].mz>=2*tol) {
        double base=std::floor(pts[begin].mz*1e4);
        int distance=int(tol*1e4);
        Vec counts(size_t(std::floor(pts[end-1].mz*1e4)-base)+1);
        for (size_t i=begin; i<end; ++i) ++counts[size_t(std::floor(pts[i].mz*1e4)-base)];
        Vec density=smooth(counts,std::max(2,distance/2),true);
        auto seeds=maxima(density,0,density.size()-1,0,distance);
        if (seeds.empty()) {
            size_t cut=begin+1;
            for (size_t k=cut+1; k<end; ++k)
                if (pts[k].mz-pts[k-1].mz>pts[cut].mz-pts[cut-1].mz) cut=k;
            cuts.push_back(cut);
        } else {
            size_t k=begin;
            for (size_t j=1; j<seeds.size(); ++j) {
                double mid=(base+0.5*(seeds[j-1]+seeds[j]))*1e-4;
                while (k<end && pts[k].mz<=mid) ++k;
                if (k>cuts.back() && k<end) cuts.push_back(k);
            }
        }
    }
    cuts.push_back(end);
    return cuts;
}

// Count windows containing a mass without materializing a scans-by-ions matrix.
struct ScanCoverage {
    Vec lower, upper;
    int required(double mz, int minimum) const {
        auto opened=std::upper_bound(lower.begin(),lower.end(),mz)-lower.begin();
        auto closed=std::lower_bound(upper.begin(),upper.end(),mz)-upper.begin();
        return std::min(minimum, std::max(1,int(opened-closed)));
    }
};

void resolveBin(const std::vector<Point>& pts,size_t begin,size_t end,double ppm,
                int minimum,double height,std::vector<Track>& tracks,
                const ScanCoverage& coverage, bool adaptive) {
    bool segmented=!coverage.lower.empty();
    int required=minimum;
    if (segmented && adaptive) minimum=1;
    if (end-begin<size_t(minimum)) return;
    double high=0;
    std::vector<int> scans;
    for (size_t i=begin; i<end; ++i) {
        high=std::max(high,pts[i].y);
        if (!segmented && end-begin<size_t(4*minimum)) scans.push_back(pts[i].scan);
    }
    if (high<height) return;
    if (!scans.empty()) {
        std::sort(scans.begin(),scans.end());
        bool pass=false;
        for (size_t i=minimum-1; i<scans.size(); ++i)
            if (scans[i]-scans[i-minimum+1]<=minimum+1) {pass=true; break;}
        if (!pass) return;
    }
    double tol=pts[begin].mz*ppm*1e-6;
    auto cuts=massCuts(pts,begin,end,tol);
    for (size_t k=1; k<cuts.size(); ++k) {
        size_t i=cuts[k-1],j=cuts[k],top=i;
        Track t;
        for (size_t a=i; a<j; ++a) {
            if (pts[a].y>pts[top].y) top=a;
            double& v=t.values[pts[a].scan];
            v=std::max(v,pts[a].y);
        }
        t.mz=(pts[(i+j)/2].mz+pts[(i+j-1)/2].mz+2*pts[top].mz)/4;
        if (segmented) {
            int need=adaptive ? coverage.required(t.mz,required) : required;
            if (t.values.size()<size_t(need) || pts[top].y<height) continue;
        }
        tracks.push_back(std::move(t));
    }
}

}

// [[Rcpp::export]]
List asariTracks(List spectra, double ppm, double threshold, double height, int minimum,
                 Nullable<NumericMatrix> windows = R_NilValue, bool adaptive = false) {
    ScanCoverage coverage;
    NumericMatrix limits;
    if (windows.isNotNull()) {
        limits=NumericMatrix(windows.get());
        if (limits.nrow()!=spectra.size() || limits.ncol()!=2) stop("Invalid MS1 window dimensions");
        for (int i=0;i<limits.nrow();++i) {
            coverage.lower.push_back(limits(i,0));
            coverage.upper.push_back(limits(i,1));
        }
        std::sort(coverage.lower.begin(),coverage.lower.end());
        std::sort(coverage.upper.begin(),coverage.upper.end());
    }
    std::vector<Point> points;
    for (int i=0; i<spectra.size(); ++i) {
        SEXP scan = spectra[i];
        auto collect = [&](const double* mz, const double* y, int n) {
            for (int j=0; j<n; ++j)
                if (double(float(y[j]))>threshold && mz[j]>0 && R_finite(y[j]) && R_finite(mz[j]) &&
                    (coverage.lower.empty() || (mz[j]>=limits(i,0) && mz[j]<=limits(i,1))))
                    points.push_back({mz[j], double(float(y[j])), i});
        };
        if (Rf_isMatrix(scan)) {
            NumericMatrix peaks(scan);
            if (peaks.ncol()!=2) stop("Expected two columns from mzR");
            collect(peaks.begin(), peaks.begin()+peaks.nrow(), peaks.nrow());
        } else {
            S4 spectrum(scan);
            NumericVector mz = spectrum.slot("mz"), y = spectrum.slot("intensity");
            if (mz.size()!=y.size()) stop("Inconsistent centroid arrays");
            collect(mz.begin(), y.begin(), mz.size());
        }
    }
    std::sort(points.begin(), points.end(), [](const Point& a,const Point& b){
        return a.mz < b.mz;
    });
    // Discard underpopulated millidalton bins before resolving ppm clusters.
    size_t kept=0;
    for (size_t i=0, j; i<points.size(); i=j) {
        j=i+1;
        while (j<points.size() && floor(points[j].mz*1000)==floor(points[i].mz*1000)) ++j;
        if (!coverage.lower.empty() || j-i >= size_t(minimum))
            for (size_t k=i; k<j; ++k) points[kept++]=points[k];
    }
    // Consecutive populated millidalton bins form one candidate region.
    std::vector<Track> tracks;
    size_t start=0;
    for (size_t i=1; i<=kept; ++i) {
        if (i<kept) {
            double key=floor(points[i].mz*1000), gap=key-floor(points[i-1].mz*1000);
            if (gap<=1 || gap<ppm*1e-6*key) continue;
        }
        resolveBin(points,start,i,ppm,minimum,height,tracks,coverage,adaptive);
        start=i;
        if (!(tracks.size()%1024)) checkUserInterrupt();
    }
    std::vector<double> masses, heights;
    std::vector<int> apex;
    std::vector<NumericMatrix> traces;
    auto emit=[&](const Track& t) {
        NumericMatrix trace(t.values.size(),2);
        int k=0,best=0;
        for (auto v:t.values) {
            trace(k,0)=v.first;
            trace(k,1)=v.second;
            if (v.second>trace(best,1)) best=k;
            ++k;
        }
        traces.push_back(trace);
        masses.push_back(t.mz);
        heights.push_back(trace(best,1));
        apex.push_back(int(trace(best,0))+1);
    };
    std::vector<bool> merged(tracks.size());
    std::vector<Track> sums;
    for (size_t i=1; i<tracks.size(); ++i) {
        if (tracks[i].mz-tracks[i-1].mz>=tracks[i].mz*ppm*1e-6) continue;
        merged[i]=merged[i-1]=true;
        Track t=tracks[i];
        t.mz=(t.mz+tracks[i-1].mz)/2;
        for (auto v:tracks[i-1].values) t.values[v.first]+=v.second;
        sums.push_back(std::move(t));
    }
    for (size_t i=0; i<tracks.size(); ++i) if (!merged[i]) emit(tracks[i]);
    for (auto& t:sums) emit(t);
    return List::create(_["mz"]=masses,_["height"]=heights,_["apex"]=apex,_["trace"]=traces);

}

namespace {
using Ids=std::vector<int>;
Ids rankValues(const Vec& values,bool descending=false) {
    Ids order(values.size());
    std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](int a,int b){
        return descending ? values[a]>values[b] : values[a]<values[b];
    });
    return order;
}

// flatten_tuplelist constructs a Python set of non-negative track indices.
// Its traversal order matters because Asari scores adjacent landmark masses
// in that order. Reproduce CPython integer placement and growth here.
Ids landmarkOrder(const Ids& first,const Ids& second) {
    Ids table(8,-1),out;
    size_t used=0;
    auto insert=[&](int key) {
        size_t mask=table.size()-1,perturb=key,i=key&mask;
        for (;;) {
            size_t end=i+9<=mask ? i+9 : i;
            for (size_t j=i;j<=end;++j) {
                if (table[j]==key) return false;
                if (table[j]<0) {table[j]=key; return true;}
            }
            perturb>>=5;
            i=(i*5+1+perturb)&mask;
        }
    };
    for (const Ids* list:{&first,&second}) for (int key:*list) {
        if (!insert(key)) continue;
        if (++used*5<(table.size()-1)*3) continue;
        size_t size=8;
        while (size<=used*(used>50000 ? 2 : 4)) size*=2;
        Ids old(size,-1);
        old.swap(table);
        for (int v:old) if (v>=0) insert(v);
    }
    for (int v:table) if (v>=0) out.push_back(v);
    return out;
}

struct Anchors {
    int pairs=0;
    Ids ids;
    Anchors(const Vec& mz,double tol) {
        auto order=rankValues(mz);
        Ids first,second;
        for (double shift:{1.003355,21.9820}) for (int i=0;i<int(mz.size());++i) {
            double target=mz[i]+shift;
            auto it=std::lower_bound(order.begin(),order.end(),target,
                [&](int k,double x){return mz[k]<x;});
            if (it!=order.begin() && (it==order.end() || target-mz[*(it-1)]<=mz[*it]-target)) --it;
            if (it!=order.end() && std::abs(mz[*it]-target)<target*tol) {
                ++pairs; first.push_back(i); second.push_back(*it);
            }
        }
        ids=landmarkOrder(first,second);
    }
};

// Match adjacent masses, rejecting ambiguous anchor matches and resolving
// conflicts by distance when filling each intensity tier.
using Matches=std::vector<std::pair<int,int>>;
Matches matchMass(const Vec& a,const Vec& b,const Ids& x,const Ids& y,double tol,bool anchors) {
    std::vector<Ion> ions;
    for (int i:x) ions.push_back({a[i],0,i});
    for (int j:y) ions.push_back({b[j],1,j});
    std::stable_sort(ions.begin(),ions.end(),[](const Ion& a,const Ion& b){return a.mz<b.mz;});
    Matches matches;
    double previous=0;
    for (size_t k=1;k<ions.size();++k) {
        Ion u=ions[k-1],v=ions[k];
        double gap=v.mz-u.mz,limit=v.mz*tol;
        if (u.sample==v.sample || gap>=limit) continue;
        if (anchors && k+1<ions.size() && ions[k+1].mz-v.mz<=limit) continue;
        if (u.sample) std::swap(u,v);
        if (!matches.empty() && (matches.back().first==u.track || matches.back().second==v.track)) {
            if (gap>=previous) continue;
            matches.pop_back();
        }
        matches.emplace_back(u.track,v.track);
        previous=gap;
    }
    return matches;
}
// Large studies are binned across samples in descending intensity tiers.
// Defer competing tracks from the same sample to the next tier.
void centroidGrid(const std::vector<Vec>& mz,const std::vector<Vec>& high,double tol,
                  Vec& mass,std::vector<Ids>& rows) {
    int ns=mz.size();
    Vec counts;
    for (const auto& v:mz) if (!v.empty()) counts.push_back(v.size());
    if (counts.empty()) return;
    std::sort(counts.begin(),counts.end());
    int step=std::min(5000,std::max(500,int((counts[counts.size()/2]+counts[(counts.size()-1)/2])/10)));
    std::vector<std::vector<Ion>> tiers;
    for (int s=0;s<ns;++s) {
        auto order=rankValues(high[s],true);
        Ids rank(order.size());
        for (size_t k=0;k<order.size();++k) rank[order[k]]=k;
        for (size_t j=0;j<order.size();++j) {
            size_t t=rank[j]/step;
            if (tiers.size()<=t) tiers.resize(t+1);
            tiers[t].push_back({mz[s][j],s,int(j)});
        }
    }
    struct Candidate {double gap; int row; size_t index;};
    std::vector<Ion> deferred;
    for (size_t t=0;t<tiers.size()+10;++t) {
        checkUserInterrupt();
        std::vector<Ion> input;
        if (t<tiers.size()) input.swap(tiers[t]);
        input.insert(input.end(),deferred.begin(),deferred.end());
        deferred.clear();
        if (input.empty()) break;
        auto order=rankValues(mass);
        std::vector<Candidate> candidates;
        for (size_t i=0;i<input.size();++i) {
            double v=input[i].mz;
            int k=std::lower_bound(order.begin(),order.end(),v,
                [&](int a,double b){return mass[a]<b;})-order.begin();
            for (int j:{k-1,k}) if (j>=0 && j<int(order.size())) {
                double gap=std::abs(mass[order[j]]-v);
                if (gap<v*tol) candidates.push_back({gap,order[j],i});
            }
        }
        std::stable_sort(candidates.begin(),candidates.end(),
            [](const Candidate& a,const Candidate& b){return a.gap<b.gap;});
        std::vector<bool> used(input.size());
        for (auto c:candidates) {
            Ion v=input[c.index];
            if (used[c.index] || rows[c.row][v.sample]) continue;
            rows[c.row][v.sample]=v.track+1;
            used[c.index]=true;
        }
        std::vector<Ion> pool;
        for (size_t i=0;i<input.size();++i) if (!used[i]) pool.push_back(input[i]);
        std::stable_sort(pool.begin(),pool.end(),[](const Ion& a,const Ion& b){
            return a.mz==b.mz ? a.track<b.track : a.mz<b.mz;
        });
        for (size_t i=0,j;i<pool.size();i=j) {
            j=i+1;
            while (j<pool.size() && pool[j].mz-pool[j-1].mz<pool[j-1].mz*tol) ++j;
            auto cuts=massCuts(pool,i,j,pool[i].mz*tol);
            for (size_t k=1;k<cuts.size();++k) {
                size_t a=cuts[k-1],b=cuts[k];
                double center=(pool[(a+b)/2].mz+pool[(a+b-1)/2].mz)/2;
                mass.push_back(center);
                rows.emplace_back(ns,0);
                std::stable_sort(pool.begin()+a,pool.begin()+b,[&](const Ion& x,const Ion& y){
                    return std::abs(x.mz-center)<std::abs(y.mz-center);
                });
                for (size_t h=a;h<b;++h) {
                    Ion v=pool[h];
                    if (rows.back()[v.sample]) deferred.push_back(v);
                    else rows.back()[v.sample]=v.track+1;
                }
            }
        }
    }
    for (Ion v:deferred) {
        mass.push_back(v.mz);
        rows.emplace_back(ns,0); rows.back()[v.sample]=v.track+1;
    }
}

}

// [[Rcpp::export]]
List asariGrid(List samples,List params) {
    double tol=as<double>(params["mz_tolerance_ppm"])*1e-6;
    double correction=params["correction_tolerance_ppm"];
    int ns=samples.size(),ref=0;
    std::vector<Vec> mz,high;
    std::vector<Anchors> anchors;
    for (int s=0;s<ns;++s) {
        List sample=samples[s];
        mz.push_back(as<Vec>(sample["mz"]));
        high.push_back(as<Vec>(sample["height"]));
        anchors.emplace_back(mz.back(),tol);
        if (anchors[s].pairs>=anchors[ref].pairs) ref=s;
    }
    Vec mass=mz[ref],intensity=high[ref],shifts(ns);
    Ids landmarks=anchors[ref].ids;
    std::vector<Ids> rows(mass.size(),Ids(ns));
    for (size_t i=0;i<mass.size();++i) rows[i][ref]=i+1;
    List satellites(ns);
    if (ns>as<int>(params["project_sample_number_small"])) {
        mass.clear(); rows.clear();
        centroidGrid(mz,high,tol,mass,rows);
        landmarks=Anchors(mass,tol).ids;
    } else for (int s=0;s<ns;++s) if (s!=ref) {
        checkUserInterrupt();
        Vec& m=mz[s];
        auto pairs=matchMass(mass,m,landmarks,anchors[s].ids,tol,true);
        if (pairs.size()>std::max(10.,0.2*landmarks.size())) {
            double delta=0;
            for (auto ij:pairs) {
                double a=mass[ij.first],b=m[ij.second];
                delta+=(b-a)/std::max(a,b);
            }
            delta/=pairs.size();
            if (std::abs(delta)*1e6>correction) {
                shifts[s]=delta*1e6;
                for (double& v:m) v/=1+delta;
                pairs=matchMass(mass,m,landmarks,anchors[s].ids,tol,true);
            }
        }
        std::vector<bool> done(m.size());
        auto assign=[&](const Matches& matches){
            for (auto ij:matches) {
                rows[ij.first][s]=ij.second+1;
                done[ij.second]=true;
            }
        };
        assign(pairs);
        auto x=rankValues(intensity,true),y=rankValues(high[s],true);
        size_t step=std::min(size_t(5000),std::max(size_t(500),m.size()/5));
        for (size_t k=0;k<std::max(x.size(),y.size());k+=step) {
            Ids a,b;
            for (size_t i=0;i<std::min(x.size(),k+step);++i) if (!rows[x[i]][s]) a.push_back(x[i]);
            for (size_t i=0;i<std::min(y.size(),k+step);++i) if (!done[y[i]]) b.push_back(y[i]);
            if (!a.empty() && !b.empty()) assign(matchMass(mass,m,a,b,tol,false));
        }
        std::map<double,int> mapped;
        for (size_t i=0;i<mass.size();++i) if (rows[i][s]) mapped[mass[i]]=rows[i][s]-1;
        Ids extra;
        for (size_t j=0;j<m.size();++j) if (!done[j] && !mapped.empty()) {
            auto it=mapped.lower_bound(m[j]);
            if (it!=mapped.begin() && (it==mapped.end() || m[j]-std::prev(it)->first<=it->first-m[j])) --it;
            if (std::abs(it->first-m[j])<m[j]*tol && high[s][j]<0.1*high[s][it->second]) {
                extra.push_back(it->second+1); extra.push_back(j+1);
                done[j]=true;
            }
        }
        satellites[s]=IntegerMatrix(2,extra.size()/2,extra.begin());
        for (size_t i=0;i<mass.size();++i) if (rows[i][s]) {
            int j=rows[i][s]-1;
            mass[i]=(mass[i]+m[j])*0.5;
            intensity[i]=std::max(intensity[i],high[s][j]);
        }
        std::sort(anchors[s].ids.begin(),anchors[s].ids.end());
        for (size_t j=0;j<m.size();++j) if (!done[j]) {
            if (std::binary_search(anchors[s].ids.begin(),anchors[s].ids.end(),int(j)))
                landmarks.push_back(mass.size());
            mass.push_back(m[j]); intensity.push_back(high[s][j]);
            rows.emplace_back(ns,0); rows.back()[s]=j+1;
        }
    }
    // Merge close rows only if their sample sets are disjoint.
    Ids parent(mass.size(),-1);
    bool merge=params["merge_complementary_rows"];
    int last=-1,count=0;
    for (int i:rankValues(mass)) {
        int n=0;
        bool join=merge && last>=0 && mass[i]-mass[last]<mass[last]*tol;
        for (int s=0;s<ns;++s) if (rows[i][s]) {
            ++n;
            if (join && rows[last][s]) join=false;
        }
        if (join) {
            for (int s=0;s<ns;++s) if (rows[i][s]) rows[last][s]=rows[i][s];
            mass[last]=(count*mass[last]+n*mass[i])/(count+n);
            count+=n;
        } else {last=i; count=n;}
        parent[i]=last;
    }
    Vec out;
    Ids ids(mass.size()),data;
    for (size_t i=0;i<mass.size();++i) {
        int root=parent[i];
        if (ids[root]) continue;
        out.push_back(mass[root]); ids[root]=out.size();
        data.insert(data.end(),rows[root].begin(),rows[root].end());
    }
    for (int& i:landmarks) i=ids[parent[i]];
    if (mass.size()!=out.size()) {
        std::sort(landmarks.begin(),landmarks.end());
        landmarks.erase(std::unique(landmarks.begin(),landmarks.end()),landmarks.end());
    }
    IntegerMatrix grid(ns,out.size(),data.begin());
    return List::create(_["mz"]=out,_["index"]=grid,_["reference"]=ref+1,
        _["mass_shift_ppm"]=shifts,_["landmarks"]=landmarks,
        _["satellites"]=satellites);
}

namespace {
// Gaussian grid search followed by two Gauss-Newton updates (peaks.py).
// Solve the three normal equations with partial pivoting.
bool solve(double a[3][4],double delta[3]) {
    for (int i=0;i<3;++i) {
        int pivot=i;
        for (int j=i+1;j<3;++j) if (std::abs(a[j][i])>std::abs(a[pivot][i])) pivot=j;
        if (!a[pivot][i]) return false;
        for (int k=i;k<4;++k) std::swap(a[i][k],a[pivot][k]);
        for (int j=i+1;j<3;++j) {
            double factor=a[j][i]/a[i][i];
            for (int k=i;k<4;++k) a[j][k]-=factor*a[i][k];
        }
    }
    for (int i=2;i>=0;--i) {
        double v=a[i][3];
        for (int j=i+1;j<3;++j) v-=a[i][j]*delta[j];
        delta[i]=v/a[i][i];
    }
    return true;
}

double shape(const Vec& y,int l,int a,int r,double& sigma) {
    double sum=0,square=0,best=R_PosInf,mu=a,amp=0;
    int above=0;
    double half=*std::max_element(y.begin()+l,y.begin()+r+1)/2;
    for (int i=l;i<=r;++i) {
        sum+=y[i]; square+=y[i]*y[i]; above+=y[i]>=half;
    }
    double variance=square-sum*sum/(r-l+1);
    if (variance<=0) return 0;
    for (int k=0;k<6;++k) {
        double s=above/2.3548*0.6*std::pow(5.,k/5.);
        for (int m=a-3;m<=a+3;++m) {
            double xy=0,xx=0;
            for (int i=l;i<=r;++i) {
                double d=(i-m)/s,g=std::exp(-0.5*d*d);
                xy+=g*y[i]; xx+=g*g;
            }
            double err=square-xy*xy/xx;
            if (err<best) {best=err; mu=m; sigma=s; amp=xy/xx;}
        }
    }
    for (int step=0;step<2;++step) {
        double eq[3][4]={},delta[3];
        for (int i=l;i<=r;++i) {
            double d=(i-mu)/sigma,g=std::exp(-0.5*d*d);
            double J[]={g,amp*g*d/sigma,amp*g*d*d/sigma,y[i]-amp*g};
            for (int j=0;j<3;++j) for (int k=0;k<4;++k) eq[j][k]+=J[j]*J[k];
        }
        if (!solve(eq,delta) || sigma+delta[2]==0) break;
        double err=0;
        for (int i=l;i<=r;++i) {
            double d=(i-mu-delta[1])/(sigma+delta[2]);
            double residual=(amp+delta[0])*std::exp(-0.5*d*d)-y[i];
            err+=residual*residual;
        }
        if (!(err<best)) break;
        best=err; amp+=delta[0]; mu+=delta[1]; sigma+=delta[2];
    }
    sigma=std::abs(sigma);
    return 1-best/variance;
}

// Prominence bases and linearly interpolated half-prominence width.
bool bounds(const Vec& y,int a,int start,int end,int window,double threshold,int width,int& l,int& r) {
    l=r=a;
    for (int i=a-1;i>=start && a-i<=window/2 && y[i]<=y[a];--i)
        if (y[i]<y[l]) l=i;
    for (int i=a+1;i<=end && i-a<=window/2 && y[i]<=y[a];++i)
        if (y[i]<y[r]) r=i;
    double prominence=y[a]-std::max(y[l],y[r]);
    if (prominence<threshold || prominence<=0) return false;
    double half=y[a]-prominence/2;
    int u=a,v=a;
    while (u>l && y[u]>half) --u;
    while (v<r && y[v]>half) ++v;
    return (v-u)-(half-y[u])/(y[u+1]-y[u])-(half-y[v])/(y[v-1]-y[v])>=width;
}

void cleanup(std::vector<Peak>& roi,std::vector<Peak>& peaks) {
    for (size_t i=0,j;i<roi.size();i=j) {
        j=i+1;
        while (j<roi.size()) {
            auto& p=roi[j-1]; auto& q=roi[j];
            if ((q.right>p.right ? p.right-q.left : q.right-p.left)<=3) break;
            ++j;
        }
        if (j-i==2) {
            auto& p=roi[i]; auto& q=roi[i+1];
            int bases[]={p.left,p.right,q.left,q.right};
            std::sort(bases,bases+4);
            p.left=bases[0]; p.right=bases[1]; q.left=bases[2]; q.right=bases[3];
            for (size_t k=i;k<j;++k) {
                Peak& t=roi[k];
                if (t.apex<=t.left || t.apex>=t.right) t.apex=(t.left+t.right)/2;
                peaks.push_back(t);
            }
        } else {
            Peak t=roi[i];
            int l=t.left,r=t.right;
            for (size_t k=i+1;k<j;++k) {
                if (roi[k].right-roi[k].left>t.right-t.left) t=roi[k];
                l=std::min(l,roi[k].left); r=std::max(r,roi[k].right);
            }
            t.left=l; t.right=r;
            peaks.push_back(t);
        }
    }
}

double quantile(Vec v,double fraction) {
    double x=(v.size()-1)*fraction;
    size_t k=size_t(x);
    std::nth_element(v.begin(),v.begin()+k,v.end());
    if (k==x) return v[k];
    return v[k]+(x-k)*(*std::min_element(v.begin()+k+1,v.end())-v[k]);
}

// NumPy sums float32 tracks in blocks with eight accumulators.
float trackSum(const Vec& y,int l,int n) {
    if (n>128) {
        int half=(n/2)/8*8;
        return trackSum(y,l,half)+trackSum(y,l+half,n-half);
    }
    float v[8]={};
    int i=0;
    for (;i+8<=n;i+=8) for (int j=0;j<8;++j) v[j]+=float(y[l+i+j]);
    float sum=((v[0]+v[1])+(v[2]+v[3]))+((v[4]+v[5])+(v[6]+v[7]));
    for (;i<n;++i) sum+=float(y[l+i]);
    return sum;
}

std::vector<Peak> detect(const Vec& raw,double height,int width,int window,double low,
                         double sn,double fit,double ratio,double minProminence) {
    int n=raw.size();
    std::vector<Peak> peaks;
    double high=*std::max_element(raw.begin(),raw.end());
    if (high<=low) return peaks;
    double scale=std::max(1.,high/1e8),base=low,noise=low;
    Vec y=raw;
    if (scale!=1) for (double& v:y) v=float(v)/float(scale);
    high/=scale;
    double median=quantile(y,0.5);
    if (median>low) {
        if (median>10*height && std::count_if(y.begin(),y.end(),[&](double v){return v>low;})>n/2) {
            double mean=std::accumulate(y.begin(),y.end(),0.)/n,mid=(n-1)*0.5,num=0,den=0;
            for (int i=0;i<n;++i) {num+=(i-mid)*y[i]; den+=(i-mid)*(i-mid);}
            for (int i=0;i<n;++i) y[i]-=mean+(i-mid)*num/den;
        }
        double cut=low+quantile(y,0.25),sum=0,sq=0,count=0;
        for (double v:y) if (v<cut) {sum+=v; sq+=v*v; ++count;}
        if (count) {
            base=std::max(low,sum/count);
            noise=std::max(low,std::sqrt(std::max(0.,sq/count-sum*sum/count/count)));
        }
    }
    if (scale>1 || high>1000*height) y=smooth(y,width*3,false);
    else if (100*noise>high || high<10*height) y=smooth(y,width+2,false);
    for (double& v:y) v=std::max(0.f,float(v)-float(base));
    height=std::max(height,high*ratio)-base;
    for (int i=0;i<n;) {
        if (y[i]<=noise) {++i; continue;}
        int start=i,end=i;
        while (++i<n && i-end<=2) if (y[i]>noise) end=i;
        if (end-start+1<width+2) continue;
        if (end-start+1<3*width) {start=std::max(0,start-3); end=std::min(n-1,end+3);}
        double maximum=*std::max_element(y.begin()+start,y.begin()+end+1);
        double threshold=std::max({minProminence,0.02*maximum,0.33*height,2*noise});
        if (maximum<height || maximum<threshold) continue;
        auto candidates=maxima(y,start,end,height,width);
        std::vector<Peak> roi;
        for (int w:{window,2*n}) {
            bool found=false;
            for (int a:candidates) {
                int l,r;
                if (!bounds(y,a,start,end,w,threshold,width,l,r)) continue;
                found=true;
                if (r-l<width+2) continue;
                double sigma=1,quality=shape(y,l,a,r,sigma);
                if (quality<=fit) continue;
                int radius=int(std::min(double(n),6*std::max(sigma,double(width))));
                l=std::max(l,a-radius); r=std::min(r,a+radius);
                double area=std::trunc(trackSum(y,l,r-l+1));
                roi.push_back({a,l,r,0,quality,std::trunc(y[a]),area,0});
            }
            if (found || end-start+1<=window) break;
        }
        cleanup(roi,peaks);
    }
    if (peaks.empty()) return peaks;
    std::vector<bool> mask(n);
    for (const auto& t:peaks) std::fill(mask.begin()+t.left,mask.begin()+t.right+1,true);
    std::vector<int> background;
    for (int i=0;i<n;++i) if (!mask[i]) background.push_back(i);
    std::vector<Peak> accepted;
    for (auto t:peaks) {
        int total=0,inside=0;
        for (int i=0;i<n;++i) if (y[i]>t.height/2) {++total; inside+=mask[i];}
        t.selectivity=double(inside)/std::max(1,total);
        // Python slices after insertion of the apex into the non-peak scan list.
        int center=std::lower_bound(background.begin(),background.end(),t.apex)-background.begin();
        int len=background.size()+1,count=0;
        auto clip=[&](int x){return x<0 ? std::max(0,len+x) : std::min(x,len);};
        double sum=0;
        for (int first:{center-130,center+30}) for (int k=clip(first);k<clip(first+100);++k) {
            int j=k==center ? t.apex : background[k-(k>center)];
            sum+=raw[j]+1; ++count;
        }
        double level=count ? std::max(low,sum/count) : noise;
        t.height=t.height*scale+base;
        t.sn=std::trunc(t.height/std::max(1.,level));
        t.height=std::trunc(t.height);
        if (t.sn>=sn) accepted.push_back(t);
    }
    return accepted;
}

}

// [[Rcpp::export]]
IntegerVector asariLandmarks(List traces,IntegerVector ids,int scans,double height) {
    IntegerVector result(ids.size());
    Vec y(scans);
    for (int k=0;k<ids.size();++k) if (ids[k]) {
        NumericMatrix t=traces[ids[k]-1];
        std::fill(y.begin(),y.end(),0);
        double high=0;
        for (int j=0;j<t.nrow();++j) {
            y[int(t(j,0))]=t(j,1);
            high=std::max(high,t(j,1));
        }
        if (high<=height) continue;
        for (int a:maxima(y,0,scans-1,height,1)) {
            int l,r;
            if (!bounds(y,a,0,scans-1,2*scans,0.2*high,3,l,r)) continue;
            if (result[k]) {result[k]=0; break;}
            result[k]=a+1;
        }
    }
    return result;
}

// Local linear regression with tricube distance weights and robust residual
// weights, evaluated directly at each scan as in statsmodels LOWESS(xvals).
// [[Rcpp::export]]
NumericVector asariLowess(NumericVector x,NumericVector y,int scans,double frac,int iterations) {
    int n=x.size(),k=std::max(2,int(n*frac+1e-10));
    Vec robust(n,1),residual(n),weights(k);
    auto predict=[&](double v) {
        int lo=0,hi=n-k;
        while (lo<hi) {
            int mid=(lo+hi)/2;
            if (v>(x[mid]+x[mid+k])/2) lo=mid+1;
            else hi=mid;
        }
        double radius=std::max(v-x[lo],x[lo+k-1]-v),sum=0,mean=0;
        int positive=0;
        for (int j=0;j<k;++j) {
            double d=radius ? std::abs(x[lo+j]-v)/radius : 0;
            double w=1-d*d*d;
            weights[j]=w*w*w*robust[lo+j];
            if (weights[j]>1e-12) ++positive;
            sum+=weights[j]; mean+=weights[j]*x[lo+j];
        }
        if (positive<2) return NA_REAL;
        mean/=sum;
        double variance=0,fit=0;
        for (int j=0;j<k;++j) {
            double d=x[lo+j]-mean;
            variance+=weights[j]*d*d;
        }
        variance=std::max(1e-12,variance/sum);
        for (int j=0;j<k;++j)
            fit+=weights[j]/sum*(1+(v-mean)*(x[lo+j]-mean)/variance)*y[lo+j];
        return fit;
    };
    for (int step=0;step<iterations;++step) {
        checkUserInterrupt();
        for (int j=0;j<n;++j) {
            double fit=predict(x[j]);
            residual[j]=R_finite(fit) ? std::abs(fit-y[j]) : 0;
        }
        double scale=6*quantile(residual,0.5);
        for (int j=0;j<n;++j) {
            double d=scale ? std::min(1.,residual[j]/scale) : double(residual[j]>0);
            robust[j]=(1-d*d)*(1-d*d);
        }
    }
    NumericVector result(scans);
    for (int i=0;i<scans;++i) result[i]=predict(i);
    return result;
}

// [[Rcpp::export]]
List asariQuantify(List samples, IntegerMatrix grid, List mapping, int scans, List params) {
    int ns=samples.size();
    double height=params["min_peak_height"], sn=params["signal_noise_ratio"];
    double fit=params["gaussian_shape"], ratio=params["min_peak_ratio"];
    double noise=params["min_intensity_threshold"], prom=params["min_prominence_threshold"];
    int width=params["min_timepoints"], window=params["wlen"];
    width=int(std::nearbyint(width*0.5));
    std::vector<List> traces;
    std::vector<Ids> reverse;
    std::vector<std::vector<Ids>> targets;
    for (int s=0; s<ns; ++s) {
        List sample=samples[s];
        traces.push_back(sample["trace"]);
        List map=mapping[s];
        IntegerVector src=map["source"];
        reverse.push_back(as<Ids>(map["reverse"]));
        targets.emplace_back(scans);
        for (int i=0;i<src.size();++i) if (src[i]>=0) targets[s][src[i]].push_back(i);
    }
    std::vector<double> y(scans), features, measurements;
    // Python numbers features before filtering and merging. These labels
    // are the final tie breaker during Khipu graph selection.
    Ids featureNumbers;
    int number=0;
    for (int g=0; g<grid.ncol(); ++g) {
        if (g%512==0) checkUserInterrupt();
        std::fill(y.begin(),y.end(),0);
        for (int s=0; s<ns; ++s) if (grid(s,g)) {
            NumericMatrix t=traces[s][grid(s,g)-1];
            for (int k=0; k<t.nrow(); ++k) {
                for (int pos:targets[s][int(t(k,0))]) y[pos]=float(y[pos]+t(k,1));
            }
        }
        for (const auto& p : detect(y,height,width,window,noise,sn,fit,ratio,prom)) {
            int id=features.size()/9+1;
            features.insert(features.end(),{double(g+1),double(p.apex+1),double(p.left+1),
                                             double(p.right+1),p.sn,p.fit,p.area,p.selectivity,p.height});
            size_t before=measurements.size();
            for (int s=0; s<ns; ++s) if (grid(s,g)) {
                NumericMatrix t=traces[s][grid(s,g)-1];
                double area=0,high=0;
                int apex=0,first=-1,last=0;
                for (int k=0; k<t.nrow(); ++k) {
                    int i=t(k,0);
                    if (i<reverse[s][p.left]) continue;
                    if (i>reverse[s][p.right]) break;
                    if (first<0) first=i;
                    last=i;
                    area+=t(k,1);
                    if (t(k,1)>high) {high=t(k,1); apex=i;}
                }
                if (area>1) measurements.insert(measurements.end(),{double(id),double(s+1),
                    double(apex+1),double(first+1),double(last+1),std::nearbyint(area),high});
            }
            if (measurements.size()==before) features.resize(features.size()-9);
            else featureNumbers.push_back(number);
            ++number;
        }
    }
    return List::create(_["numbers"]=featureNumbers,
                        _["features"]=NumericMatrix(9,features.size()/9,features.begin()),
                        _["peaks"]=NumericMatrix(7,measurements.size()/7,measurements.begin()));
}

// Sparse traces contain one row per detected scan after satellite merging.
// [[Rcpp::export]]
NumericVector asariDimsIntensity(List traces, std::string method) {
    const bool median = method == "median", trimmed = method == "trimmed_mean";
    if (!median && !trimmed && method != "mean" && method != "sum")
        stop("Unknown DIMS aggregation method");
    NumericVector out(traces.size());
    std::vector<double> work;
    for (R_xlen_t i=0; i<traces.size(); ++i) {
        if (i%4096==0) checkUserInterrupt();
        NumericMatrix trace=traces[i];
        if (trace.ncol()!=2) stop("Expected scan and intensity columns");
        int n=trace.nrow();
        if (!n) continue;
        const double *y=trace.begin()+n;
        int cut=trimmed ? n/10 : 0;
        if (median || cut) {
            work.assign(y,y+n);
            auto mid=work.begin()+n/2;
            if (median) {
                std::nth_element(work.begin(),mid,work.end());
                out[i]=n%2 ? *mid : (*mid + *std::max_element(work.begin(),mid))/2;
                continue;
            }
            std::nth_element(work.begin(),work.begin()+cut,work.end());
            std::nth_element(work.begin()+cut,work.end()-cut,work.end());
            y=work.data();
        }
        double total=std::accumulate(y+cut,y+n-cut,0.0);
        out[i]=method=="sum" ? total : total/(n-2*cut);
    }
    return out;
}
