#include <Rcpp.h>
#include <set>
#include <map>
#include <numeric>
using namespace Rcpp;

namespace {
using Trace = std::vector<double>;
double dot(const Trace& x, const Trace& y) {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
}
double eic(NumericMatrix scan, double mz, double tol) {
    auto end = scan.begin() + scan.nrow();
    auto p = std::lower_bound(scan.begin(), end, mz - tol);
    double value = 0;
    for (; p != end && *p <= mz + tol; ++p)
        value += scan(p - scan.begin(), 1);
    return value;
}
double interpolate(const NumericVector& low, const List& ms1, double t,
                   double mz, double tol) {
    auto it=std::lower_bound(low.begin(),low.end(),t);
    int j=it-low.begin();
    if (it==low.end()) return 0;
    if (*it==t) return eic(ms1[j],mz,tol);
    if (!j) return 0;
    double w=(t-low[j-1])/(low[j]-low[j-1]);
    return (1-w)*eic(ms1[j-1],mz,tol)+w*eic(ms1[j],mz,tol);
}

std::map<double,Trace> fragmentTraces(const List& aif, double ppm2,
                                      double minFragmentIntensity) {
    // Anchor each trace on a strong centroid. The first scan in the
    // block can be dominated by low-intensity background at nearby masses.
    struct Centroid { double mz, intensity; int scan; };
    std::vector<Centroid> points;
    for (int k=0; k<aif.size(); ++k) {
        NumericMatrix s=aif[k];
        for (int j=0; j<s.nrow(); ++j) {
            double m=s(j,0), v=s(j,1);
            if (v>=minFragmentIntensity && v>0 && m>0 && R_finite(m) && R_finite(v))
                points.push_back({m,v,k});
        }
    }
    std::sort(points.begin(),points.end(),[](const Centroid& a, const Centroid& b) {
        return a.intensity!=b.intensity ? a.intensity>b.intensity : a.mz<b.mz;
    });
    std::map<double,Trace> traces;
    for (const auto& point:points) {
        double m=point.mz;
        auto it=traces.lower_bound(m);
        if (it!=traces.begin() && (it==traces.end() ||
            m-std::prev(it)->first < it->first-m)) --it;
        if (it==traces.end() || std::abs(it->first-m)>m*ppm2*1e-6)
            it=traces.emplace(m,Trace(aif.size())).first;
        it->second[point.scan]+=point.intensity;
    }
    return traces;
}

struct Profile {
    int id, first, last, apex;
    double height, norm;
    Trace x;
};
}

// Targets are sorted by start time. Limit the number of output targets per
// block, including overlapping neighbours as competitors at block boundaries.
// [[Rcpp::export]]
NumericMatrix aif_fit(NumericMatrix targets, NumericVector low, List ms1,
                      NumericVector high, List aif, double ppm1, double ppm2,
                      int scans, double sn, double shape, double rtTol,
                      double minFragmentIntensity, bool singlyCharged, double ridge,
                      SEXP progress) {
    if (targets.ncol()!=4 || low.size()!=ms1.size() || high.size()!=aif.size())
        stop("Invalid AIF dimensions");
    for (List channel : {ms1, aif}) {
        for (int i=0; i<channel.size(); ++i) {
            NumericMatrix s = channel[i];
            if (s.ncol()<2 || !std::is_sorted(s.begin(), s.begin()+s.nrow()))
                stop("Expected centroid scans sorted by m/z");
        }
    }
    const int n = targets.nrow();
    std::vector<Trace> rows;
    std::vector<int> left(n), right(n);
    for (int i=0; i<n; ++i) {
        left[i] = std::lower_bound(high.begin(), high.end(), targets(i,1))-high.begin();
        right[i] = std::upper_bound(high.begin(), high.end(), targets(i,2))-high.begin();
    }
    int start=0;
    for (int b=0; b<n; ) {
        checkUserInterrupt();
        if (b && !Rf_isNull(progress)) Rcpp::as<Function>(progress)(b);
        int end=b+1, lo=left[b], hi=right[b];
        while (end<n && end-b<64 && left[end]<hi && left[end]-lo<32) {
            hi=std::max(hi,right[end]);
            ++end;
        }
        while (start<b && right[start]<=lo) ++start;
        std::vector<Profile> profiles;
        for (int i=start; i<n && left[i]<hi; ++i) {
            int l=std::max(lo,left[i]), r=std::min(hi,right[i]);
            if (r-l<scans) continue;
            Trace x(hi-lo);
            double mz=targets(i,0), tol=mz*ppm1*1e-6;
            for (int k=l; k<r; ++k)
                x[k-lo]=interpolate(low,ms1,high[k],mz,tol);
            auto peak=std::max_element(x.begin(),x.end());
            if (*peak<=0 || std::count_if(x.begin(),x.end(),[](double v){return v>0;})<scans)
                continue;
            double height=*peak;
            int apex=peak-x.begin();
            for (double& v:x) v/=height;
            profiles.push_back({i,l-lo,r-lo,apex,height,dot(x,x),std::move(x)});
        }
        if (profiles.empty()) { b=end; continue; }

        List block = aif[Range(lo,hi-1)];
        auto traces = fragmentTraces(block, ppm2, minFragmentIntensity);
        for (const auto& entry:traces) {
            const Trace& y=entry.second;
            if (std::count_if(y.begin(),y.end(),[](double v){return v>0;})<scans) continue;
            std::vector<const Profile*> active;
            Trace cors, delays, observed;
            for (const auto& p:profiles) {
                // Apply the charge assumption before fitting so invalid
                // candidates cannot absorb signal from other precursors.
                if (singlyCharged && entry.first >= targets(p.id,0)*(1-(ppm1+ppm2)*1e-6))
                    continue;
                double sx=0,sy=0,yy=0,xy=0;
                int count=0, apex=p.first;
                for (int k=p.first;k<p.last;++k) {
                    sx+=p.x[k]; sy+=y[k]; yy+=y[k]*y[k]; xy+=p.x[k]*y[k];
                    count+=y[k]>0;
                    if (y[k]>y[apex]) apex=k;
                }
                if (count<scans) continue;
                double len=p.last-p.first;
                double variance=(p.norm-sx*sx/len)*(yy-sy*sy/len);
                if (variance<=0) continue;
                double cor=(xy-sx*sy/len)/std::sqrt(variance);
                double delay=std::abs(apex-p.apex)/len;
                if (cor<shape || delay>rtTol) continue;
                Trace tmp(y.begin()+p.first,y.begin()+p.last);
                auto q=tmp.begin()+tmp.size()/5;
                std::nth_element(tmp.begin(),q,tmp.end());
                if (y[apex]<sn*(*q)) continue;
                active.push_back(&p);
                cors.push_back(cor); delays.push_back(delay); observed.push_back(y[apex]);
            }
            if (active.empty()) continue;
            // Cyclic coordinate descent on peak-normalized precursor profiles.
            Trace residual=y, beta(active.size());
            double scale=*std::max_element(observed.begin(),observed.end());
            int iter=0;
            for (;iter<300;++iter) {
                double change=0;
                for (size_t j=0;j<active.size();++j) {
                    const Profile& p=*active[j];
                    double next=std::max(0.,(beta[j]+dot(p.x,residual)/p.norm)/(1+ridge));
                    double delta=next-beta[j];
                    for (int k=p.first;k<p.last;++k) residual[k]-=delta*p.x[k];
                    beta[j]=next;
                    change=std::max(change,std::abs(delta));
                }
                if (change<1e-7*scale) break;
            }
            for (size_t j=0;j<active.size();++j) {
                const Profile& p=*active[j];
                if (p.id<b || p.id>=end) continue;
                bool ambiguous=iter==300;
                for (const auto* other:active)
                    if (other!=&p && dot(p.x,other->x)>.995*std::sqrt(p.norm*other->norm))
                        ambiguous=true;
                double err=0,total=0;
                for (int k=p.first;k<p.last;++k) {
                    err+=residual[k]*residual[k]; total+=y[k]*y[k];
                }
                rows.push_back({targets(p.id,3),entry.first,beta[j],p.height,
                    observed[j],cors[j],delays[j],std::sqrt(err/total),double(ambiguous)});
            }
        }
        b=end;
    }
    NumericMatrix out(rows.size(),9);
    for (size_t i=0;i<rows.size();++i)
        for (int j=0;j<9;++j) out(i,j)=rows[i][j];
    colnames(out)=CharacterVector::create("feature","mz","intensity","precursor",
        "observed","shape","delay","residual","ambiguous");
    return out;
}

// Input rows sorted by feature then fragment mass. Use observed intensities,
// since regression coefficients already depend on the precursor profiles.
// [[Rcpp::export]]
NumericVector aif_sample_cor(NumericVector feature, NumericVector mass,
                             NumericVector file, NumericVector x, NumericVector y,
                             double ppm, int minSamples) {
    int n=feature.size();
    if (mass.size()!=n || file.size()!=n || x.size()!=n || y.size()!=n)
        stop("Mismatched AIF assignment columns");
    NumericVector result(n,NA_REAL);
    for (int i=0,j; i<n; i=j) {
        j=i+1;
        while (j<n && feature[j]==feature[i] && mass[j]<=mass[i]*(1+ppm*1e-6)) ++j;
        if (j-i<minSamples) continue;
        std::set<double> files;
        double mx=0,my=0,xx=0,xy=0,yy=0;
        for (int k=i;k<j;++k) {
            files.insert(file[k]);
            double dx=x[k]-mx, dy=y[k]-my;
            mx+=dx/(k-i+1);
            my+=dy/(k-i+1);
            xx+=dx*(x[k]-mx);
            xy+=dx*(y[k]-my);
            yy+=dy*(y[k]-my);
        }
        if (int(files.size())==j-i && xx>0 && yy>0)
            std::fill(result.begin()+i,result.begin()+j,xy/std::sqrt(xx*yy));
    }
    return result;
}

namespace {
// Stability under deletion of any one file guards against a single
// high-abundance run driving an apparent cross-sample association.
double correlation(const Trace& x, const Trace& y, int omit=-1) {
    double mx=0,my=0,xx=0,xy=0,yy=0;
    int n=0;
    for (int i=0;i<int(x.size());++i) {
        if (i==omit) continue;
        double dx=x[i]-mx, dy=y[i]-my;
        ++n;
        mx+=dx/n;
        my+=dy/n;
        xx+=dx*(x[i]-mx);
        xy+=dx*(y[i]-my);
        yy+=dy*(y[i]-my);
    }
    return xx>0 && yy>0 ? xy/std::sqrt(xx*yy) : -1;
}
}

// At most one observation per file, selected using MS1 alone. This is a
// marginal association, not a per-sample deconvolution of competing ions.
// [[Rcpp::export]]
NumericMatrix aif_pool(NumericMatrix targets, List lowRT, List ms1, List highRT,
                       List high, double ppm1, double ppm2, double threshold,
                       bool singlyCharged, int minSamples, double cutoff,
                       SEXP progress) {
    if (targets.ncol()!=4 || lowRT.size()!=ms1.size() || lowRT.size()!=high.size() ||
        high.size()!=highRT.size() || minSamples<5) stop("Invalid pooled AIF inputs");
    std::vector<Trace> rows;
    for (int i=0;i<targets.nrow();++i) {
        if (i%64==0) checkUserInterrupt();
        if (i && !Rf_isNull(progress)) Rcpp::as<Function>(progress)(i);
        double mz=targets(i,0);
        Trace precursor;
        List selected(high.size());
        std::vector<bool> sparse;
        for (int j=0;j<high.size();++j) {
            NumericVector low=lowRT[j], times=highRT[j];
            List scans=ms1[j], frag=high[j];
            if (low.size()!=scans.size() || times.size()!=frag.size()) stop("AIF scan/time mismatch");
            auto a=std::lower_bound(times.begin(),times.end(),targets(i,1));
            auto b=std::upper_bound(a,times.end(),targets(i,2));
            double best=0;
            int index=-1;
            for (auto t=a;t!=b;++t) {
                double value=interpolate(low,scans,*t,mz,mz*ppm1*1e-6);
                if (value>best) { best=value; index=t-times.begin(); }
            }
            if (index<0) continue;
            selected[precursor.size()]=frag[index];
            precursor.push_back(best);
            sparse.push_back(b-a<=2);
        }
        if (int(precursor.size())<minSamples ||
            std::find(sparse.begin(),sparse.end(),true)==sparse.end()) continue;
        List block=selected[Range(0,int(precursor.size())-1)];
        auto traces=fragmentTraces(block,ppm2,threshold);
        for (const auto& entry:traces) {
            if (singlyCharged && entry.first>=mz*(1-(ppm1+ppm2)*1e-6)) continue;
            Trace x,y;
            int sparseFiles=0;
            for (size_t j=0;j<precursor.size();++j) {
                if (entry.second[j]<=0) continue;
                x.push_back(precursor[j]);
                y.push_back(entry.second[j]);
                sparseFiles+=sparse[j];
            }
            if (!sparseFiles || int(x.size())<minSamples) continue;
            double r=correlation(x,y);
            if (r<cutoff) continue;
            double worst=1;
            for (int j=0;j<int(x.size()) && worst>=cutoff;++j)
                worst=std::min(worst,correlation(x,y,j));
            if (worst<cutoff) continue;
            double slope=dot(x,y)/(1.05*dot(x,x));
            double err=0;
            for (size_t j=0;j<x.size();++j) err+=std::pow(y[j]-slope*x[j],2);
            rows.push_back({targets(i,3),entry.first,double(x.size()),double(sparseFiles),
                            r,worst,slope,std::sqrt(err/dot(y,y))});
        }
    }
    NumericMatrix out(rows.size(),8);
    for (size_t i=0;i<rows.size();++i)
        std::copy(rows[i].begin(),rows[i].end(),out(i,_).begin());
    colnames(out)=CharacterVector::create("feature","mz","files","sparseFiles",
        "sampleCor","minLeaveOneOut","slope","residual");
    return out;
}
