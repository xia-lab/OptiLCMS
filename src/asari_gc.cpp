// GC reverse search adapted from Asari gc_functions.py and tools/ms2.py.
// See inst/ASARI-LICENSE.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include "sqlite/sqlite3.h"
#include <map>
#include <numeric>
#include <sstream>
#include <tuple>

namespace {
using Peak = std::pair<double,double>;
using Spectrum = std::vector<Peak>;

Spectrum weighted(Spectrum s, double gap) {
    s.erase(std::remove_if(s.begin(),s.end(),[](Peak p){return p.second<=0;}),s.end());
    if (s.empty()) return s;
    // Greedily centroid from the strongest peak, repeating after centroid shifts.
    while (true) {
        std::sort(s.begin(),s.end());
        if (std::adjacent_find(s.begin(),s.end(),[&](Peak a,Peak b){
            return b.first-a.first < gap;
        })==s.end()) break;
        std::stable_sort(s.begin(),s.end(),[](Peak a,Peak b){return a.second>b.second;});
        Spectrum merged;
        for (auto &p:s) if (p.second>0) {
            double sum=0, mass=0;
            for (auto &q:s) if (q.second>0 && std::abs(p.first-q.first)<=gap) {
                sum+=q.second;
                mass+=q.first*q.second;
                q.second=0;
            }
            merged.emplace_back(mass/sum,sum);
        }
        s.swap(merged);
    }
    double base=0,total=0,h=0;
    for (auto p:s) base=std::max(base,p.second);
    Spectrum out;
    for (auto p:s) if (p.second>=base*0.01) {
        total+=p.second;
        out.push_back(p);
    }
    for (auto &p:out) {
        p.second/=total;
        h-=p.second*std::log(p.second);
    }
    if (h<3) {
        total=0;
        for (auto &p:out) total+=(p.second=std::pow(p.second,0.25*(1+h)));
        for (auto &p:out) p.second/=total;
    }
    return out;
}

double similarity(const Spectrum &a,const Spectrum &b,double tol,bool entropy) {
    std::vector<std::tuple<double,int,int>> pairs;
    double aa=0,bb=0,score=0;
    for (auto p:a) aa+=p.second*p.second;
    for (auto p:b) bb+=p.second*p.second;
    if (!aa || !bb) return 0;
    for (size_t i=0;i<a.size();++i)
        for (size_t j=0;j<b.size();++j)
            if (std::abs(a[i].first-b[j].first)<=tol) {
                double x=a[i].second,y=b[j].second;
                pairs.emplace_back(entropy ? x+y : x*y,i,j);
            }
    std::sort(pairs.rbegin(),pairs.rend());
    std::vector<bool> usedA(a.size()),usedB(b.size());
    for (auto pair:pairs) {
        int i=std::get<1>(pair),j=std::get<2>(pair);
        if (usedA[i] || usedB[j]) continue;
        usedA[i]=usedB[j]=true;
        double x=a[i].second,y=b[j].second;
        score+=entropy ? ((x+y)*std::log(x+y)-x*std::log(x)-y*std::log(y))/std::log(4.)
                       : x*y/std::sqrt(aa*bb);
    }
    return std::min(1.,std::max(0.,score));
}

Rcpp::NumericMatrix matrixOf(const Spectrum &s) {
    Rcpp::NumericMatrix m(s.size(),2);
    for (size_t i=0;i<s.size();++i) {
        m(i,0)=s[i].first;
        m(i,1)=s[i].second;
    }
    return m;
}

double number(const std::string &s) {
    char *end;
    double x=std::strtod(s.c_str(),&end);
    return end==s.c_str() || !std::isfinite(x) ? NA_REAL : x;
}

using Metadata = std::map<std::string,std::string>;
template<class Handler>
void readMSP(const std::string &file,Handler process) {
    std::ifstream input(file);
    if (!input) Rcpp::stop("Cannot open GC MSP library");
    Metadata meta;
    Spectrum peaks;
    std::string line,record;
    auto emit=[&]() {
        if (meta.empty()) return;
        double index=NA_REAL;
        for (auto key:{"ri","retentionindex","kovats","kovatsindex","retentiontime"}) {
            index=number(meta[key]);
            if (R_finite(index)) break;
        }
        process(meta,peaks,index,record);
    };
    while (std::getline(input,line)) {
        auto pos=line.find_first_not_of(" \t\r");
        if (pos==std::string::npos) continue;
        line.erase(0,pos);
        if (std::isdigit((unsigned char)line[0])) {
            record+=line+"\n";
            std::istringstream row(line);
            double mass,value;
            while (row>>mass) {
                if (row.peek()==':') row.get();
                if (!(row>>value)) break;
                if (mass>50 && mass<750 && value>=0) peaks.emplace_back(mass,value);
                row>>std::ws;
                if (row.peek()==';') row.get();
            }
            continue;
        }
        pos=line.find(':');
        if (pos==std::string::npos) continue;
        std::string key,value=line.substr(pos+1);
        for (unsigned char c:line.substr(0,pos)) if (std::isalnum(c)) key+=std::tolower(c);
        if (key=="name") {
            emit();
            record.clear();
            meta.clear();
            peaks.clear();
        }
        record+=line+"\n";
        value.erase(0,value.find_first_not_of(" \t"));
        value.erase(value.find_last_not_of(" \t\r")+1);
        meta[key]=value;
    }
    emit();

    if (input.bad()) Rcpp::stop("Failed reading MSP");
}

using DB = std::unique_ptr<sqlite3,decltype(&sqlite3_close)>;
using Stmt = std::unique_ptr<sqlite3_stmt,decltype(&sqlite3_finalize)>;
DB openGC(const std::string &path,int flags) {
    sqlite3 *raw=nullptr;
    int rc=sqlite3_open_v2(path.c_str(),&raw,flags,nullptr);
    DB db(raw,sqlite3_close);
    if (rc!=SQLITE_OK) Rcpp::stop("Cannot open GC SQLite file");
    return db;
}
Stmt statement(sqlite3 *db,const char *sql) {
    sqlite3_stmt *raw=nullptr;
    if (sqlite3_prepare_v2(db,sql,-1,&raw,nullptr)!=SQLITE_OK)
        Rcpp::stop("GC SQLite query failed: %s",sqlite3_errmsg(db));
    return Stmt(raw,sqlite3_finalize);
}
bool step(sqlite3_stmt *stmt) {
    int rc=sqlite3_step(stmt);
    if (rc==SQLITE_ROW) return true;
    if (rc!=SQLITE_DONE) Rcpp::stop("GC SQLite error: %s",sqlite3_errmsg(sqlite3_db_handle(stmt)));
    sqlite3_reset(stmt);
    return false;
}
void execute(sqlite3 *db,const char *sql) {
    if (sqlite3_exec(db,sql,nullptr,nullptr,nullptr)!=SQLITE_OK)
        Rcpp::stop("GC SQLite error: %s",sqlite3_errmsg(db));
}
template<class Handler>
void readGCDB(const std::string &file,Handler process) {
    auto db=openGC(file,SQLITE_OPEN_READONLY);
    auto rows=statement(db.get(),"SELECT id,name,inchikey,formula,exactmass,ri FROM gc_spectra ORDER BY id");
    auto peaks=statement(db.get(),"SELECT mz,intensity FROM gc_peaks WHERE spectrum=? ORDER BY ordinal");
    Metadata meta;
    Spectrum spectrum;
    while (step(rows.get())) {
        auto text=[&](int i) {
            auto v=sqlite3_column_text(rows.get(),i);
            return v ? reinterpret_cast<const char*>(v) : "";
        };
        meta["name"]=text(1);
        meta["inchikey"]=text(2);
        meta["formula"]=text(3);
        meta["exactmass"]=text(4);
        if (sqlite3_column_type(rows.get(),5)==SQLITE_NULL) continue;
        sqlite3_bind_int64(peaks.get(),1,sqlite3_column_int64(rows.get(),0));
        spectrum.clear();
        while (step(peaks.get()))
            spectrum.emplace_back(sqlite3_column_double(peaks.get(),0),sqlite3_column_double(peaks.get(),1));
        process(meta,spectrum,sqlite3_column_double(rows.get(),5),"");
    }
}
}

// [[Rcpp::export]]
int asariGCConvert(std::string file,std::string output) {
    auto db=openGC(output,SQLITE_OPEN_READWRITE|SQLITE_OPEN_CREATE);
    execute(db.get(),"BEGIN; CREATE TABLE gc_spectra(id INTEGER PRIMARY KEY,name TEXT,inchikey TEXT,"
        "formula TEXT,exactmass TEXT,ri REAL);"
        "CREATE TABLE gc_peaks(spectrum INTEGER,ordinal INTEGER,mz REAL,intensity REAL,"
        "PRIMARY KEY(spectrum,ordinal)) WITHOUT ROWID;"
        "CREATE TABLE gc_msp(id INTEGER PRIMARY KEY,record TEXT);");
    auto rows=statement(db.get(),"INSERT INTO gc_spectra VALUES(?,?,?,?,?,?)");
    auto peaks=statement(db.get(),"INSERT INTO gc_peaks VALUES(?,?,?,?)");
    auto source=statement(db.get(),"INSERT INTO gc_msp VALUES(?,?)");
    int id=0,usable=0;
    readMSP(file,[&](Metadata &meta,const Spectrum &s,double ri,const std::string &record){
        if (++id%100==0) Rcpp::checkUserInterrupt();
        if (R_finite(ri) && s.size()>=2) ++usable;
        sqlite3_bind_int(rows.get(),1,id);
        int col=2;
        for (auto key:{"name","inchikey","formula","exactmass"})
            sqlite3_bind_text(rows.get(),col++,meta[key].c_str(),-1,SQLITE_TRANSIENT);
        sqlite3_bind_double(rows.get(),6,ri);
        step(rows.get());
        sqlite3_bind_int(source.get(),1,id);
        sqlite3_bind_text(source.get(),2,record.c_str(),-1,SQLITE_TRANSIENT);
        step(source.get());
        int ordinal=0;
        for (auto peak:s) {
            sqlite3_bind_int(peaks.get(),1,id);
            sqlite3_bind_int(peaks.get(),2,++ordinal);
            sqlite3_bind_double(peaks.get(),3,peak.first);
            sqlite3_bind_double(peaks.get(),4,peak.second);
            step(peaks.get());
        }
    });
    if (!usable) Rcpp::stop("No usable GC MSP entries");
    execute(db.get(),"COMMIT");
    return usable;
}


// [[Rcpp::export]]
Rcpp::List asariGCSearch(std::string file, Rcpp::NumericVector mz, Rcpp::NumericVector ri,
                         Rcpp::NumericVector area, Rcpp::NumericMatrix X, Rcpp::List p, bool sqlite) {
    using namespace Rcpp;
    int n=mz.size();
    if (ri.size()!=n || area.size()!=n || X.nrow()!=n || !X.ncol()) stop("Invalid GC dimensions");
    double tol=as<double>(p["ms2_tolerance_in_da"]), rt=as<double>(p["ri_tolerance"]);
    double cor=as<double>(p["corr_cutoff"]), cosMin=as<double>(p["score_cutoff_cosine"]);
    double entMin=as<double>(p["score_cutoff_entropy"]);
    bool baseIon=as<std::string>(p["quant_ion"])=="base";
    std::map<int,std::vector<int>> bins;
    // Rows arrive in descending composite area order.
    for (int i=0;i<n;++i) if (R_finite(mz[i]) && R_finite(ri[i]))
        bins[int(mz[i]*100)].push_back(i);
    List hits;
    int entries=0,candidates=0;
    std::vector<int> seen(n);
    auto process=[&](Metadata &meta,const Spectrum &peaks,double index,const std::string &) {
        if (!R_finite(index) || peaks.size()<2) return;
        if (++entries%100==0) checkUserInterrupt();
        Peak base=*std::max_element(peaks.begin(),peaks.end(),[](Peak a,Peak b){return a.second<b.second;});
        Spectrum lib;
        std::vector<int> ids;
        for (auto peak:peaks) if (peak.second>base.second/100) {
            lib.push_back(peak);
            int bin=int(peak.first*100);
            for (int k=bin-1;k<=bin+1;++k) {
                auto it=bins.find(k);
                if (it==bins.end()) continue;
                for (int i:it->second) if (seen[i]!=entries && std::abs(ri[i]-index)<rt &&
                                            std::abs(mz[i]-peak.first)<tol) {
                    ids.push_back(i);
                    seen[i]=entries;
                }
            }
        }
        if (ids.empty()) return;
        ++candidates;
        // Unit-length centered sample vectors allow Pearson row sums in O(ions * samples).
        int m=ids.size(),cols=X.ncol(),q=0;
        NumericMatrix z(m,cols);
        NumericVector sum(cols);
        for (int i=0;i<m;++i) {
            double mean=0,norm=0;
            for (int j=0;j<cols;++j) mean+=X(ids[i],j);
            mean/=cols;
            for (int j=0;j<cols;++j) {
                z(i,j)=X(ids[i],j)-mean;
                norm+=z(i,j)*z(i,j);
            }
            if (norm>0) for (int j=0;j<cols;++j) sum[j]+=(z(i,j)/=std::sqrt(norm));
        }
        double best=R_NegInf;
        for (int i=0;i<m;++i) {
            double score=0;
            for (int j=0;j<cols;++j) score+=z(i,j)*sum[j];
            if (baseIon) score=area[ids[i]];
            if (score>best+1e-12) { best=score; q=i; }
        }
        int quant=ids[q],sample=0;
        for (int j=1;j<cols;++j) if (X(quant,j)>X(quant,sample)) sample=j;
        std::vector<int> selected;
        for (int i=0;i<m;++i) {
            double r=0;
            for (int j=0;j<cols;++j) r+=z(i,j)*z(q,j);
            if (r>cor || (baseIon && i==q)) selected.push_back(ids[i]+1);
        }
        if (selected.empty()) selected.push_back(quant+1);
        Spectrum query;
        for (int id:selected) query.emplace_back(mz[id-1],X(id-1,sample));
        double cosine=similarity(query,lib,tol,false);
        double entropy=similarity(weighted(query,2*tol),weighted(lib,2*tol),tol,true);
        if (cosine<cosMin && entropy<entMin) return;
        hits.push_back(List::create(_["entry"]=entries,_["name"]=meta["name"],
            _["inchikey"]=meta["inchikey"],_["formula"]=meta["formula"],
            _["mass"]=number(meta["exactmass"]),_["ri"]=index,_["base"]=base.first,
            _["quant"]=quant+1,_["sample"]=sample+1,_["features"]=selected,
            _["cosine"]=cosine,_["entropy"]=entropy,_["query"]=matrixOf(query),
            _["library"]=matrixOf(lib)));
    };
    if (sqlite) readGCDB(file,process);
    else readMSP(file,process);
    if (!entries) stop("No usable GC library entries with retention indices and peaks");
    return List::create(_["entries"]=entries,_["candidates"]=candidates,_["hits"]=hits);
}
