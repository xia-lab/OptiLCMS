#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <algorithm>
#include <cstring>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <cmath>

using namespace Rcpp;
using namespace std;
// A simple struct to keep mz, id, and rt synchronized during sorting
struct Peak {
  std::string id;
  double mz;
  double rt;
};

// [[Rcpp::export]]
IntegerVector eic_scan_indices_cpp(NumericVector scan_rt, NumericMatrix rt_ranges) {
  if (rt_ranges.ncol() != 2) stop("EIC retention-time ranges must have two columns.");
  std::vector<std::pair<double, double> > ranges;
  for (int i = 0; i < rt_ranges.nrow(); ++i) {
    double lo = rt_ranges(i, 0), hi = rt_ranges(i, 1);
    if (!NumericVector::is_na(lo) && !NumericVector::is_na(hi) && lo <= hi)
      ranges.push_back(std::make_pair(lo, hi));
  }
  std::sort(ranges.begin(), ranges.end());
  std::vector<double> starts, max_ends;
  for (const auto& range : ranges) {
    starts.push_back(range.first);
    max_ends.push_back(max_ends.empty() ? range.second :
                       std::max(max_ends.back(), range.second));
  }
  std::vector<int> indices;
  for (int i = 0; i < scan_rt.size(); ++i) {
    if (NumericVector::is_na(scan_rt[i])) continue;
    auto it = std::upper_bound(starts.begin(), starts.end(), scan_rt[i]);
    if (it != starts.begin() && scan_rt[i] <= max_ends[it - starts.begin() - 1])
      indices.push_back(i + 1);
  }
  return wrap(indices);
}

// [[Rcpp::export]]
List extract_eics_cpp(NumericVector scan_rt, List scan_mz, List scan_intensity,
                      NumericMatrix rt_ranges, NumericMatrix mz_ranges) {
  int nscan = scan_rt.size(), npeak = rt_ranges.nrow();
  if (scan_mz.size() != nscan || scan_intensity.size() != nscan ||
      rt_ranges.ncol() != 2 || mz_ranges.ncol() != 2 || mz_ranges.nrow() != npeak)
    stop("Inconsistent scan data or EIC ranges.");

  std::vector<NumericVector> masses, intensities;
  std::vector<bool> sorted;
  bool rt_sorted = true;
  masses.reserve(nscan);
  intensities.reserve(nscan);
  sorted.reserve(nscan);
  for (int i = 0; i < nscan; ++i) {
    if (!R_FINITE(scan_rt[i]) || (i > 0 && scan_rt[i] < scan_rt[i - 1]))
      rt_sorted = false;
    NumericVector mz = scan_mz[i], intensity = scan_intensity[i];
    if (mz.size() != intensity.size()) stop("Spectrum mz and intensity lengths differ.");
    bool ordered = true;
    for (R_xlen_t j = 0; j < mz.size(); ++j) {
      if (!R_FINITE(mz[j]) || (j > 0 && mz[j] < mz[j - 1])) {
        ordered = false;
        break;
      }
    }
    masses.push_back(mz);
    intensities.push_back(intensity);
    sorted.push_back(ordered);
  }

  List result(npeak);
  for (int p = 0; p < npeak; ++p) {
    if (p % 128 == 0) Rcpp::checkUserInterrupt();
    std::vector<double> rt, values;
    double mz1 = mz_ranges(p, 0), mz2 = mz_ranges(p, 1);
    double lo = std::min(mz1, mz2), hi = std::max(mz1, mz2);
    int first = 0, last = nscan;
    if (rt_sorted && !NumericVector::is_na(rt_ranges(p, 0)) &&
        !NumericVector::is_na(rt_ranges(p, 1)) && rt_ranges(p, 0) <= rt_ranges(p, 1)) {
      first = std::lower_bound(scan_rt.begin(), scan_rt.end(), rt_ranges(p, 0)) - scan_rt.begin();
      last = std::upper_bound(scan_rt.begin(), scan_rt.end(), rt_ranges(p, 1)) - scan_rt.begin();
    }
    for (int s = first; s < last; ++s) {
      if (!(scan_rt[s] >= rt_ranges(p, 0) && scan_rt[s] <= rt_ranges(p, 1)))
        continue;
      rt.push_back(scan_rt[s]);
      long double total = 0;
      bool matched = false;
      const NumericVector& mz = masses[s];
      const NumericVector& intensity = intensities[s];
      if (!NumericVector::is_na(mz1) && !NumericVector::is_na(mz2)) {
        R_xlen_t begin = 0, end = mz.size();
        if (sorted[s]) {
          begin = std::lower_bound(mz.begin(), mz.end(), lo) - mz.begin();
          end = std::upper_bound(mz.begin(), mz.end(), hi) - mz.begin();
        }
        for (R_xlen_t j = begin; j < end; ++j) {
          if (mz[j] >= lo && mz[j] <= hi) {
            matched = true;
            if (!NumericVector::is_na(intensity[j])) total += intensity[j];
          }
        }
      }
      values.push_back(matched ? static_cast<double>(total) : NA_REAL);
    }
    result[p] = List::create(_["rtime"] = wrap(rt), _["intensity"] = wrap(values));
  }
  return result;
}

// [[Rcpp::export]]
DataFrame match_edge_cpp(double temp_fg,
                         NumericVector temp_mz_list,
                         double mz_tol_ppm,
                         double mz_tol_abs,
                         NumericVector temp_RT_list,
                         double temp_deltaRT) {
  
  // Ensure the R vectors have names for ID matching
  if (!temp_mz_list.hasAttribute("names")) {
    stop("temp_mz_list must be a named numeric vector.");
  }
  if (!temp_RT_list.hasAttribute("names")) {
    stop("temp_RT_list must be a named numeric vector.");
  }
  
  CharacterVector mz_names = temp_mz_list.names();
  CharacterVector rt_names = temp_RT_list.names();
  
  // 1. Build an O(1) lookup map for Retention Times (RT)
  std::unordered_map<std::string, double> rt_map;
  int n_rt = temp_RT_list.size();
  for (int k = 0; k < n_rt; ++k) {
    rt_map[as<std::string>(rt_names[k])] = temp_RT_list[k];
  }
  
  // 2. Build and populate Peak objects
  int merge_nrow = temp_mz_list.size();
  std::vector<Peak> peaks(merge_nrow);
  for (int k = 0; k < merge_nrow; ++k) {
    std::string id = as<std::string>(mz_names[k]);
    peaks[k].id = id;
    peaks[k].mz = temp_mz_list[k];
    
    // Lookup RT, if missing assign NA
    if (rt_map.find(id) != rt_map.end()) {
      peaks[k].rt = rt_map[id];
    } else {
      peaks[k].rt = NA_REAL; 
    }
  }
  
  // 3. Sort peaks based on mz and temp_fg
  if (temp_fg > 0) {
    std::sort(peaks.begin(), peaks.end(), [](const Peak& a, const Peak& b) {
      return a.mz < b.mz;
    });
  } else {
    std::sort(peaks.begin(), peaks.end(), [](const Peak& a, const Peak& b) {
      return a.mz > b.mz;
    });
  }
  
  // Set up C++ vectors to build our final edge list columns
  std::vector<std::string> node1_vec;
  std::vector<std::string> node2_vec;
  std::vector<double> mass_dif_vec;
  
  // 4. Matrix combination logic (using C++ 0-based indexing)
  int i = 0;
  int j = 0;
  int j_pos = 0; // Starts at 0, perfectly aligns with R's 1-based indexing logic
  
  while (i < merge_nrow) {
    while (true) {
      j = j + 1;
      if (j >= merge_nrow) {
        break;
      }
      
      double temp_ms = peaks[j].mz - peaks[i].mz;
      double mass_tol = std::max(std::max(peaks[i].mz, peaks[j].mz) * mz_tol_ppm, mz_tol_abs);
      
      // Fast-forward bounds check
      if (temp_fg > 0) {
        if (temp_ms < (temp_fg - mass_tol)) {
          j_pos = j; // locate the last j that has smaller ms
          continue;  // identical to 'next' in R
        }
      } else {
        if (temp_ms > (temp_fg + mass_tol)) {
          j_pos = j;
          continue;
        }
      }
      
      // Criteria to entry
      if (std::abs(temp_ms - temp_fg) < mass_tol) {
        double delta_RT = peaks[j].rt - peaks[i].rt;
        if (std::abs(delta_RT) < temp_deltaRT) {
          node1_vec.push_back(peaks[i].id);
          node2_vec.push_back(peaks[j].id);
          mass_dif_vec.push_back((temp_ms - temp_fg) / peaks[j].mz * 1e6);
        }
      }
      
      // Upper limit bounds check / Break
      if (temp_fg > 0) {
        if (temp_ms > (temp_fg + mass_tol)) break;
      } else {
        if (temp_ms < (temp_fg - mass_tol)) break;
      }
    }
    
    i = i + 1;
    j = j_pos - 1;
  }
  
  // 5. Return as a DataFrame for maximum R efficiency
  return DataFrame::create(
    Named("node1") = node1_vec,
    Named("node2") = node2_vec,
    Named("mass_dif") = mass_dif_vec,
    Named("stringsAsFactors") = false
  );
}
// This script is developed to accerate NetID annotation process

// [[Rcpp::export]]
List Heterodimer_connection_core(List pgroup, double ppm) {
  
  List res;
  double ppm_tol = ppm/1E6;
  
  for(int i=0; i < pgroup.length(); i++) {
    List temp_e = as<List>(pgroup[i]);
    IntegerVector node1Vec = temp_e[0];
    IntegerVector node2Vec = temp_e[1];
    NumericVector tempe = temp_e[2];
    NumericVector tm2 = temp_e[3];
    bool condit0 = 0;
    
    double mass2 = tm2[0];
    int nnr = tempe.size();
    
    IntegerVector dfnode1Vec;
    IntegerVector dflinktypeVec;
    IntegerVector dfnode2Vec;
    std::vector<double> ppmVec;
    
    for(int r1 =0; r1 < nnr; r1++) {
      for(int r2=0; r2 < nnr; r2++) {
        double reladiff = fabs(tempe[r1] + tempe[r2] - mass2)/mass2;
        if(reladiff < ppm_tol) {
          condit0 = 1;      
          int tnode1 = node1Vec[r2];
          int linktype = node1Vec[r1];
          
          int n2 = node2Vec[0];
          
          dfnode1Vec.push_back(tnode1);
          dflinktypeVec.push_back(linktype);
          dfnode2Vec.push_back(n2);
          ppmVec.push_back(reladiff);
        }
        
      }
    }
    
    if(condit0) {
      DataFrame df = DataFrame::create(Named("node1") = dfnode1Vec,
                                       _["linktype"] = dflinktypeVec,
                                       _["node2"] = dfnode2Vec,
                                       _["mass_dif"] = ppmVec);
      res.push_back(df);
    }
  }
  
  return(res);
}

struct ParsedFormula {
  std::vector<std::string> elements;
  std::vector<int> counts;
};

static ParsedFormula parse_formula(SEXP formula, int sign) {
  const char* raw = CHAR(formula);
  std::string text;
  for (; *raw; ++raw) {
    if (*raw == 'D') text += "[2]H";
    else text += *raw;
  }
  const size_t size = text.size();
  // Reading past the end of a malformed formula (e.g. without a trailing count) is an error.
  auto at = [&](size_t i) -> char {
    if (i > size) stop("Invalid chemical formula: %s", CHAR(formula));
    return i == size ? '\0' : text[i];
  };
  auto numeric = [&](size_t i) {
    char c = at(i);
    return c == '-' || c == '.' || (c >= '0' && c <= '9');
  };
  ParsedFormula parsed;
  size_t j = 0;
  while (j < size) {
    if (at(j) == '[') {
      size_t begin = j;
      while (at(j) != ']') ++j;
      while (!numeric(j)) ++j;
      parsed.elements.push_back(text.substr(begin, j - begin));
    }
    if (!numeric(j)) {
      size_t begin = j;
      while (!numeric(j)) ++j;
      parsed.elements.push_back(text.substr(begin, j - begin));
      --j;
    }
    if (numeric(j)) {
      size_t begin = j;
      while (numeric(j)) ++j;
      parsed.counts.push_back(std::stoi(text.substr(begin, j - begin)) * sign);
      --j;
    }
    ++j;
  }
  if (parsed.counts.size() != parsed.elements.size())
    stop("Invalid chemical formula: %s", CHAR(formula));
  return parsed;
}

// Adds a transformation to a formula; isotopes ("[..]X") are written first.
static std::string combine_formula(const ParsedFormula& base, const ParsedFormula& change,
                                   std::vector<std::string>& elements,
                                   std::vector<int>& counts, std::vector<int>& order) {
  elements = base.elements;
  counts = base.counts;
  const size_t nbase = elements.size();
  for (size_t e = 0; e < change.elements.size(); ++e) {
    size_t hit = std::find(elements.begin(), elements.end(), change.elements[e]) - elements.begin();
    if (hit < nbase) counts[hit] += change.counts[e];
    else {
      elements.push_back(change.elements[e]);
      counts.push_back(change.counts[e]);
    }
  }
  order.resize(elements.size());
  for (size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](int i, int j) {
    bool isotope_i = !elements[i].empty() && elements[i][0] == '[';
    bool isotope_j = !elements[j].empty() && elements[j][0] == '[';
    if (isotope_i != isotope_j) return isotope_i;
    return std::strcmp(elements[i].c_str(), elements[j].c_str()) < 0;
  });
  std::string result;
  for (int i : order) {
    if (counts[i] == 0) continue;
    result += elements[i];
    result += std::to_string(counts[i]);
  }
  return result;
}

// [[Rcpp::export]]
StringVector fast_calculate_formula (StringVector formular1, StringVector transformulas, int sign) {
  // This function is designed to speed up "my_calculate_formula" from lc8
  const int nrow = formular1.size(), ncol = transformulas.size();
  std::vector<ParsedFormula> base, change;
  base.reserve(nrow);
  change.reserve(ncol);
  for (int r = 0; r < nrow; ++r) base.push_back(parse_formula(STRING_ELT(formular1, r), 1));
  for (int c = 0; c < ncol; ++c) change.push_back(parse_formula(STRING_ELT(transformulas, c), sign));

  StringVector res(static_cast<R_xlen_t>(nrow) * ncol);
  std::vector<std::string> elements;
  std::vector<int> counts, order;
  for (int c = 0; c < ncol; ++c) {
    for (int r = 0; r < nrow; ++r) {
      std::string formula = combine_formula(base[r], change[c], elements, counts, order);
      SET_STRING_ELT(res, r + static_cast<R_xlen_t>(c) * nrow,
                     Rf_mkCharLen(formula.data(), formula.size()));
    }
  }
  return(res);
}

// [[Rcpp::export]]
List propagate_heterodimer_core(DataFrame df_heterodimer, 
                                List sf,
                                StringVector propagation_category,
                                NumericVector node_mass,
                                double ppm_threshold) {
  
  List res;
  
  NumericVector parantIDVec =  df_heterodimer[5];
  NumericVector trasnformVec =  df_heterodimer[7];
  NumericVector node2Vec =  df_heterodimer[14];
  NumericVector rdbeVec = df_heterodimer[3];
  NumericVector massVec =  df_heterodimer[2];
  
  StringVector formulaVec =  df_heterodimer[1];
  StringVector parentForVec =  df_heterodimer[6];
  
  
  for(int i = 0; i < trasnformVec.size(); i++) {
    // Replace the dyplr part here
    DataFrame df = as<DataFrame>(sf[trasnformVec[i]-1]);
    IntegerVector ndidVec = df[0];
    StringVector formuVec = df[1];
    NumericVector msVec = df[2];
    NumericVector reVec = df[3];
    StringVector catVec = df[4];
    NumericVector stpsVec = df[9];
    
    StringVector us = unique(formuVec);
    IntegerVector order_row = IntegerVector::create(0);
    
    IntegerVector parentid_res, transform_res, node2_res;
    NumericVector rdbe_res, mass_res;
    StringVector parentf_res, formula_res;
    
    for(int j = 0; j < us.size(); j++) {
      for(int r = 0; r < df.nrow(); r ++) {
        if(formuVec[r] == us[j]) {
          // filter according to steps
          bool cond1 = (stpsVec[r] <= 0.01 || (stpsVec[r] >= 1 && stpsVec[r] <= 1.01));
          // filter according to category
          bool cond2 = 0;
          for(int k = 0; k < propagation_category.size(); k++) {
            if(propagation_category[k] == catVec[r]){
              cond2 = 1;
              break;
            }
          }
          // filter mass
          bool cond3 = fabs(node_mass[ndidVec[r] -1] - msVec[r]) < ppm_threshold*msVec[r];
          
          if(cond1 && cond2 && cond3) {
            // it r equals transform
            // it i equals temp
            
            order_row.push_back(r);
            
            parentid_res.push_back(parantIDVec[i]);
            transform_res.push_back(trasnformVec[i]);
            node2_res.push_back(node2Vec[i]);
            parentf_res.push_back(parentForVec[i]);
            
            mass_res.push_back(massVec[i] + msVec[r]);
            rdbe_res.push_back(rdbeVec[i] + reVec[r]);
            
            formula_res.push_back(formuVec[r]);
            break;
          }
        }
      }
    }
    
    if(order_row.size() == 1) {
      continue;
    }
    
    // Create list
    StringVector tmpStrVec = StringVector::create("");
    tmpStrVec[0] = formulaVec[i];
    formula_res = fast_calculate_formula(tmpStrVec, formula_res, 1);
    
    res.push_back(List::create(_["parent_id"]  = parentid_res, 
                               _["transform"]  = transform_res, 
                               _["node2"] = node2_res,
                               _["parent_formula"] = parentf_res,
                               _["formula"] = formula_res,
                               _["rdbe"] = rdbe_res,
                               _["mass"] = mass_res));
    
  }
  return(res);
}


namespace {

// One network (biotransformation or artifact) used to trace annotation paths.
struct PathGraph {
  std::vector<int> vertex_ids;
  std::unordered_map<int, int> vertex_of, column_of, row_of, core_of;
  std::vector<std::vector<int> > neighbors, edges_from, edges_to;
  IntegerVector from, to, dir;
  StringVector cat, linktype, formula1, formula2, core_annotation;
  NumericMatrix distance;
  std::vector<int> row_ids;

  PathGraph(DataFrame core, DataFrame edges, NumericMatrix dist,
            IntegerVector vertices, bool both_directions)
    : distance(dist) {
    vertex_ids.assign(vertices.begin(), vertices.end());
    for (size_t v = 0; v < vertex_ids.size(); ++v) vertex_of.emplace(vertex_ids[v], v);

    IntegerVector core_id = as<IntegerVector>(core[0]);
    core_annotation = as<StringVector>(core[2]);
    for (int i = 0; i < core_id.size(); ++i) core_of.emplace(core_id[i], i);

    CharacterVector columns = colnames(dist), rows = rownames(dist);
    for (int i = 0; i < columns.size(); ++i)
      column_of.emplace(std::stoi(as<std::string>(columns[i])), i);
    for (int i = 0; i < rows.size(); ++i) {
      row_ids.push_back(std::stoi(as<std::string>(rows[i])));
      row_of.emplace(row_ids.back(), i);
    }

    from = as<IntegerVector>(edges[0]);
    to = as<IntegerVector>(edges[1]);
    cat = as<StringVector>(edges[6]);
    linktype = as<StringVector>(edges[7]);
    dir = as<IntegerVector>(edges[8]);
    formula1 = as<StringVector>(edges[10]);
    formula2 = as<StringVector>(edges[11]);

    neighbors.resize(vertex_ids.size());
    edges_from.resize(vertex_ids.size());
    edges_to.resize(vertex_ids.size());
    for (int e = 0; e < from.size(); ++e) {
      int a = vertex_of.at(from[e]), b = vertex_of.at(to[e]);
      edges_from[a].push_back(e);
      edges_to[b].push_back(e);
      neighbors[a].push_back(b);
      if (both_directions) neighbors[b].push_back(a);
    }
    // igraph visits neighbours in vertex order; BFS ties are broken the same way.
    for (auto& list : neighbors) std::sort(list.begin(), list.end());
  }

  std::vector<int> breadth_first(int source) const {
    std::vector<int> parent(vertex_ids.size(), -1), queue(1, source);
    parent[source] = source;
    for (size_t head = 0; head < queue.size(); ++head) {
      int v = queue[head];
      for (int next : neighbors[v]) {
        if (parent[next] >= 0) continue;
        parent[next] = v;
        queue.push_back(next);
      }
    }
    return parent;
  }

  std::string describe(const std::vector<int>& path, bool artifact) const {
    std::string result = CHAR(STRING_ELT(core_annotation, core_of.at(vertex_ids[path[0]])));
    int direction = 0;
    for (size_t k = 0; k + 1 < path.size(); ++k) {
      int a = path[k], b = path[k + 1], edge = -1;
      for (int e : edges_from[a]) {
        if (vertex_of.at(to[e]) == b) { edge = e; break; }
      }
      if (edge >= 0) {
        direction = dir[edge];
      } else {
        IntegerVector incoming(edges_to[a].begin(), edges_to[a].end());
        IntegerVector outgoing(edges_from[b].begin(), edges_from[b].end());
        IntegerVector shared = intersect(incoming, outgoing);
        if (shared.size() == 0) stop("Missing edge along an annotation path.");
        edge = shared[0];
        direction = -1;
      }

      std::string sign;
      if (!artifact) sign = direction == 1 ? "+" : "-";
      else if (cat[edge] == "Oligomer") sign = "*";
      else if (cat[edge] == "Multicharge") sign = "/";
      else if (cat[edge] == "Heterodimer") sign = "+ Peak";
      else if (direction == 1) sign = "+";
      else if (direction == -1) sign = "-";

      result += " " + sign + " " + CHAR(STRING_ELT(linktype, edge)) + " -> " +
        CHAR(STRING_ELT(direction == 1 ? formula2 : formula1, edge));
    }
    return result;
  }

  // Fills res for the requested rows, running one search per source vertex.
  void annotate(const std::vector<int>& rows, const IntegerVector& ids,
                bool artifact, StringVector& res) const {
    std::unordered_map<int, std::vector<int> > by_source;
    for (int i : rows) {
      int id = ids[i];
      auto column = column_of.find(id);
      if (column == column_of.end()) {
        res[i] = "not exited in dm";
        continue;
      }
      if (row_of.count(id)) {
        res[i] = STRING_ELT(core_annotation, core_of.at(id));
        continue;
      }
      NumericMatrix::ConstColumn values = distance(_, column->second);
      double best = R_PosInf;
      int nearest = -1;
      for (int r = 0; r < values.size(); ++r) {
        if (values[r] < best) { best = values[r]; nearest = r; }
      }
      if (nearest < 0) {
        res[i] = "No edge connections.";
        continue;
      }
      by_source[vertex_of.at(row_ids[nearest])].push_back(i);
    }

    std::vector<int> path;
    for (const auto& group : by_source) {
      Rcpp::checkUserInterrupt();
      std::vector<int> parent = breadth_first(group.first);
      for (int i : group.second) {
        int v = vertex_of.at(ids[i]);
        if (parent[v] < 0) stop("An annotation path could not be traced.");
        path.assign(1, v);
        while (v != group.first) {
          v = parent[v];
          path.push_back(v);
        }
        std::reverse(path.begin(), path.end());
        res[i] = describe(path, artifact);
      }
    }
  }
};

}

// [[Rcpp::export]]
StringVector path_annotate(DataFrame ilp_nodes, 
                           double solution_index,
                           double class_index,
                                DataFrame canu_met, //core_annotation_unique_*
                                DataFrame ilp_edges_anno_met, //ilp_edges_annotate_*
                                NumericMatrix dis_mat_met,
                                IntegerVector vertex_met,
                                DataFrame canu_nonmet, //core_annotation_unique_*
                                DataFrame ilp_edges_anno_nonmet, //ilp_edges_annotate_*
                                NumericMatrix dis_mat_nonmet,
                                IntegerVector vertex_nonmet) {
  
  IntegerVector solRes = as<IntegerVector>(ilp_nodes[solution_index]);
  IntegerVector ilpNodeIdVec = as<IntegerVector>(ilp_nodes[0]);
  StringVector classVec = as<StringVector>(ilp_nodes[class_index]);
  StringVector res(solRes.length());

  std::vector<int> met, artifact;
  for(int i = 0; i < solRes.size(); i++) {
    if(solRes[i] == 0) {continue;}
    if(classVec[i] == "Metabolite" || classVec[i] == "Putative metabolite") met.push_back(i);
    else if (classVec[i] == "Artifact") artifact.push_back(i);
    else res[i] = "Unknown";
  }
  PathGraph(canu_met, ilp_edges_anno_met, dis_mat_met, vertex_met, true)
    .annotate(met, ilpNodeIdVec, false, res);
  PathGraph(canu_nonmet, ilp_edges_anno_nonmet, dis_mat_nonmet, vertex_nonmet, false)
    .annotate(artifact, ilpNodeIdVec, true, res);
  return res;
}

// [[Rcpp::export]]
StringVector path_annotate_met_only(DataFrame ilp_nodes, 
                           double solution_index,
                           double class_index,
                                DataFrame canu_met, //core_annotation_unique_*
                                DataFrame ilp_edges_anno_met, //ilp_edges_annotate_*
                                NumericMatrix dis_mat_met,
                                IntegerVector vertex_met) {
  
  IntegerVector solRes = as<IntegerVector>(ilp_nodes[solution_index]);
  IntegerVector ilpNodeIdVec = as<IntegerVector>(ilp_nodes[0]);
  StringVector classVec = as<StringVector>(ilp_nodes[class_index]);
  StringVector res(solRes.length());

  std::vector<int> met;
  for(int i = 0; i < solRes.size(); i++) {
    if(solRes[i] == 0) {continue;}
    if(classVec[i] == "Metabolite" || classVec[i] == "Putative metabolite") met.push_back(i);
    else if (classVec[i] != "Artifact") res[i] = "Unknown";
  }
  PathGraph(canu_met, ilp_edges_anno_met, dis_mat_met, vertex_met, true)
    .annotate(met, ilpNodeIdVec, false, res);
  return res;
}

namespace {

typedef std::vector<double> Values;

double at_or_na(const Values& x, size_t i) { return i < x.size() ? x[i] : NA_REAL; }

struct MergedSpectra {
  Values first, second;
};

bool is_new_peak(double previous, double mz, double ppm, double abs_tol) {
  return mz - previous > previous * ppm && mz - previous > abs_tol;
}

// Positional merge of two spectra (mergeMzIntensity); false where that routine fails.
bool merge_positional(const Values& mz1, const Values& int1, const Values& mz2,
                      const Values& int2, double ppm, double abs_tol, MergedSpectra& out) {
  Values all;
  all.reserve(mz1.size() + mz2.size());
  for (double v : mz1) if (!ISNAN(v)) all.push_back(v);
  for (double v : mz2) if (!ISNAN(v)) all.push_back(v);
  const size_t n = all.size();
  if (n < 2) return false;
  std::sort(all.begin(), all.end());
  std::vector<int> group(n, 0);
  for (size_t k = 1; k < n; ++k)
    group[k] = group[k - 1] + is_new_peak(all[k - 1], all[k], ppm, abs_tol);
  const size_t ngroup = group[n - 1] + 1;
  out.first.assign(ngroup, 0);
  out.second.assign(ngroup, 0);

  size_t i = 0, j = 0, k = 1, row = 0;
  while (k < n) {
    if (row >= ngroup) return false;
    if (group[k] == group[k - 1]) {
      out.first[row] = at_or_na(int1, i);
      out.second[row] = at_or_na(int2, j);
      ++i; ++j; k += 2;
    } else if (ISNAN(at_or_na(mz1, i))) {
      out.second[row] = at_or_na(int2, j);
      ++j; ++k;
    } else if (mz1[i] == all[k - 1]) {
      out.first[row] = at_or_na(int1, i);
      ++i; ++k;
    } else {
      out.second[row] = at_or_na(int2, j);
      ++j; ++k;
    }
    ++row;
  }
  if (!ISNAN(at_or_na(mz1, i))) {
    if (row >= ngroup) return false;
    out.first[row] = at_or_na(int1, i);
  }
  if (!ISNAN(at_or_na(mz2, j))) {
    if (row >= ngroup) return false;
    out.second[row] = at_or_na(int2, j);
  }
  return true;
}

// Group maxima over the union of both spectra (mergeMzIntensity_backup).
void merge_grouped(const Values& mz1, const Values& int1, const Values& mz2,
                   const Values& int2, double ppm, double abs_tol, MergedSpectra& out) {
  struct Point { double mz, intensity; int side; };
  std::vector<Point> points;
  points.reserve(mz1.size() + mz2.size());
  for (size_t i = 0; i < mz1.size(); ++i) points.push_back({mz1[i], int1[i], 0});
  for (size_t i = 0; i < mz2.size(); ++i) points.push_back({mz2[i], int2[i], 1});
  for (const Point& p : points)
    if (ISNAN(p.mz)) stop("Missing m/z value in an MS2 spectrum.");
  std::stable_sort(points.begin(), points.end(),
                   [](const Point& a, const Point& b) { return a.mz < b.mz; });
  out.first.clear();
  out.second.clear();
  double best[2] = {0, 0};
  bool seen[2] = {false, false};
  for (size_t k = 0; k < points.size(); ++k) {
    if (k > 0 && is_new_peak(points[k - 1].mz, points[k].mz, ppm, abs_tol)) {
      out.first.push_back(best[0]);
      out.second.push_back(best[1]);
      best[0] = best[1] = 0;
      seen[0] = seen[1] = false;
    }
    const int side = points[k].side;
    const double value = ISNAN(points[k].intensity) ? 0 : points[k].intensity;
    if (!seen[side] || value > best[side]) best[side] = value;
    seen[side] = true;
  }
  out.first.push_back(best[0]);
  out.second.push_back(best[1]);
}

double entropy_of(const Values& x) {
  double sum = 0;
  for (double v : x) {
    const double term = v > 0 ? v * std::log(v) : 0;
    sum += term;
  }
  return -sum;
}

void scale_to_sum(Values& x) {
  double total = 0;
  for (double v : x) total += v;
  for (double& v : x) v /= total;
}

// Score_merge_MS2_entropy, including the entropy weighting of cal_spec_entropy.
double entropy_similarity(MergedSpectra& merged) {
  Values* spectra[2] = {&merged.first, &merged.second};
  double entropy[2];
  for (int side = 0; side < 2; ++side) {
    Values& x = *spectra[side];
    for (double& v : x) if (ISNAN(v)) v = 0;
    const double top = *std::max_element(x.begin(), x.end());
    for (double& v : x) v = v / top * 100;
    scale_to_sum(x);
    scale_to_sum(x);
    for (double v : x) if (ISNAN(v)) return NA_REAL;
    double raw = entropy_of(x);
    entropy[side] = raw;
    if (raw < 3) {
      const double weight = 0.25 + raw * 0.25;
      for (double& v : x) v = R_pow(v, weight);
      scale_to_sum(x);
      entropy[side] = entropy_of(x);
    }
  }
  Values mixed(merged.first.size());
  for (size_t i = 0; i < mixed.size(); ++i) mixed[i] = (merged.first[i] + merged.second[i]) / 2;
  const double similarity = 1 - (entropy_of(mixed) * 2 - entropy[1] - entropy[0]) / std::log(4.0);
  return similarity < 0 ? 0 : similarity;
}

double spectral_similarity(const Values& mz1, const Values& int1, const Values& mz2,
                           const Values& int2, double ppm, double abs_tol) {
  MergedSpectra merged;
  if (!merge_positional(mz1, int1, mz2, int2, ppm, abs_tol, merged))
    merge_grouped(mz1, int1, mz2, int2, ppm, abs_tol, merged);
  double score = entropy_similarity(merged);
  if (ISNAN(score)) {
    merge_grouped(mz1, int1, mz2, int2, ppm, abs_tol, merged);
    score = entropy_similarity(merged);
  }
  return score;
}

// The fragment spectrum expressed as neutral losses from the precursor.
void as_losses(Values& mz, Values& intensity, double precursor) {
  for (double& v : mz) v = precursor - v;
  std::reverse(mz.begin(), mz.end());
  std::reverse(intensity.begin(), intensity.end());
}

}

// Replaces zeros by Inf without duplicating a freshly computed distance matrix.
// [[Rcpp::export]]
void netid_zero_to_inf(NumericMatrix distances) {
  for (double& value : distances)
    if (value == 0) value = R_PosInf;
}

// Forward (fragment) and reverse (neutral loss) MS2 similarity of two spectra.
// [[Rcpp::export]]
NumericVector netid_ms2_pair(NumericVector mz1, NumericVector inten1,
                             NumericVector mz2, NumericVector inten2,
                             double precursor1, double precursor2,
                             double ppm, double abs_tol) {
  if (mz1.size() != inten1.size() || mz2.size() != inten2.size())
    stop("MS2 m/z and intensity lengths differ.");
  Values a_mz(mz1.begin(), mz1.end()), a_int(inten1.begin(), inten1.end());
  Values b_mz(mz2.begin(), mz2.end()), b_int(inten2.begin(), inten2.end());
  const double forward = spectral_similarity(a_mz, a_int, b_mz, b_int, ppm, abs_tol);
  as_losses(a_mz, a_int, precursor1);
  as_losses(b_mz, b_int, precursor2);
  const double reverse = spectral_similarity(a_mz, a_int, b_mz, b_int, ppm, abs_tol);
  return NumericVector::create(forward, reverse);
}

namespace {

struct Chromatogram {
  Values rt, intensity;
  double first_rt, last_rt;
};

// Intensities of one chromatogram on the shared retention-time grid (Get_Ints).
void align_to_grid(const Values& grid, const Chromatogram& chrom, Values& out) {
  const size_t length = grid.size();
  size_t begin = 0;
  while (begin < length && grid[begin] < chrom.first_rt) ++begin;
  size_t end = begin;
  while (end < length && grid[end] <= chrom.last_rt) ++end;
  if (begin == end) {
    out.assign(length, 0);
    return;
  }
  const Values& rt = chrom.rt;
  const size_t count = end - begin;
  const double start = grid[begin];
  auto exact = std::find(rt.begin(), rt.end(), start);
  out.clear();
  if (exact != rt.end()) {
    const size_t offset = exact - rt.begin();
    for (size_t k = 0; k < count; ++k) out.push_back(at_or_na(chrom.intensity, offset + k));
    out.resize(std::max(length, out.size()), 0);
    return;
  }
  auto above = [&](double value) {
    size_t k = 0;
    while (k < rt.size() && !(rt[k] > value)) ++k;
    return k;
  };
  const size_t after_start = above(start), after_end = above(grid[end - 1]);
  if (after_start == 0 || after_start >= rt.size() || after_end >= rt.size() ||
      after_end < after_start)
    stop("Chromatogram does not cover the requested retention-time range.");
  const size_t first = after_start - 1;
  const double rate = (start - rt[first]) / (rt[first + 1] - rt[first]);
  out.assign(begin, 0);
  for (size_t k = first; k < after_end; ++k) {
    const double here = at_or_na(chrom.intensity, k), next = at_or_na(chrom.intensity, k + 1);
    // two statements: no fused multiply-add, as in R's vector arithmetic
    const double rise = (next - here) * rate;
    out.push_back(here + rise);
  }
  out.resize(out.size() + (length - end), 0);
}

// BLAS ddot, the kernel behind R's %*% for two vectors
double dot(const Values& a, const Values& b) {
  const int n = a.size(), one = 1;
  return F77_CALL(ddot)(&n, a.data(), &one, b.data(), &one);
}

}

// Median cosine similarity between the chromatograms of the two nodes of each edge.
// [[Rcpp::export]]
NumericVector netid_chromatogram_similarity(List node_rt_lists, List node_intensity_lists,
                                            IntegerVector node1, IntegerVector node2,
                                            NumericVector rt1, NumericVector rt2,
                                            double delta, int grid_length) {
  std::vector<std::vector<Chromatogram> > nodes(node_rt_lists.size());
  std::vector<bool> loaded(node_rt_lists.size(), false);
  auto load = [&](int id) -> const std::vector<Chromatogram>& {
    const int index = id - 1;
    if (index < 0 || index >= node_rt_lists.size()) stop("Edge refers to an unknown node.");
    if (!loaded[index]) {
      List rts = node_rt_lists[index], intensities = node_intensity_lists[index];
      if (rts.size() != intensities.size() || rts.size() == 0)
        stop("Missing chromatograms for node %d.", id);
      for (int i = 0; i < rts.size(); ++i) {
        NumericVector rt = rts[i], intensity = intensities[i];
        Chromatogram chrom;
        chrom.intensity.assign(intensity.begin(), intensity.end());
        chrom.first_rt = R_PosInf;
        chrom.last_rt = R_NegInf;
        for (double value : rt) {
          value = Rf_fround(value, 5);
          chrom.rt.push_back(value);
          chrom.first_rt = std::min(chrom.first_rt, value);
          chrom.last_rt = std::max(chrom.last_rt, value);
        }
        nodes[index].push_back(std::move(chrom));
      }
      loaded[index] = true;
    }
    return nodes[index];
  };

  NumericVector result(node1.size());
  Values grid(grid_length), similarities;
  std::vector<Values> aligned1, aligned2;
  for (int edge = 0; edge < node1.size(); ++edge) {
    if (edge % 1000 == 0) Rcpp::checkUserInterrupt();
    const std::vector<Chromatogram>& chroms1 = load(node1[edge]);
    const std::vector<Chromatogram>& chroms2 = load(node2[edge]);
    const double mean = (rt1[edge] + rt2[edge]) * 60 / 2;
    const double from = mean - delta, to = mean + delta;
    const double step = (to - from) / (grid_length - 1);
    for (int k = 0; k < grid_length; ++k) {
      const double offset = k * step;
      const double value = k == 0 ? from : (k == grid_length - 1 ? to : from + offset);
      grid[k] = Rf_fround(value, 5);
    }
    aligned1.resize(chroms1.size());
    aligned2.resize(chroms2.size());
    for (size_t i = 0; i < chroms1.size(); ++i) align_to_grid(grid, chroms1[i], aligned1[i]);
    for (size_t j = 0; j < chroms2.size(); ++j) align_to_grid(grid, chroms2[j], aligned2[j]);
    similarities.clear();
    for (const Values& a : aligned1) {
      for (const Values& b : aligned2) {
        if (a.size() != b.size()) stop("Aligned chromatograms have different lengths.");
        const double cosine = dot(a, b) / (std::sqrt(dot(a, a)) * std::sqrt(dot(b, b)));
        if (!ISNAN(cosine)) similarities.push_back(cosine);
      }
    }
    const size_t n = similarities.size();
    if (n == 0) {
      result[edge] = NA_REAL;
      continue;
    }
    std::sort(similarities.begin(), similarities.end());
    if (n % 2 == 1) {
      result[edge] = similarities[n / 2];
    } else {
      const double low = similarities[n / 2 - 1], high = similarities[n / 2];
      double middle = (low + high) / 2;
      middle += ((low - middle) + (high - middle)) / 2;
      result[edge] = middle;
    }
  }
  return result;
}

