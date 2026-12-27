#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include <utility>

using namespace Rcpp;

namespace {
using Row = std::array<double, 13>;
using Values = std::vector<double>;

// R's median averages the middle pair using mean's residual correction.
double midpoint(double a, double b) {
    long double center = (static_cast<long double>(a) + b) / 2;
    return center + ((a - center) + (b - center)) / 2;
}

double median(Values& x) {
    const auto mid = x.begin() + x.size() / 2;
    std::nth_element(x.begin(), mid, x.end());
    if (x.size() % 2) return *mid;
    return midpoint(*std::max_element(x.begin(), mid), *mid);
}

// Reuse storage across mass intervals. Only touched scans need resetting.
struct Trace {
    Values totals, noise, signal, scratch, ratios;
    std::vector<int> seen, eligible;
    std::vector<bool> supported;
    NumericMatrix windows;
    NumericVector time;
    bool fia, automatic;
    double required, fraction, threshold;

    Trace(const List& pool, NumericVector rt, const List& config, double minimum)
        : totals(as<NumericVector>(pool["floor"]).size()), noise(as<Values>(pool["floor"])),
          supported(noise.size()), time(rt), fia(as<std::string>(config["mode"]) == "FIA"),
          automatic(Rf_isNull(config["minScans"])), required(minimum),
          fraction(as<double>(config["fraction"])), threshold(as<double>(config["sn"])) {
        if (pool.containsElementNamed("windows")) {
            windows = as<NumericMatrix>(pool["windows"]);
            if (windows.ncol() != 2 || windows.nrow() != static_cast<int>(noise.size()))
                stop("Invalid scan windows");
        }
        if (fia && time.size() != static_cast<int>(noise.size())) stop("Invalid FIA times");
        for (double& x : noise) x = std::max(x, std::numeric_limits<double>::epsilon());
    }

    void clear() {
        for (int s : seen) {
            totals[s] = 0;
            supported[s] = false;
        }
        seen.clear();
    }

    void add(int s, double y) {
        if (totals[s] == 0) seen.push_back(s);
        totals[s] += y;
    }

    int coverage(double low, double high) {
        if (!fia && !windows.nrow()) return noise.size();
        eligible.clear();
        for (int s = 0; s < static_cast<int>(noise.size()); ++s) {
            if (!windows.nrow() || totals[s] > 0 ||
                (windows(s, 0) <= high && windows(s, 1) >= low))
                eligible.push_back(s);
        }
        return eligible.size();
    }

    bool dimsPeak(Row& row) {
        double minimum = automatic ? std::min(2.0, row[12]) : required;
        minimum = std::max(minimum, std::ceil(row[12] * fraction));
        if (seen.size() < minimum) return false;
        scratch.clear();
        ratios.clear();
        for (int s : seen) {
            double sn = totals[s] / noise[s];
            if (sn < threshold) continue;
            supported[s] = true;
            scratch.push_back(totals[s]);
            ratios.push_back(sn);
        }
        if (scratch.empty() || scratch.size() < minimum) return false;
        row[3] = row[4] = row[5] = -1;
        row[6] = median(scratch);
        row[7] = *std::max_element(scratch.begin(), scratch.end());
        row[8] = median(ratios);
        row[11] = scratch.size();
        return true;
    }

    bool fiaPeak(Row& row) {
        const int n = eligible.size();
        if (n < 2 || seen.size() < required) return false;
        scratch.clear();
        for (int s : eligible) scratch.push_back(totals[s]);
        std::sort(scratch.begin(), scratch.end());
        // Match quantile(type = 7) at 0.2 and mad() on the lower half.
        double pos = 1 + (n - 1) * 0.2;
        int j = static_cast<int>(pos);
        double f = pos - j;
        double baseline = (1 - f) * scratch[j - 1] + f * scratch[j];
        double center = midpoint(scratch[(n - 1) / 2], scratch[n / 2]);
        scratch.erase(std::upper_bound(scratch.begin(), scratch.end(), center), scratch.end());
        double lower = median(scratch);
        for (double& x : scratch) x = std::abs(x - lower);
        double mad = 1.4826 * median(scratch);
        signal.resize(n);
        for (int k = 0; k < n; ++k) {
            int s = eligible[k];
            double value = totals[s] - baseline;
            signal[k] = value > 0 && value / std::max(noise[s], mad) >= threshold ? value : 0;
        }

        // Integrate each contiguous run with adjacent zero-height endpoints.
        // Strict comparison keeps the first largest event, as in which.max.
        int first = -1, last = -1;
        for (int k = 0; k < n;) {
            if (!signal[k]) { ++k; continue; }
            int begin = k;
            while (k < n && signal[k] > 0) ++k;
            if (k - begin < required) continue;
            long double area = 0;
            for (int t = std::max(1, begin); t <= std::min(n - 1, k); ++t)
                area += (time[eligible[t]] - time[eligible[t - 1]]) *
                        (signal[t] + signal[t - 1]) / 2;
            if (first < 0 || static_cast<double>(area) > row[6]) {
                first = begin;
                last = k;
                row[6] = area;
            }
        }
        if (first < 0) return false;
        int apex = first;
        for (int k = first; k < last; ++k) {
            supported[eligible[k]] = true;
            if (signal[k] > signal[apex]) apex = k;
        }
        row[3] = time[eligible[apex]];
        row[4] = time[eligible[first]];
        row[5] = time[eligible[last - 1]];
        row[7] = signal[apex];
        row[8] = signal[apex] / std::max(noise[eligible[apex]], mad);
        row[11] = last - first;
        return true;
    }
};
} // namespace

// [[Rcpp::export]]
List infusionCandidates(List pool, NumericVector rt, List config, double minimum,
                        double gap, double bw, Function modes) {
    NumericVector mz = pool["mz"], mass = pool["mass"], y = pool["y"];
    IntegerVector scan = as<IntegerVector>(pool["scan"]);
    const int n = mz.size();
    if (scan.size() != n || mass.size() != n || y.size() != n)
        stop("Inconsistent centroid vectors");
    Trace trace(pool, rt, config, minimum);
    double ratio = config["valley"];
    std::vector<Row> rows;
    int evaluated = 0, splits = 0, candidates = 0;
    for (int i = 0; i < n; ++i) {
        if (scan[i] < 1 || scan[i] > static_cast<int>(trace.noise.size()) || !(y[i] > 0))
            stop("Invalid centroid observation");
    }
    const double ppm = config["ppm"];
    const double error = config["error"];
    if (!std::isfinite(ppm) || ppm <= 0 || !std::isfinite(gap) || gap <= 0 ||
        !std::isfinite(bw) || bw <= 0 || !std::isfinite(error) || error < 0)
        stop("Invalid mass tolerance, bandwidth or mass error");
    int proposed = 0, centroidSplits = 0, spanSplits = 0;
    struct Estimate {
        Row row{};
        double center = 0;
        double variance = 0;
    };

    // Use the same support, S/N, coverage and time rules when testing a
    // daughter interval as when reporting it. Trial results are disposable.
    auto measure = [&](int left, int right, Estimate& fit) {
        if (right - left < minimum) return false;
        trace.clear();
        for (int i = left; i < right; ++i) trace.add(scan[i] - 1, y[i]);
        Row& row = fit.row;
        row[12] = trace.coverage(mz[left], mz[right - 1]);
        if (!(trace.fia ? trace.fiaPeak(row) : trace.dimsPeak(row))) return false;

        long double weighted = 0, total = 0;
        row[1] = R_PosInf;
        int count = 0;
        double ss = 0;
        for (int i = left; i < right; ++i) {
            if (!trace.supported[scan[i] - 1]) continue;
            weighted += mz[i] * y[i];
            total += y[i];
            row[1] = std::min(row[1], mz[i]);
            row[2] = mz[i];
            // Each scan supplies at most one observation. Equal scan weights
            // prevent a single intense scan from dominating split evidence.
            double delta = mass[i] - fit.center;
            fit.center += delta / ++count;
            ss += delta * (mass[i] - fit.center);
        }
        if (!count) return false;
        double variance = count > 1 ? ss / (count - 1) : 0;
        fit.variance = std::max(variance, error * error) / count;
        row[0] = static_cast<double>(weighted) / static_cast<double>(total);
        row[9] = NA_REAL;
        row[10] = row[7];
        return true;
    };

    // Adjacent mass gaps can chain across the entire tolerance. End the
    // interval at its largest conflicting gap before either the full span
    // exceeds ppm or a scan contributes a second resolved centroid.
    std::vector<int> previous(trace.noise.size(), -1);
    std::vector<std::pair<int, int>> pending;
    std::vector<int> boundaries;
    int intervals = 0;
    for (int begin = 0, end; begin < n; begin = end) {
        if ((intervals++ & 1023) == 0) checkUserInterrupt();
        for (end = begin; end < n; ++end) {
            if (end > begin && mass[end] - mass[end - 1] > gap) break;
            int prior = previous[scan[end] - 1];
            bool repeated = prior >= begin && prior < end;
            if (repeated || mass[end] - mass[begin] > ppm) {
                int cut = (repeated ? prior : begin) + 1;
                for (int i = cut + 1; i <= end; ++i)
                    if (mass[i] - mass[i - 1] > mass[cut] - mass[cut - 1]) cut = i;
                if (repeated) ++centroidSplits;
                else ++spanSplits;
                end = cut;
                break;
            }
            previous[scan[end] - 1] = end;
        }
        if (end - begin < minimum) continue;
        boundaries.clear();
        if (ratio > 0 && mass[end - 1] - mass[begin] > 2 * bw) {
            ++evaluated;
            Range r(begin, end - 1);
            NumericVector cuts = modes(NumericVector(mass[r]), NumericVector(y[r]), bw, ratio);
            for (double cut : cuts) {
                int k = std::lower_bound(mass.begin() + begin, mass.begin() + end, cut) - mass.begin();
                if (k > begin && k < end && (boundaries.empty() || boundaries.back() != k))
                    boundaries.push_back(k);
            }
            proposed += boundaries.size();
            // Prefer the widest valley gap; retry other valleys if it fails.
            std::stable_sort(boundaries.begin(), boundaries.end(), [&](int a, int b) {
                return mass[a] - mass[a - 1] > mass[b] - mass[b - 1];
            });
        }

        pending.emplace_back(begin, end);
        while (!pending.empty()) {
            int left = pending.back().first, right = pending.back().second;
            pending.pop_back();
            bool divided = false;
            for (int cut : boundaries) {
                if (cut - left < 2 || right - cut < 2) continue;
                Estimate a, b;
                if (!measure(left, cut, a) || !measure(cut, right, b)) continue;
                if (a.row[11] < 2 || b.row[11] < 2) continue;
                // Conservative separation rule, not a calibrated p-value.
                if (b.center - a.center <= 3 * std::sqrt(a.variance + b.variance)) continue;
                ++splits;
                pending.emplace_back(cut, right);
                pending.emplace_back(left, cut);
                divided = true;
                break;
            }
            if (!divided) {
                // No admissible valley: evaluate the intact parent instead
                // of discarding both pieces of a drifting ion.
                ++candidates;
                Estimate fit;
                if (measure(left, right, fit)) rows.push_back(fit.row);
            }
        }
    }
    NumericMatrix peaks(rows.size(), 13);
    for (size_t i = 0; i < rows.size(); ++i)
        for (int j = 0; j < 13; ++j) peaks(i, j) = rows[i][j];
    return List::create(_["peaks"] = peaks, _["evaluated"] = evaluated,
                        _["proposed"] = proposed, _["splits"] = splits,
                        _["centroid_splits"] = centroidSplits, _["span_splits"] = spanSplits,
                        _["candidates"] = candidates);
}

// Regions separated by more than ppm are independent. A region whose full
// span fits and whose samples are unique is already a complete-linkage bin.
// [[Rcpp::export]]
List infusionRegions(IntegerVector order, NumericVector mass, IntegerVector sample,
                     double ppm, Function resolve) {
    const int n = order.size();
    if (mass.size() != n || sample.size() != n) stop("Invalid alignment vectors");
    for (int i : order) {
        if (i < 1 || i > n || sample[i - 1] < 1) stop("Invalid alignment index");
    }
    std::vector<int> stamp(n, -1);
    List bins(n);
    int count = 0;
    for (int start = 0, end; start < n; start = end) {
        if ((count & 1023) == 0) checkUserInterrupt();
        bool duplicate = false;
        end = start;
        do {
            // Sample IDs can exceed n when some files have no peaks.
            int s = sample[order[end] - 1] - 1;
            if (s >= n || stamp[s] == start) duplicate = true;
            else stamp[s] = start;
            ++end;
        } while (end < n && mass[order[end] - 1] - mass[order[end - 1] - 1] <= ppm);
        IntegerVector idx(order.begin() + start, order.begin() + end);
        if (end == start + 1 ||
            (!duplicate && mass[order[end - 1] - 1] - mass[order[start] - 1] <= ppm)) {
            bins[count++] = idx;
        } else {
            List parts = resolve(idx);
            if (parts.size() > n - count) stop("Invalid alignment partition");
            for (int j = 0; j < parts.size(); ++j) bins[count++] = parts[j];
        }
    }
    return List(bins.begin(), bins.begin() + count);
}

// [[Rcpp::export]]
NumericMatrix infusionMatrix(List bins, NumericVector mz, IntegerVector sample,
                             NumericVector intensity, int files) {
    if (files < 1 || files > INT_MAX - 3 || sample.size() != mz.size() ||
        intensity.size() != mz.size()) stop("Invalid feature matrix dimensions");
    NumericMatrix result(bins.size(), files + 3);
    std::fill(result.begin(), result.end(), NA_REAL);
    for (int i = 0; i < bins.size(); ++i) {
        IntegerVector indices = bins[i];
        if (!indices.size()) stop("Empty feature group");
        long double sum = 0;
        double low = R_PosInf, high = R_NegInf;
        for (int index : indices) {
            if (index < 1 || index > mz.size()) stop("Invalid peak index");
            int j = index - 1;
            if (sample[j] < 1 || sample[j] > files) stop("Invalid sample index");
            sum += mz[j];
            low = std::min(low, mz[j]);
            high = std::max(high, mz[j]);
            double& cell = result(i, sample[j] + 2);
            if (ISNA(cell) || intensity[j] > cell) cell = intensity[j];
        }
        // Match R's corrected arithmetic mean.
        long double center = sum / indices.size(), correction = 0;
        for (int index : indices) correction += mz[index - 1] - center;
        result(i, 0) = center + correction / indices.size();
        result(i, 1) = low;
        result(i, 2) = high;
    }
    return result;
}
