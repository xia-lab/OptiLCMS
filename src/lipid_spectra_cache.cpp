#include <Rcpp.h>
#include "sqlite/sqlite3.h"

#include <algorithm>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

using namespace Rcpp;

namespace {

struct Database {
  sqlite3* db = nullptr;
  ~Database() { if (db) sqlite3_close_v2(db); }
};

struct Statement {
  sqlite3_stmt* stmt = nullptr;
  Statement(sqlite3* db, const char* sql) {
    if (sqlite3_prepare_v2(db, sql, -1, &stmt, nullptr) != SQLITE_OK)
      stop("SQLite prepare failed: %s", sqlite3_errmsg(db));
  }
  ~Statement() { if (stmt) sqlite3_finalize(stmt); }
};

void check(sqlite3* db, int result, const char* action) {
  if (result != SQLITE_OK) stop("%s: %s", action, sqlite3_errmsg(db));
}

void exec(sqlite3* db, const char* sql) {
  char* error = nullptr;
  int result = sqlite3_exec(db, sql, nullptr, nullptr, &error);
  if (result != SQLITE_OK) {
    std::string message = error ? error : sqlite3_errmsg(db);
    sqlite3_free(error);
    stop("SQLite operation failed: %s", message.c_str());
  }
}

void bind_text(sqlite3* db, sqlite3_stmt* s, int index, const std::string& value) {
  check(db, sqlite3_bind_text(s, index, value.c_str(), -1, SQLITE_TRANSIENT), "SQLite bind failed");
}

void bind_double(sqlite3* db, sqlite3_stmt* s, int index, double value) {
  check(db, sqlite3_bind_double(s, index, value), "SQLite bind failed");
}

std::string text(sqlite3_stmt* s, int column) {
  const unsigned char* value = sqlite3_column_text(s, column);
  return value ? reinterpret_cast<const char*>(value) : "";
}

double number(sqlite3_stmt* s, int column) {
  return sqlite3_column_type(s, column) == SQLITE_NULL ? NA_REAL : sqlite3_column_double(s, column);
}

void done(sqlite3* db, sqlite3_stmt* s) {
  if (sqlite3_step(s) != SQLITE_DONE) stop("SQLite statement failed: %s", sqlite3_errmsg(db));
}

std::unique_ptr<Database> open_db(const std::string& path, int flags) {
  std::unique_ptr<Database> db(new Database());
  int status = sqlite3_open_v2(path.c_str(), &db->db, flags, nullptr);
  if (status != SQLITE_OK) stop("Cannot open SQLite database '%s': %s", path.c_str(), sqlite3_errmsg(db->db));
  check(db->db, sqlite3_busy_timeout(db->db, 30000), "SQLite busy timeout failed");
  return db;
}

struct Source {
  std::unique_ptr<Database> db;
  std::unique_ptr<Statement> lipids;
  std::unique_ptr<Statement> positive;
  std::unique_ptr<Statement> negative;
  std::unordered_set<std::string> requested;
  bool filter = false;
  bool finished = false;
};

struct Cache {
  std::unique_ptr<Database> db;
};

void reset(sqlite3* db, sqlite3_stmt* stmt) {
  check(db, sqlite3_reset(stmt), "SQLite reset failed");
  check(db, sqlite3_clear_bindings(stmt), "SQLite clear bindings failed");
}

void validate_cache(sqlite3* db, const std::string& collision, const std::string& fingerprint) {
  Statement meta(db, "SELECT value FROM lipid_cache_meta WHERE key=?1");
  for (const auto& entry : std::vector<std::pair<std::string, std::string>>{
       {"schema", "1"}, {"collision", collision}, {"fingerprint", fingerprint}}) {
    bind_text(db, meta.stmt, 1, entry.first);
    if (sqlite3_step(meta.stmt) != SQLITE_ROW || text(meta.stmt, 0) != entry.second)
      stop("Reference database has an incompatible schema, collision type, or generator version.");
    reset(db, meta.stmt);
  }
}

void bind_key(sqlite3* db, sqlite3_stmt* stmt, const std::string& name, double mass,
              const std::string& adduct) {
  bind_text(db, stmt, 1, name);
  bind_double(db, stmt, 2, mass);
  bind_text(db, stmt, 3, adduct);
}

} // namespace

// [[Rcpp::export]]
SEXP lipid_cache_source_open_cpp(std::string path, CharacterVector names) {
  std::unique_ptr<Source> src(new Source());
  src->db = open_db(path, SQLITE_OPEN_READONLY);
  src->filter = names.size() > 0;
  for (const auto& name : names) src->requested.insert(as<std::string>(name));
  sqlite3* db = src->db->db;
  src->lipids.reset(new Statement(db,
    "SELECT lipids_index, AbbreName, IUPACName, ExactMass, MolecularWeight FROM lipids "
    "WHERE lipids_index IS NOT NULL"));
  src->positive.reset(new Statement(db,
    "SELECT DISTINCT adduct, precursor_mz FROM spectra_pos WHERE lipids_index=?1"));
  src->negative.reset(new Statement(db,
    "SELECT DISTINCT adduct, precursor_mz FROM spectra_neg WHERE lipids_index=?1"));
  return XPtr<Source>(src.release(), true);
}

// [[Rcpp::export]]
List lipid_cache_source_next_cpp(SEXP handle, int batch_size) {
  XPtr<Source> src(handle);
  sqlite3* db = src->db->db;
  List result;
  if (src->finished) return result;
  unsigned int scanned = 0;
  while (result.size() < batch_size) {
    if (++scanned % 8192 == 0) Rcpp::checkUserInterrupt();
    int status = sqlite3_step(src->lipids->stmt);
    if (status == SQLITE_DONE) {
      src->finished = true;
      break;
    }
    if (status != SQLITE_ROW) stop("Failed reading lipid records: %s", sqlite3_errmsg(db));
    std::string name = text(src->lipids->stmt, 1);
    if (name.empty()) name = text(src->lipids->stmt, 2);
    if (src->filter && src->requested.find(name) == src->requested.end()) continue;
    sqlite3_int64 id = sqlite3_column_int64(src->lipids->stmt, 0);
    std::vector<std::string> adducts, modes;
    std::vector<double> precursors;
    for (int polarity = 0; polarity < 2; ++polarity) {
      sqlite3_stmt* stmt = polarity == 0 ? src->positive->stmt : src->negative->stmt;
      check(db, sqlite3_bind_int64(stmt, 1, id), "SQLite bind failed");
      while ((status = sqlite3_step(stmt)) == SQLITE_ROW) {
        adducts.push_back(text(stmt, 0));
        precursors.push_back(number(stmt, 1));
        modes.push_back(polarity == 0 ? "Positive" : "Negative");
      }
      if (status != SQLITE_DONE) stop("Failed reading lipid adducts: %s", sqlite3_errmsg(db));
      reset(db, stmt);
    }
    result.push_back(List::create(_["name"] = name,
      _["exact_mass"] = number(src->lipids->stmt, 3),
      _["molecular_weight"] = number(src->lipids->stmt, 4),
      _["adduct"] = wrap(adducts), _["precursor"] = wrap(precursors), _["mode"] = wrap(modes)));
  }
  return result;
}

// [[Rcpp::export]]
void lipid_cache_source_close_cpp(SEXP handle) {
  XPtr<Source> src(handle);
  src.release();
}

// [[Rcpp::export]]
SEXP lipid_cache_open_cpp(std::string path, std::string collision, std::string fingerprint, bool create) {
  std::unique_ptr<Cache> cache(new Cache());
  cache->db = open_db(path, SQLITE_OPEN_READWRITE | (create ? SQLITE_OPEN_CREATE : 0));
  sqlite3* db = cache->db->db;
  if (create) {
    Statement check_tables(db, "SELECT COUNT(*) FROM sqlite_master WHERE type='table'");
    if (sqlite3_step(check_tables.stmt) != SQLITE_ROW || sqlite3_column_int(check_tables.stmt, 0) != 0)
      stop("Output database already contains tables; refusing to overwrite it.");
    exec(db, "BEGIN IMMEDIATE");
    try {
      exec(db, "CREATE TABLE lipid_cache_meta (key TEXT PRIMARY KEY, value TEXT NOT NULL) WITHOUT ROWID");
      exec(db, "CREATE TABLE lipid_spectra (name TEXT NOT NULL, mass REAL NOT NULL, adduct TEXT NOT NULL, "
               "spectrum BLOB NOT NULL, PRIMARY KEY(name,mass,adduct)) WITHOUT ROWID");
      exec(db, "CREATE TABLE lipid_source_spectra (source_name TEXT NOT NULL, name TEXT NOT NULL, "
               "mass REAL NOT NULL, adduct TEXT NOT NULL, "
               "PRIMARY KEY(source_name,name,mass,adduct)) WITHOUT ROWID");
      exec(db, "CREATE TABLE lipid_completed (source_name TEXT NOT NULL, mass REAL NOT NULL, "
               "adduct TEXT NOT NULL, skipped INTEGER NOT NULL, "
               "PRIMARY KEY(source_name,mass,adduct)) WITHOUT ROWID");
      Statement insert(db, "INSERT INTO lipid_cache_meta VALUES (?1,?2)");
      for (const auto& entry : std::vector<std::pair<std::string, std::string>>{
           {"schema", "1"}, {"collision", collision}, {"fingerprint", fingerprint}}) {
        bind_text(db, insert.stmt, 1, entry.first);
        bind_text(db, insert.stmt, 2, entry.second);
        done(db, insert.stmt);
        reset(db, insert.stmt);
      }
      exec(db, "COMMIT");
    } catch (...) {
      sqlite3_exec(db, "ROLLBACK", nullptr, nullptr, nullptr);
      throw;
    }
  }
  validate_cache(db, collision, fingerprint);
  return XPtr<Cache>(cache.release(), true);
}

// [[Rcpp::export]]
void lipid_cache_close_cpp(SEXP handle) {
  XPtr<Cache> cache(handle);
  cache.release();
}

// [[Rcpp::export]]
int lipid_cache_completed_cpp(SEXP handle, std::string name, double mass, std::string adduct) {
  XPtr<Cache> cache(handle);
  sqlite3* db = cache->db->db;
  Statement stmt(db, "SELECT skipped FROM lipid_completed WHERE source_name=?1 AND mass=?2 AND adduct=?3");
  bind_key(db, stmt.stmt, name, mass, adduct);
  int status = sqlite3_step(stmt.stmt);
  if (status != SQLITE_ROW && status != SQLITE_DONE) stop("Cache lookup failed: %s", sqlite3_errmsg(db));
  return status == SQLITE_ROW ? sqlite3_column_int(stmt.stmt, 0) : -1;
}

// [[Rcpp::export]]
LogicalVector lipid_cache_has_cpp(SEXP handle, CharacterVector names, double mass, std::string adduct) {
  XPtr<Cache> cache(handle);
  sqlite3* db = cache->db->db;
  Statement stmt(db, "SELECT 1 FROM lipid_spectra WHERE name=?1 AND mass=?2 AND adduct=?3");
  LogicalVector result(names.size());
  for (R_xlen_t i = 0; i < names.size(); ++i) {
    bind_key(db, stmt.stmt, as<std::string>(names[i]), mass, adduct);
    int status = sqlite3_step(stmt.stmt);
    if (status != SQLITE_ROW && status != SQLITE_DONE) stop("Cache lookup failed: %s", sqlite3_errmsg(db));
    result[i] = status == SQLITE_ROW;
    reset(db, stmt.stmt);
  }
  return result;
}

// [[Rcpp::export]]
void lipid_cache_write_cpp(SEXP handle, std::string source_name, double mass, std::string adduct,
                           CharacterVector names, List spectra) {
  if (names.size() != spectra.size()) stop("Spectrum and name counts do not match.");
  XPtr<Cache> cache(handle);
  sqlite3* db = cache->db->db;
  exec(db, "BEGIN IMMEDIATE");
  try {
    Statement insert(db, "INSERT OR IGNORE INTO lipid_spectra VALUES (?1,?2,?3,?4)");
    Statement link(db, "INSERT OR IGNORE INTO lipid_source_spectra VALUES (?1,?2,?3,?4)");
    for (R_xlen_t i = 0; i < names.size(); ++i) {
      std::string name = as<std::string>(names[i]);
      if (!Rf_isNull(spectra[i])) {
        RawVector blob(spectra[i]);
        bind_key(db, insert.stmt, name, mass, adduct);
        check(db, sqlite3_bind_blob(insert.stmt, 4, RAW(blob), blob.size(), SQLITE_TRANSIENT),
              "SQLite blob bind failed");
        done(db, insert.stmt);
        reset(db, insert.stmt);
      }
      bind_text(db, link.stmt, 1, source_name);
      bind_text(db, link.stmt, 2, name);
      bind_double(db, link.stmt, 3, mass);
      bind_text(db, link.stmt, 4, adduct);
      done(db, link.stmt);
      reset(db, link.stmt);
    }
    exec(db, "COMMIT");
  } catch (...) {
    sqlite3_exec(db, "ROLLBACK", nullptr, nullptr, nullptr);
    throw;
  }
}

// [[Rcpp::export]]
void lipid_cache_complete_cpp(SEXP handle, std::string name, double mass, std::string adduct, int skipped) {
  XPtr<Cache> cache(handle);
  sqlite3* db = cache->db->db;
  Statement stmt(db, "INSERT OR IGNORE INTO lipid_completed VALUES (?1,?2,?3,?4)");
  bind_key(db, stmt.stmt, name, mass, adduct);
  check(db, sqlite3_bind_int(stmt.stmt, 4, skipped), "SQLite bind failed");
  done(db, stmt.stmt);
}

// [[Rcpp::export]]
List lipid_cache_read_cpp(std::string path, std::string source_name, std::string hypothesis,
                          double mass, std::string adduct, int limit, int offset) {
  std::unique_ptr<Database> cache = open_db(path, SQLITE_OPEN_READONLY);
  sqlite3* db = cache->db;
  Statement meta(db, "SELECT value FROM lipid_cache_meta WHERE key='schema'");
  if (sqlite3_step(meta.stmt) != SQLITE_ROW || text(meta.stmt, 0) != "1")
    stop("Not a compatible lipid reference database.");
  Statement collision(db, "SELECT value FROM lipid_cache_meta WHERE key='collision'");
  if (sqlite3_step(collision.stmt) != SQLITE_ROW)
    stop("Reference database is missing its collision type.");
  std::string collision_type = text(collision.stmt, 0);
  if (collision_type != "EID" && collision_type != "OAD")
    stop("Reference database has an invalid collision type.");
  Statement stmt(db, "SELECT s.name, s.mass, s.adduct, s.spectrum FROM lipid_source_spectra AS m "
    "JOIN lipid_spectra AS s ON s.name=m.name AND s.mass=m.mass AND s.adduct=m.adduct "
    "WHERE m.source_name=?1 AND (?2='' OR m.name=?2) AND (?3 IS NULL OR m.mass=?3) "
    "AND (?4='' OR m.adduct=?4) ORDER BY m.name,m.mass,m.adduct LIMIT ?5 OFFSET ?6");
  bind_text(db, stmt.stmt, 1, source_name);
  bind_text(db, stmt.stmt, 2, hypothesis);
  if (NumericVector::is_na(mass)) check(db, sqlite3_bind_null(stmt.stmt, 3), "SQLite bind failed");
  else bind_double(db, stmt.stmt, 3, mass);
  bind_text(db, stmt.stmt, 4, adduct);
  check(db, sqlite3_bind_int(stmt.stmt, 5, limit + 1), "SQLite bind failed");
  check(db, sqlite3_bind_int(stmt.stmt, 6, offset), "SQLite bind failed");
  std::vector<std::string> names, adducts;
  std::vector<double> masses;
  List spectra;
  bool more = false;
  int status;
  while ((status = sqlite3_step(stmt.stmt)) == SQLITE_ROW) {
    if (names.size() == static_cast<size_t>(limit)) { more = true; break; }
    names.push_back(text(stmt.stmt, 0));
    masses.push_back(number(stmt.stmt, 1));
    adducts.push_back(text(stmt.stmt, 2));
    int length = sqlite3_column_bytes(stmt.stmt, 3);
    const unsigned char* bytes = static_cast<const unsigned char*>(sqlite3_column_blob(stmt.stmt, 3));
    if (!bytes || length <= 0) stop("Invalid spectrum blob in reference database.");
    RawVector blob(length);
    std::copy(bytes, bytes + length, blob.begin());
    spectra.push_back(blob);
  }
  if (status != SQLITE_DONE && status != SQLITE_ROW) stop("Cache read failed: %s", sqlite3_errmsg(db));
  return List::create(_["name"] = wrap(names), _["mass"] = wrap(masses),
                      _["adduct"] = wrap(adducts), _["spectra"] = spectra,
                      _["has_more"] = more, _["collision_type"] = collision_type);
}
