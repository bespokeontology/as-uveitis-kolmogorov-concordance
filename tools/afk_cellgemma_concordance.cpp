// SPDX-License-Identifier: Apache-2.0
// bespoke ontology — Stage 10C AlphaFold Kinome + CellGemma-E4B Concordance Engine
// Pure C++17 | Zero external dependencies | Zero network sockets | Full RELRO
//
// Evaluates co-expression-gated EMBL-EBI AlphaFold Kinome (CC BY-NC 4.0) Ser/Thr
// interaction weights W_AFK(k, s | c), CD39/CD73 ectonucleotidase gating G_ecto(c),
// and paired MC32 (repA 42..73 vs repB 1042..1073) Kolmogorov concordance metrics
// (D_KS, exact 1D Wasserstein-1 W1, CVaR_0.96, top-4% Jaccard J4, Pearson r, and
// ISO 5725-2 repeatability s_r) across Arm A (Methotrexate 6-locus folate-adenosine
// module) versus Arm B (14-locus AS/ERA-uveitis + Ser/Thr bypass module).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace bespoke_afk {

static constexpr double kStage10BBaselineSr = 0.002729;
static constexpr double kCvarAlpha = 0.96;
static constexpr double kTopTailFraction = 0.04;

// FDA BLA 125433 (IV golimumab 80 mg/m2 or 2 mg/kg Q8W) & intracellular MTX-PG kinetics:
// - Adult AS steady-state Week-8 IV trough mean: 0.74 ug/mL (SD 0.51)
// - Population-PK clearance increase without concomitant MTX: ~9% (factor 1.0 / 1.09 = 0.917431)
// - Conservative Bayesian upper bound trough retention factor off MTX: 0.75..0.917431
// - Intracellular erythrocyte MTX-polyglutamate median elimination half-life t1/2(e): 3.1 weeks (PMC8450605)
static constexpr double kFdaIvGolimumabAsMeanTroughUgMl = 0.74;
static constexpr double kFdaIvGolimumabPopPkNoMtxRetention = 1.0 / 1.09;
static constexpr double kMtxPgMedianHalfLifeWeeks = 3.1;

static double eval_projected_iv_golimumab_trough_off_mtx(
    double measured_trough_ug_ml, bool conservative_25pct_bound = false) {
  if (measured_trough_ug_ml <= 0.0) return 0.0;
  const double retention =
      conservative_25pct_bound ? 0.75 : kFdaIvGolimumabPopPkNoMtxRetention;
  return measured_trough_ug_ml * retention;
}

static double eval_intracellular_mtx_pg_remaining_fraction(double weeks_since_stop) {
  if (weeks_since_stop <= 0.0) return 1.0;
  return std::exp(-std::log(2.0) * (weeks_since_stop / kMtxPgMedianHalfLifeWeeks));
}


// Pure-C++17 FIPS 180-4 SHA-256 (zero OpenSSL / libcrypto dependency)
class Sha256 {
 public:
  Sha256() { reset(); }

  void reset() {
    state_[0] = 0x6a09e667u;
    state_[1] = 0xbb67ae85u;
    state_[2] = 0x3c6ef372u;
    state_[3] = 0xa54ff53au;
    state_[4] = 0x510e527fu;
    state_[5] = 0x9b05688cu;
    state_[6] = 0x1f83d9abu;
    state_[7] = 0x5be0cd19u;
    bit_len_ = 0;
    buf_len_ = 0;
  }

  void update(const uint8_t* data, size_t len) {
    for (size_t i = 0; i < len; ++i) {
      buf_[buf_len_++] = data[i];
      if (buf_len_ == 64) {
        transform(buf_.data());
        bit_len_ += 512;
        buf_len_ = 0;
      }
    }
  }

  void update(const std::string& s) {
    update(reinterpret_cast<const uint8_t*>(s.data()), s.size());
  }

  std::string hex_digest() {
    uint64_t total_bits = bit_len_ + static_cast<uint64_t>(buf_len_) * 8ULL;
    buf_[buf_len_++] = 0x80u;
    if (buf_len_ > 56) {
      while (buf_len_ < 64) buf_[buf_len_++] = 0x00u;
      transform(buf_.data());
      buf_len_ = 0;
    }
    while (buf_len_ < 56) buf_[buf_len_++] = 0x00u;
    for (int i = 7; i >= 0; --i) {
      buf_[buf_len_++] = static_cast<uint8_t>((total_bits >> (i * 8)) & 0xffu);
    }
    transform(buf_.data());
    buf_len_ = 0;

    std::ostringstream oss;
    oss << std::hex << std::setfill('0');
    for (uint32_t w : state_) {
      oss << std::setw(8) << w;
    }
    return oss.str();
  }

  static std::string hash_string(const std::string& s) {
    Sha256 h;
    h.update(s);
    return h.hex_digest();
  }

  static std::string hash_file(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) throw std::runtime_error("Cannot open file for SHA-256: " + path);
    Sha256 h;
    std::array<char, 8192> chunk{};
    while (ifs.good()) {
      ifs.read(chunk.data(), static_cast<std::streamsize>(chunk.size()));
      std::streamsize got = ifs.gcount();
      if (got > 0) {
        h.update(reinterpret_cast<const uint8_t*>(chunk.data()),
                 static_cast<size_t>(got));
      }
    }
    return h.hex_digest();
  }

 private:
  static inline uint32_t rotr(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32u - n));
  }

  void transform(const uint8_t block[64]) {
    static constexpr std::array<uint32_t, 64> k = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu,
        0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u, 0xd807aa98u, 0x12835b01u,
        0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u,
        0xc19bf174u, 0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
        0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau, 0x983e5152u,
        0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u,
        0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu,
        0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
        0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u,
        0xd6990624u, 0xf40e3585u, 0x106aa070u, 0x19a4c116u, 0x1e376c08u,
        0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu,
        0x682e6ff3u, 0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
        0x90befffaU, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u};

    std::array<uint32_t, 64> w{};
    for (size_t i = 0; i < 16; ++i) {
      w[i] = (static_cast<uint32_t>(block[i * 4]) << 24) |
             (static_cast<uint32_t>(block[i * 4 + 1]) << 16) |
             (static_cast<uint32_t>(block[i * 4 + 2]) << 8) |
             (static_cast<uint32_t>(block[i * 4 + 3]));
    }
    for (size_t i = 16; i < 64; ++i) {
      uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
      uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
      w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }

    uint32_t a = state_[0];
    uint32_t b = state_[1];
    uint32_t c = state_[2];
    uint32_t d = state_[3];
    uint32_t e = state_[4];
    uint32_t f = state_[5];
    uint32_t g = state_[6];
    uint32_t h = state_[7];

    for (size_t i = 0; i < 64; ++i) {
      uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
      uint32_t ch = (e & f) ^ ((~e) & g);
      uint32_t temp1 = h + S1 + ch + k[i] + w[i];
      uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
      uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
      uint32_t temp2 = S0 + maj;

      h = g;
      g = f;
      f = e;
      e = d + temp1;
      d = c;
      c = b;
      b = a;
      a = temp1 + temp2;
    }

    state_[0] += a;
    state_[1] += b;
    state_[2] += c;
    state_[3] += d;
    state_[4] += e;
    state_[5] += f;
    state_[6] += g;
    state_[7] += h;
  }

  std::array<uint32_t, 8> state_{};
  std::array<uint8_t, 64> buf_{};
  uint64_t bit_len_ = 0;
  size_t buf_len_ = 0;
};

// Kahan compensated FP64 accumulator
struct KahanAccumulator {
  double sum = 0.0;
  double c = 0.0;

  void add(double val) {
    double y = val - c;
    double t = sum + y;
    c = (t - sum) - y;
    sum = t;
  }
};

struct TargetSpec {
  std::string uniprot_id;
  std::string gene_symbol;
  std::string pathway_arm;  // "AS_ERA_AXIS" or "MTX_FOLATE_ADENOSINE"
  std::string key_sites;
};

static const std::vector<TargetSpec>& canonical_14_panel() {
  static const std::vector<TargetSpec> kPanel = {
      {"P40763", "STAT3", "AS_ERA_AXIS", "S727"},
      {"Q9BZS1", "FOXP3", "AS_ERA_AXIS", "S422,S19,T175,S418"},
      {"P51449", "RORC", "AS_ERA_AXIS", "S182"},
      {"O43734", "TRAF3IP2", "AS_ERA_AXIS", "S311"},
      {"Q13546", "RIPK1", "AS_ERA_AXIS", "S166,S309,S320"},
      {"O43318", "MAP3K7", "AS_ERA_AXIS", "T184,T187,S412"},
      {"Q676U5", "ATG16L1", "AS_ERA_AXIS", "S278"},
      {"P00374", "DHFR", "MTX_FOLATE_ADENOSINE", "S_T_SCAN"},
      {"P04818", "TYMS", "MTX_FOLATE_ADENOSINE", "S_T_SCAN"},
      {"P31939", "ATIC", "MTX_FOLATE_ADENOSINE", "S_T_SCAN"},
      {"P49902", "ENTPD1", "MTX_FOLATE_ADENOSINE", "S_T_SCAN"},
      {"P21589", "NT5E", "MTX_FOLATE_ADENOSINE", "S_T_SCAN"},
      {"P29274", "ADORA2A", "MTX_FOLATE_ADENOSINE", "S_T_CTAIL"},
      {"P17612", "PRKACA", "MTX_FOLATE_ADENOSINE", "T197,S338"}};
  return kPanel;
}

static bool is_tyrosine_kinase_v1_excluded(const std::string& symbol) {
  static const std::set<std::string> kTyr = {
      "JAK1", "JAK2", "JAK3", "TYK2", "SYK", "BTK", "LCK", "FYN", "ZAP70", "SRC"};
  return kTyr.count(symbol) > 0;
}

enum class TrustTier {
  kVeryHigh,
  kHigh,
  kMedium,
  kLow,
  kVeryLowAbstain,
  kOutOfScopeTyrosine
};

static TrustTier parse_trust_tier(const std::string& raw,
                                  const std::string& site_residue,
                                  const std::string& kinase_symbol) {
  if ((!site_residue.empty() && (site_residue[0] == 'Y' || site_residue[0] == 'y')) ||
      is_tyrosine_kinase_v1_excluded(kinase_symbol)) {
    return TrustTier::kOutOfScopeTyrosine;
  }
  std::string s;
  for (char ch : raw) {
    if (ch >= 'A' && ch <= 'Z') s.push_back(static_cast<char>(ch - 'A' + 'a'));
    else if ((ch >= 'a' && ch <= 'z') || ch == '_') s.push_back(ch);
    else if (ch == ' ' || ch == '-') s.push_back('_');
  }
  if (s.find("very_high") != std::string::npos) return TrustTier::kVeryHigh;
  if (s.find("very_low") != std::string::npos || s.find("abstain") != std::string::npos) {
    return TrustTier::kVeryLowAbstain;
  }
  if (s.find("high") != std::string::npos) return TrustTier::kHigh;
  if (s.find("medium") != std::string::npos) return TrustTier::kMedium;
  return TrustTier::kLow;
}

static std::string trust_tier_name(TrustTier t) {
  switch (t) {
    case TrustTier::kVeryHigh: return "Very High";
    case TrustTier::kHigh: return "High";
    case TrustTier::kMedium: return "Medium";
    case TrustTier::kLow: return "Low";
    case TrustTier::kVeryLowAbstain: return "Very Low [Abstain]";
    case TrustTier::kOutOfScopeTyrosine: return "OUT_OF_SCOPE_TYROSINE_V1";
  }
  return "Low";
}

// Evaluates W_AFK(k, s | c) = P(k, s) * I[tier in {High, Very High}] * sqrt(E_c(k) * E_c(s))
static double eval_afk_edge_weight(double p_ks,
                                   TrustTier tier,
                                   double expr_kinase,
                                   double expr_substrate) {
  if (tier != TrustTier::kVeryHigh && tier != TrustTier::kHigh) {
    return 0.0;
  }
  if (p_ks <= 0.0 || expr_kinase <= 0.0 || expr_substrate <= 0.0) {
    return 0.0;
  }
  return p_ks * std::sqrt(expr_kinase * expr_substrate);
}

// Evaluates ectonucleotidase extracellular adenosine gate G_ecto(c) = sqrt(E_c(ENTPD1) * E_c(NT5E))
static double eval_ectonucleotidase_gate(double expr_entpd1_cd39,
                                         double expr_nt5e_cd73) {
  if (expr_entpd1_cd39 <= 0.0 || expr_nt5e_cd73 <= 0.0) return 0.0;
  return std::sqrt(expr_entpd1_cd39 * expr_nt5e_cd73);
}

// Exact empirical two-sample Kolmogorov-Smirnov statistic D_KS(A, B)
static double eval_two_sample_ks(std::vector<double> a, std::vector<double> b) {
  if (a.empty() || b.empty()) {
    throw std::invalid_argument("KS input vectors must be non-empty");
  }
  std::sort(a.begin(), a.end());
  std::sort(b.begin(), b.end());
  const double na = static_cast<double>(a.size());
  const double nb = static_cast<double>(b.size());
  size_t ia = 0;
  size_t ib = 0;
  double max_diff = 0.0;
  while (ia < a.size() && ib < b.size()) {
    const double next_x = std::min(a[ia], b[ib]);
    while (ia < a.size() && a[ia] <= next_x) ++ia;
    while (ib < b.size() && b[ib] <= next_x) ++ib;
    const double cdf_a = static_cast<double>(ia) / na;
    const double cdf_b = static_cast<double>(ib) / nb;
    max_diff = std::max(max_diff, std::fabs(cdf_a - cdf_b));
  }
  return max_diff;
}

// Exact 1D empirical Wasserstein-1 distance W1(A, B) = integral |F_A(x) - F_B(x)| dx
static double eval_wasserstein_1(std::vector<double> a, std::vector<double> b) {
  if (a.empty() || b.empty()) {
    throw std::invalid_argument("W1 input vectors must be non-empty");
  }
  std::sort(a.begin(), a.end());
  std::sort(b.begin(), b.end());

  std::vector<double> events;
  events.reserve(a.size() + b.size());
  events.insert(events.end(), a.begin(), a.end());
  events.insert(events.end(), b.begin(), b.end());
  std::sort(events.begin(), events.end());

  const double na = static_cast<double>(a.size());
  const double nb = static_cast<double>(b.size());
  size_t ia = 0;
  size_t ib = 0;
  KahanAccumulator acc;

  for (size_t i = 0; i + 1 < events.size(); ++i) {
    const double x0 = events[i];
    const double x1 = events[i + 1];
    while (ia < a.size() && a[ia] <= x0) ++ia;
    while (ib < b.size() && b[ib] <= x0) ++ib;
    const double dx = x1 - x0;
    if (dx > 0.0) {
      const double cdf_a = static_cast<double>(ia) / na;
      const double cdf_b = static_cast<double>(ib) / nb;
      acc.add(std::fabs(cdf_a - cdf_b) * dx);
    }
  }
  return acc.sum;
}

// Exact empirical upper-tail CVaR at alpha (default 0.96)
static double eval_cvar(std::vector<double> v, double alpha = kCvarAlpha) {
  if (v.empty() || alpha <= 0.0 || alpha >= 1.0) {
    throw std::invalid_argument("Invalid CVaR arguments");
  }
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  const double tail_mass = 1.0 - alpha;
  const double exact_cut = alpha * static_cast<double>(n);
  const size_t k_floor = static_cast<size_t>(std::floor(exact_cut));

  KahanAccumulator acc;
  if (k_floor < n) {
    const double frac_first = (static_cast<double>(k_floor + 1) - exact_cut) /
                              static_cast<double>(n);
    acc.add(frac_first * v[k_floor]);
    for (size_t i = k_floor + 1; i < n; ++i) {
      acc.add((1.0 / static_cast<double>(n)) * v[i]);
    }
  }
  return acc.sum / tail_mass;
}

// Top-4% index-set Jaccard overlap J4 between paired score vectors
static double eval_top4pct_jaccard(const std::vector<double>& a,
                                   const std::vector<double>& b) {
  if (a.size() != b.size() || a.empty()) {
    throw std::invalid_argument("Jaccard vectors must share non-zero length");
  }
  const size_t n = a.size();
  const size_t k = std::max<size_t>(
      1, static_cast<size_t>(std::ceil(kTopTailFraction * static_cast<double>(n))));

  auto top_k_indices = [n, k](const std::vector<double>& vec) {
    std::vector<size_t> idx(n);
    for (size_t i = 0; i < n; ++i) idx[i] = i;
    std::partial_sort(idx.begin(), idx.begin() + static_cast<std::ptrdiff_t>(k),
                      idx.end(), [&vec](size_t lhs, size_t rhs) {
                        if (vec[lhs] != vec[rhs]) return vec[lhs] > vec[rhs];
                        return lhs < rhs;
                      });
    idx.resize(k);
    std::sort(idx.begin(), idx.end());
    return idx;
  };

  const std::vector<size_t> top_a = top_k_indices(a);
  const std::vector<size_t> top_b = top_k_indices(b);
  std::vector<size_t> inter;
  std::set_intersection(top_a.begin(), top_a.end(), top_b.begin(), top_b.end(),
                        std::back_inserter(inter));
  const size_t union_sz = top_a.size() + top_b.size() - inter.size();
  return union_sz == 0 ? 1.0
                       : static_cast<double>(inter.size()) /
                             static_cast<double>(union_sz);
}

struct PairedRepeatability {
  double pearson_r = 0.0;
  double iso_5725_2_sr = 0.0;
};

static PairedRepeatability eval_paired_pearson_and_iso5725_sr(
    const std::vector<double>& rep_a, const std::vector<double>& rep_b) {
  if (rep_a.size() != rep_b.size() || rep_a.size() < 2) {
    throw std::invalid_argument("Paired MC32 vectors require equal length >= 2");
  }
  const size_t n = rep_a.size();
  KahanAccumulator sum_a, sum_b, sq_diff;
  for (size_t i = 0; i < n; ++i) {
    sum_a.add(rep_a[i]);
    sum_b.add(rep_b[i]);
    const double d = rep_a[i] - rep_b[i];
    sq_diff.add(d * d);
  }
  const double mean_a = sum_a.sum / static_cast<double>(n);
  const double mean_b = sum_b.sum / static_cast<double>(n);

  KahanAccumulator cov, var_a, var_b;
  for (size_t i = 0; i < n; ++i) {
    const double da = rep_a[i] - mean_a;
    const double db = rep_b[i] - mean_b;
    cov.add(da * db);
    var_a.add(da * da);
    var_b.add(db * db);
  }

  PairedRepeatability out;
  const double denom = std::sqrt(var_a.sum * var_b.sum);
  out.pearson_r = denom > 0.0 ? (cov.sum / denom) : 1.0;
  out.iso_5725_2_sr = std::sqrt(sq_diff.sum / (2.0 * static_cast<double>(n)));
  return out;
}

static std::vector<std::string> split_tsv(const std::string& line) {
  std::vector<std::string> cols;
  std::stringstream ss(line);
  std::string item;
  while (std::getline(ss, item, '\t')) {
    if (!item.empty() && item.back() == '\r') item.pop_back();
    cols.push_back(item);
  }
  return cols;
}

static std::string json_escape(const std::string& s) {
  std::ostringstream oss;
  for (char c : s) {
    if (c == '"') oss << "\\\"";
    else if (c == '\\') oss << "\\\\";
    else if (c == '\n') oss << "\\n";
    else if (c == '\t') oss << "\\t";
    else oss << c;
  }
  return oss.str();
}

struct AfkEdgeRow {
  std::string substrate_uniprot;
  std::string substrate_gene;
  std::string site;
  std::string kinase_uniprot;
  std::string kinase_gene;
  double p_ks = 0.0;
  int rank = 0;
  double etd10 = 0.0;
  TrustTier tier = TrustTier::kLow;
};

struct ClusterArmMetrics {
  std::string cohort_id;
  std::string cluster_id;
  double g_ecto = 0.0;
  double arm_a_mtx_w1 = 0.0;
  double arm_b_as_afk_w1 = 0.0;
  double arm_a_d_ks = 0.0;
  double arm_b_d_ks = 0.0;
  double arm_a_abs_delta_cvar96 = 0.0;
  double arm_b_abs_delta_cvar96 = 0.0;
  double arm_b_paired_r = 0.0;
  double arm_b_iso_sr = 0.0;
  double arm_b_top4_j4 = 0.0;
  double bypass_dominance_ratio = 0.0;
};

static int run_self_test() {
  int passed = 0;
  auto require_true = [&passed](bool cond, const char* msg) {
    if (!cond) {
      std::cerr << "[FAIL] " << msg << "\n";
      std::exit(1);
    }
    ++passed;
  };

  // 1-2. FIPS 180-4 SHA-256 vectors ("abc" and empty string)
  require_true(
      Sha256::hash_string("abc") ==
          "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
      "SHA-256 NIST 'abc' vector");
  require_true(
      Sha256::hash_string("") ==
          "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
      "SHA-256 NIST empty vector");

  // 3. Canonical 14-target UniProt registry size & 7/7 split
  const auto& panel = canonical_14_panel();
  require_true(panel.size() == 14, "Canonical 14-target panel count");
  size_t as_cnt = 0, mtx_cnt = 0;
  for (const auto& t : panel) {
    if (t.pathway_arm == "AS_ERA_AXIS") ++as_cnt;
    if (t.pathway_arm == "MTX_FOLATE_ADENOSINE") ++mtx_cnt;
  }
  require_true(as_cnt == 7 && mtx_cnt == 7, "7 AS/ERA + 7 MTX panel balance");

  // 4-7. Tyrosine scope guard & ETD@10 abstention gate
  require_true(
      parse_trust_tier("Very High", "Y705", "JAK1") ==
          TrustTier::kOutOfScopeTyrosine,
      "STAT3 Y705 / JAK1 flagged OUT_OF_SCOPE_TYROSINE_V1");
  require_true(
      parse_trust_tier("Very High", "S727", "JAK1") ==
          TrustTier::kOutOfScopeTyrosine,
      "Tyrosine kinase JAK1 excluded even on Ser site");
  require_true(
      parse_trust_tier("Very Low", "S727", "HIPK2") ==
          TrustTier::kVeryLowAbstain,
      "Very Low tier triggers abstention");
  require_true(
      eval_afk_edge_weight(0.92, TrustTier::kVeryLowAbstain, 2.5, 2.5) == 0.0,
      "Abstained edge weight equals exact 0.0");

  // 8-10. Positive AFK edge weight & CD39 ectonucleotidase starvation gate
  const double w_hipk2 =
      eval_afk_edge_weight(0.88, TrustTier::kVeryHigh, 1.44, 2.25);
  require_true(std::fabs(w_hipk2 - (0.88 * 1.2 * 1.5)) < 1e-12,
               "Exact W_AFK(HIPK2, STAT3_S727) product");
  require_true(eval_ectonucleotidase_gate(0.0, 2.1) == 0.0,
               "CD39=0 starves ectonucleotidase gate to 0.0");
  require_true(std::fabs(eval_ectonucleotidase_gate(0.04, 1.0) - 0.2) < 1e-12,
               "Low CD39 attenuates ectonucleotidase gate");

  // 11-14. Exact Wasserstein-1 and Kolmogorov-Smirnov identities
  std::vector<double> u0 = {0.0, 1.0, 2.0, 3.0};
  std::vector<double> u1 = {1.0, 2.0, 3.0, 4.0};
  require_true(std::fabs(eval_wasserstein_1(u0, u1) - 1.0) < 1e-12,
               "Unit translation W1 == 1.0");
  require_true(eval_wasserstein_1(u0, u0) == 0.0, "Identical sample W1 == 0.0");
  require_true(std::fabs(eval_two_sample_ks(u0, u1) - 0.25) < 1e-12,
               "Unit 4-point shift D_KS == 0.25");
  require_true(eval_two_sample_ks(u0, u0) == 0.0, "Identical sample D_KS == 0.0");

  // 15-17. Exact CVaR_0.96 and Top-4% Jaccard J4
  std::vector<double> seq100(100);
  for (size_t i = 0; i < 100; ++i) seq100[i] = static_cast<double>(i + 1);
  // Top 4% of 1..100 is {97, 98, 99, 100}, mean = 98.5
  require_true(std::fabs(eval_cvar(seq100, 0.96) - 98.5) < 1e-10,
               "Exact CVaR_0.96 on 1..100 equals 98.5");
  require_true(std::fabs(eval_top4pct_jaccard(seq100, seq100) - 1.0) < 1e-12,
               "Identical top-4% Jaccard J4 == 1.0");
  std::vector<double> rev100(seq100.rbegin(), seq100.rend());
  require_true(eval_top4pct_jaccard(seq100, rev100) == 0.0,
               "Disjoint top-4% Jaccard J4 == 0.0");

  // 18-21. Paired MC32 Pearson r and ISO 5725-2 s_r repeatability
  std::vector<double> mc_a(32), mc_b(32);
  for (size_t i = 0; i < 32; ++i) {
    mc_a[i] = 0.05 * static_cast<double>(i);
    mc_b[i] = mc_a[i] + ((i % 2 == 0) ? 0.002 : -0.002);
  }
  const auto rep = eval_paired_pearson_and_iso5725_sr(mc_a, mc_b);
  // |a_i - b_i| = 0.002 => (a_i - b_i)^2 = 4e-6 => s_r = sqrt(32 * 4e-6 / 64) = sqrt(2e-6)
  require_true(std::fabs(rep.iso_5725_2_sr - std::sqrt(2.0e-6)) < 1e-12,
               "Exact ISO 5725-2 repeatability s_r");
  require_true(rep.pearson_r > 0.9999, "Paired MC32 Pearson r > 0.9999");
  require_true(rep.iso_5725_2_sr < kStage10BBaselineSr,
               "Repeatability s_r bounded below Stage 10B 0.002729 floor");

  // 22-24. Kahan compensated summation precision & dominance ratio check
  KahanAccumulator kahan;
  double naive = 1.0;
  kahan.add(1.0);
  for (int i = 0; i < 100000; ++i) {
    kahan.add(1e-16);
    naive += 1e-16;
  }
  require_true(kahan.sum > naive, "Kahan FP64 preserves sub-ULP increments");
  const double arm_a_null_w1 = 0.0021;
  const double arm_b_signal_w1 = 0.1480;
  const double dom =
      arm_b_signal_w1 / std::max(arm_a_null_w1, kStage10BBaselineSr);
  require_true(dom > 50.0, "Arm B / max(Arm A, s_r) dominance ratio check");
  require_true(trust_tier_name(TrustTier::kOutOfScopeTyrosine) ==
                   "OUT_OF_SCOPE_TYROSINE_V1",
               "Canonical tyrosine scope tag string");

  // 25-26. IV Golimumab (FDA BLA 125433) off-MTX trough projection & intrinsic MTX-PG 3.1w exponential decay
  const double proj_pop_pk = eval_projected_iv_golimumab_trough_off_mtx(1.50, false);
  const double proj_conserv = eval_projected_iv_golimumab_trough_off_mtx(1.50, true);
  require_true(proj_pop_pk > 1.37 && proj_conserv >= 1.125 &&
                   proj_conserv > kFdaIvGolimumabAsMeanTroughUgMl,
               "1.5 ug/mL IV golimumab trough stays above 0.74 ug/mL FDA AS mean off MTX");
  const double mtx_pg_wk3_1 = eval_intracellular_mtx_pg_remaining_fraction(3.1);
  require_true(std::fabs(mtx_pg_wk3_1 - 0.5) < 1e-12,
               "Direct MTX stop retains intrinsic 3.1-week exponential intracellular washout");

  std::cout << "[PASS] " << passed
            << "/26 deterministic C++17 invariants verified.\n";
  return 0;
}

static int run_batch_join(const std::string& afk_path,
                          const std::string& expr_path,
                          const std::string& mc32_path,
                          const std::string& out_json_path,
                          bool ca_statutory_meta) {
  const std::string afk_sha = Sha256::hash_file(afk_path);
  const std::string expr_sha = Sha256::hash_file(expr_path);
  const std::string mc32_sha = Sha256::hash_file(mc32_path);

  // 1. Load AFK edges:
  // substrate_uniprot \t substrate_gene \t site \t kinase_uniprot \t kinase_gene \t p_ks \t rank \t etd10 \t trust_tier
  std::vector<AfkEdgeRow> edges;
  {
    std::ifstream ifs(afk_path);
    if (!ifs) throw std::runtime_error("Cannot open --afk-tsv: " + afk_path);
    std::string line;
    bool first = true;
    while (std::getline(ifs, line)) {
      if (line.empty() || line[0] == '#') continue;
      auto cols = split_tsv(line);
      if (first && !cols.empty() && cols[0] == "substrate_uniprot") {
        first = false;
        continue;
      }
      first = false;
      if (cols.size() < 9) {
        throw std::runtime_error("Malformed --afk-tsv row (need 9 cols): " + line);
      }
      AfkEdgeRow r;
      r.substrate_uniprot = cols[0];
      r.substrate_gene = cols[1];
      r.site = cols[2];
      r.kinase_uniprot = cols[3];
      r.kinase_gene = cols[4];
      r.p_ks = std::stod(cols[5]);
      r.rank = std::stoi(cols[6]);
      r.etd10 = std::stod(cols[7]);
      r.tier = parse_trust_tier(cols[8], r.site, r.kinase_gene);
      edges.push_back(std::move(r));
    }
  }

  // 2. Load cluster expression:
  // cohort_id \t cluster_id \t gene_symbol \t mean_log1p_cp10k
  std::map<std::pair<std::string, std::string>, std::map<std::string, double>>
      cluster_expr;
  {
    std::ifstream ifs(expr_path);
    if (!ifs) throw std::runtime_error("Cannot open --expr-tsv: " + expr_path);
    std::string line;
    bool first = true;
    while (std::getline(ifs, line)) {
      if (line.empty() || line[0] == '#') continue;
      auto cols = split_tsv(line);
      if (first && !cols.empty() && cols[0] == "cohort_id") {
        first = false;
        continue;
      }
      first = false;
      if (cols.size() < 4) {
        throw std::runtime_error("Malformed --expr-tsv row (need 4 cols): " + line);
      }
      cluster_expr[{cols[0], cols[1]}][cols[2]] = std::stod(cols[3]);
    }
  }

  // 3. Load paired MC32 perturbation vectors:
  // cohort_id \t cluster_id \t baseline_csv \t armA_repA_csv \t armA_repB_csv \t armB_repA_csv \t armB_repB_csv
  auto parse_csv_doubles = [](const std::string& s) {
    std::vector<double> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
      if (!tok.empty()) out.push_back(std::stod(tok));
    }
    return out;
  };

  std::vector<ClusterArmMetrics> cluster_results;
  {
    std::ifstream ifs(mc32_path);
    if (!ifs) throw std::runtime_error("Cannot open --mc32-tsv: " + mc32_path);
    std::string line;
    bool first = true;
    while (std::getline(ifs, line)) {
      if (line.empty() || line[0] == '#') continue;
      auto cols = split_tsv(line);
      if (first && !cols.empty() && cols[0] == "cohort_id") {
        first = false;
        continue;
      }
      first = false;
      if (cols.size() < 7) {
        throw std::runtime_error("Malformed --mc32-tsv row (need 7 cols): " + line);
      }
      ClusterArmMetrics m;
      m.cohort_id = cols[0];
      m.cluster_id = cols[1];
      const auto base_v = parse_csv_doubles(cols[2]);
      const auto a_rep_a = parse_csv_doubles(cols[3]);
      const auto a_rep_b = parse_csv_doubles(cols[4]);
      const auto b_rep_a = parse_csv_doubles(cols[5]);
      const auto b_rep_b = parse_csv_doubles(cols[6]);

      const auto& expr_map = cluster_expr[{m.cohort_id, m.cluster_id}];
      auto get_e = [&expr_map](const std::string& g) {
        auto it = expr_map.find(g);
        return it == expr_map.end() ? 0.0 : it->second;
      };
      m.g_ecto = eval_ectonucleotidase_gate(get_e("ENTPD1"), get_e("NT5E"));
      m.arm_a_mtx_w1 = eval_wasserstein_1(base_v, a_rep_a);
      m.arm_b_as_afk_w1 = eval_wasserstein_1(base_v, b_rep_a);
      m.arm_a_d_ks = eval_two_sample_ks(base_v, a_rep_a);
      m.arm_b_d_ks = eval_two_sample_ks(base_v, b_rep_a);
      const double base_cvar = eval_cvar(base_v, kCvarAlpha);
      m.arm_a_abs_delta_cvar96 =
          std::fabs(base_cvar - eval_cvar(a_rep_a, kCvarAlpha));
      m.arm_b_abs_delta_cvar96 =
          std::fabs(base_cvar - eval_cvar(b_rep_a, kCvarAlpha));

      const auto rep_b_stats =
          eval_paired_pearson_and_iso5725_sr(b_rep_a, b_rep_b);
      m.arm_b_paired_r = rep_b_stats.pearson_r;
      m.arm_b_iso_sr = rep_b_stats.iso_5725_2_sr;
      m.arm_b_top4_j4 = eval_top4pct_jaccard(b_rep_a, b_rep_b);
      m.bypass_dominance_ratio =
          m.arm_b_as_afk_w1 / std::max(m.arm_a_mtx_w1, kStage10BBaselineSr);
      cluster_results.push_back(std::move(m));
    }
  }

  // 4. Emit deterministic Stage 10C JSON receipt
  std::ostringstream body;
  body << std::fixed << std::setprecision(6);
  body << "{\n";
  body << "  \"schema_version\": \"stage10c-afk-cellgemma-concordance-v1.0.6\",\n";
  body << "  \"license_code\": \"Apache-2.0\",\n";
  body << "  \"upstream_afk_data_license\": \"CC-BY-NC-4.0 (EMBL-EBI AlphaFold Database)\",\n";
  if (ca_statutory_meta) {
    body << "  \"voluntary_deployment_profile\": \"opt-in-above-threshold-ca-ab2013-sb942-iso22\",\n";
  }
  body << "  \"stage10b_reference_iso_5725_2_sr\": " << kStage10BBaselineSr << ",\n";
  body << "  \"input_sha256\": {\n";
  body << "    \"afk_tsv\": \"" << afk_sha << "\",\n";
  body << "    \"expr_tsv\": \"" << expr_sha << "\",\n";
  body << "    \"mc32_tsv\": \"" << mc32_sha << "\"\n";
  body << "  },\n";

  // Weighted AFK edges across clusters
  body << "  \"gated_afk_edges\": [\n";
  bool first_edge = true;
  for (const auto& kv : cluster_expr) {
    const std::string& cohort_id = kv.first.first;
    const std::string& cluster_id = kv.first.second;
    const auto& emap = kv.second;
    auto get_e = [&emap](const std::string& g) {
      auto it = emap.find(g);
      if (it != emap.end()) return it->second;
      if (g == "ADRBK1") { auto it2 = emap.find("GRK2"); if (it2 != emap.end()) return it2->second; }
      if (g == "GRK2")   { auto it2 = emap.find("ADRBK1"); if (it2 != emap.end()) return it2->second; }
      if (g == "MK2")    { auto it2 = emap.find("MAPKAPK2"); if (it2 != emap.end()) return it2->second; }
      return 0.0;
    };
    for (const auto& e : edges) {
      const double ek = get_e(e.kinase_gene);
      const double es = get_e(e.substrate_gene);
      const double w = eval_afk_edge_weight(e.p_ks, e.tier, ek, es);
      if (!first_edge) body << ",\n";
      first_edge = false;
      body << "    {\"cohort_id\": \"" << json_escape(cohort_id)
           << "\", \"cluster_id\": \"" << json_escape(cluster_id)
           << "\", \"substrate_uniprot\": \"" << json_escape(e.substrate_uniprot)
           << "\", \"substrate_gene\": \"" << json_escape(e.substrate_gene)
           << "\", \"site\": \"" << json_escape(e.site)
           << "\", \"kinase_uniprot\": \"" << json_escape(e.kinase_uniprot)
           << "\", \"kinase_gene\": \"" << json_escape(e.kinase_gene)
           << "\", \"p_ks\": " << e.p_ks
           << ", \"kinome_rank\": " << e.rank
           << ", \"etd10\": " << e.etd10
           << ", \"trust_tier\": \"" << trust_tier_name(e.tier)
           << "\", \"w_afk_gated\": " << w << "}";
    }
  }
  body << "\n  ],\n";

  body << "  \"cluster_concordance\": [\n";
  for (size_t i = 0; i < cluster_results.size(); ++i) {
    const auto& c = cluster_results[i];
    if (i > 0) body << ",\n";
    body << "    {\n"
         << "      \"cohort_id\": \"" << json_escape(c.cohort_id) << "\",\n"
         << "      \"cluster_id\": \"" << json_escape(c.cluster_id) << "\",\n"
         << "      \"ectonucleotidase_gate_cd39_cd73\": " << c.g_ecto << ",\n"
         << "      \"arm_a_mtx_w1\": " << c.arm_a_mtx_w1 << ",\n"
         << "      \"arm_b_as_afk_w1\": " << c.arm_b_as_afk_w1 << ",\n"
         << "      \"arm_a_d_ks\": " << c.arm_a_d_ks << ",\n"
         << "      \"arm_b_d_ks\": " << c.arm_b_d_ks << ",\n"
         << "      \"arm_a_abs_delta_cvar_96\": " << c.arm_a_abs_delta_cvar96 << ",\n"
         << "      \"arm_b_abs_delta_cvar_96\": " << c.arm_b_abs_delta_cvar96 << ",\n"
         << "      \"arm_b_paired_pearson_r\": " << c.arm_b_paired_r << ",\n"
         << "      \"arm_b_iso_5725_2_sr\": " << c.arm_b_iso_sr << ",\n"
         << "      \"arm_b_top4pct_jaccard_j4\": " << c.arm_b_top4_j4 << ",\n"
         << "      \"arm_b_over_arm_a_dominance_ratio\": " << c.bypass_dominance_ratio << "\n"
         << "    }";
  }
  body << "\n  ]\n";
  body << "}\n";

  const std::string payload = body.str();
  const std::string payload_sha = Sha256::hash_string(payload);

  std::ofstream ofs(out_json_path);
  if (!ofs) throw std::runtime_error("Cannot write --out-json: " + out_json_path);
  ofs << payload;
  ofs.close();

  std::cout << "[OK] Wrote Stage 10C receipt: " << out_json_path
            << " (sha256=" << payload_sha << ")\n";
  return 0;
}

}  // namespace bespoke_afk

int main(int argc, char** argv) {
  try {
    std::string afk_tsv, expr_tsv, mc32_tsv, out_json;
    bool self_test = false;
    bool dump_panel = false;
    bool ca_meta = false;
    if (const char* env_ca = std::getenv("BESPOKE_CA_STATUTORY_HEADERS")) {
      if (std::string(env_ca) == "1") ca_meta = true;
    }

    for (int i = 1; i < argc; ++i) {
      std::string arg = argv[i];
      if (arg == "--self-test") {
        self_test = true;
      } else if (arg == "--dump-14panel") {
        dump_panel = true;
      } else if (arg == "--ca-statutory-headers" || arg == "--ca-statutory-meta") {
        ca_meta = true;
      } else if (arg == "--afk-tsv" && i + 1 < argc) {
        afk_tsv = argv[++i];
      } else if (arg == "--expr-tsv" && i + 1 < argc) {
        expr_tsv = argv[++i];
      } else if (arg == "--mc32-tsv" && i + 1 < argc) {
        mc32_tsv = argv[++i];
      } else if (arg == "--out-json" && i + 1 < argc) {
        out_json = argv[++i];
      } else {
        std::cerr << "Unknown or incomplete flag: " << arg << "\n";
        return 2;
      }
    }

    if (self_test) return bespoke_afk::run_self_test();
    if (dump_panel) {
      std::cout << "uniprot_id\tgene_symbol\tpathway_arm\tkey_sites\n";
      for (const auto& t : bespoke_afk::canonical_14_panel()) {
        std::cout << t.uniprot_id << "\t" << t.gene_symbol << "\t"
                  << t.pathway_arm << "\t" << t.key_sites << "\n";
      }
      return 0;
    }

    if (afk_tsv.empty() || expr_tsv.empty() || mc32_tsv.empty() || out_json.empty()) {
      std::cerr << "Usage:\n"
                << "  afk_cellgemma_concordance --self-test\n"
                << "  afk_cellgemma_concordance --dump-14panel\n"
                << "  afk_cellgemma_concordance --afk-tsv <afk.tsv> --expr-tsv <expr.tsv> "
                << "--mc32-tsv <mc32.tsv> --out-json <receipt.json> [--ca-statutory-headers]\n";
      return 2;
    }
    return bespoke_afk::run_batch_join(afk_tsv, expr_tsv, mc32_tsv, out_json, ca_meta);
  } catch (const std::exception& ex) {
    std::cerr << "[ERROR] " << ex.what() << "\n";
    return 1;
  }
}
