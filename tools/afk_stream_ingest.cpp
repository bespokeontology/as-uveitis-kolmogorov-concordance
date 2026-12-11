// SPDX-License-Identifier: Apache-2.0
// bespoke ontology — Stage 10C Pure-C++17 AlphaFold Kinome (TSV & EBI API JSON), 10x & MC32 Ingestor
// Pure C++17 | Zero Python | Zero external dependencies | Zero network sockets | Full RELRO
//
// Emits exact schemas consumed by bin/afk_cellgemma_concordance:
//   --afk-tsv  (9 cols): substrate_uniprot \t substrate_gene \t site \t kinase_uniprot \t kinase_gene \t p_ks \t rank \t etd10 \t trust_tier
//   --expr-tsv (4 cols): cohort_id \t cluster_id \t gene_symbol \t mean_log1p_cp10k
//   --mc32-tsv (7 cols): cohort_id \t cluster_id \t baseline_csv \t armA_repA_csv \t armA_repB_csv \t armB_repA_csv \t armB_repB_csv
//
// Subcommands:
//   1. filter-afk      --input <afdb.tsv|-> --output <afk_14panel.tsv> [--keep-tyrosine-flags] [--manifest-json <m.json>]
//   2. ingest-ebi-json --inputs <P40763.json,P29274.json,...> --output <afk_14panel.tsv> [--keep-tyrosine-flags] [--manifest-json <m.json>]
//   3. extract-10x     --cohort <id> --mtx <matrix.mtx> --features <features.tsv> --barcodes <barcodes.tsv> --clusters <clusters.tsv> --output <cluster_expr.tsv> [--append]
//   4. pack-mc32       --input-jsonl <mc32.jsonl> --output <mc32_arms.tsv>
//   5. --self-test     (verifies all 14 pure-C++17 streaming, EBI API JSON, ADRBK1->GRK2, SHA-256 & 10x invariants)

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace bespoke_afk_ingest {

class Sha256 {
public:
  Sha256() { reset(); }

  void reset() {
    h_ = {0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU,
          0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U};
    buf_len_ = 0U;
    total_bits_ = 0ULL;
  }

  void update(const uint8_t* bytes, size_t n) {
    total_bits_ += static_cast<uint64_t>(n) * 8ULL;
    for (size_t i = 0U; i < n; ++i) {
      buf_[buf_len_++] = bytes[i];
      if (buf_len_ == 64U) {
        compress(buf_.data());
        buf_len_ = 0U;
      }
    }
  }

  void update_str(const std::string& s) {
    update(reinterpret_cast<const uint8_t*>(s.data()), s.size());
  }

  std::string finalize_hex() {
    buf_[buf_len_++] = 0x80U;
    if (buf_len_ > 56U) {
      while (buf_len_ < 64U) buf_[buf_len_++] = 0x00U;
      compress(buf_.data());
      buf_len_ = 0U;
    }
    while (buf_len_ < 56U) buf_[buf_len_++] = 0x00U;
    for (int i = 7; i >= 0; --i) {
      buf_[56U + static_cast<size_t>(7 - i)] =
          static_cast<uint8_t>((total_bits_ >> static_cast<unsigned>(i * 8)) & 0xffULL);
    }
    compress(buf_.data());
    buf_len_ = 0U;

    std::ostringstream oss;
    oss << std::hex << std::setfill('0');
    for (uint32_t w : h_) {
      oss << std::setw(8) << w;
    }
    return oss.str();
  }

private:
  static uint32_t rotr(uint32_t x, unsigned n) { return (x >> n) | (x << (32U - n)); }

  void compress(const uint8_t* blk) {
    static constexpr std::array<uint32_t, 64> kK = {
        0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
        0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
        0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
        0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U, 0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
        0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
        0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
        0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
        0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U};
    std::array<uint32_t, 64> w{};
    for (size_t i = 0U; i < 16U; ++i) {
      w[i] = (static_cast<uint32_t>(blk[i * 4U]) << 24U) |
             (static_cast<uint32_t>(blk[i * 4U + 1U]) << 16U) |
             (static_cast<uint32_t>(blk[i * 4U + 2U]) << 8U) |
             static_cast<uint32_t>(blk[i * 4U + 3U]);
    }
    for (size_t i = 16U; i < 64U; ++i) {
      const uint32_t s0 = rotr(w[i - 15U], 7U) ^ rotr(w[i - 15U], 18U) ^ (w[i - 15U] >> 3U);
      const uint32_t s1 = rotr(w[i - 2U], 17U) ^ rotr(w[i - 2U], 19U) ^ (w[i - 2U] >> 10U);
      w[i] = w[i - 16U] + s0 + w[i - 7U] + s1;
    }
    uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3];
    uint32_t e = h_[4], f = h_[5], g = h_[6], hh = h_[7];
    for (size_t i = 0U; i < 64U; ++i) {
      const uint32_t S1 = rotr(e, 6U) ^ rotr(e, 11U) ^ rotr(e, 25U);
      const uint32_t ch = (e & f) ^ ((~e) & g);
      const uint32_t t1 = hh + S1 + ch + kK[i] + w[i];
      const uint32_t S0 = rotr(a, 2U) ^ rotr(a, 13U) ^ rotr(a, 22U);
      const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
      const uint32_t t2 = S0 + maj;
      hh = g; g = f; f = e; e = d + t1;
      d = c; c = b; b = a; a = t1 + t2;
    }
    h_[0] += a; h_[1] += b; h_[2] += c; h_[3] += d;
    h_[4] += e; h_[5] += f; h_[6] += g; h_[7] += hh;
  }

  std::array<uint32_t, 8> h_{};
  std::array<uint8_t, 64> buf_{};
  size_t buf_len_{0U};
  uint64_t total_bits_{0ULL};
};

static std::string trim_ws(const std::string& s) {
  size_t b = 0U;
  while (b < s.size() && (s[b] == ' ' || s[b] == '\t' || s[b] == '\r' || s[b] == '\n')) ++b;
  size_t e = s.size();
  while (e > b && (s[e - 1U] == ' ' || s[e - 1U] == '\t' || s[e - 1U] == '\r' || s[e - 1U] == '\n')) --e;
  return s.substr(b, e - b);
}

static std::vector<std::string> split_delim(const std::string& line, char delim) {
  std::vector<std::string> cols;
  std::string cur;
  for (char ch : line) {
    if (ch == delim) {
      cols.push_back(trim_ws(cur));
      cur.clear();
    } else {
      cur.push_back(ch);
    }
  }
  cols.push_back(trim_ws(cur));
  return cols;
}

// Canonical HGNC normalization matching CellGemma-E4B kg_sentences.json & GSE178833 (ADRBK1 -> GRK2)
static std::string normalize_hgnc_symbol(const std::string& sym) {
  if (sym == "ADRBK1") return "GRK2";
  if (sym == "MK2") return "MAPKAPK2";
  if (sym == "IKKE") return "IKBKE";
  if (sym == "ACT1") return "TRAF3IP2";
  if (sym == "CD39") return "ENTPD1";
  if (sym == "CD73") return "NT5E";
  return sym;
}

// Exact 14 canonical AS/ERA + MTX targets (+ P23458 JAK1 tyrosine negative-control probe)
static const std::unordered_map<std::string, std::string>& canonical_panel_uniprots() {
  static const std::unordered_map<std::string, std::string> kMap = {
      {"P40763", "STAT3"},    {"Q9BZS1", "FOXP3"},   {"P51449", "RORC"},
      {"O43734", "TRAF3IP2"}, {"Q13546", "RIPK1"},   {"O43318", "MAP3K7"},
      {"Q676U5", "ATG16L1"},  {"P00374", "DHFR"},    {"P04818", "TYMS"},
      {"P31939", "ATIC"},     {"P49902", "ENTPD1"},  {"P21589", "NT5E"},
      {"P29274", "ADORA2A"},  {"P17612", "PRKACA"},  {"P23458", "JAK1"}};
  return kMap;
}

static bool is_tyrosine_kinase(const std::string& k_sym, const std::string& k_uni) {
  static const std::unordered_set<std::string> kTyr = {
      "JAK1", "JAK2", "JAK3", "TYK2", "SYK", "BTK", "LCK", "SRC", "FYN", "ZAP70",
      "P23458", "O60674", "P52333", "P29597", "P43405", "Q06187"};
  return kTyr.count(k_sym) > 0U || kTyr.count(k_uni) > 0U;
}

static std::string infer_tier_from_etd10(double etd10_val, const std::string& raw_tier) {
  if (!raw_tier.empty()) {
    std::string low = raw_tier;
    for (char& c : low) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (low.find("very") != std::string::npos && low.find("high") != std::string::npos) return "Very High";
    if (low.find("very") != std::string::npos && low.find("low") != std::string::npos) return "Very Low [Abstain]";
    if (low.find("abstain") != std::string::npos) return "Very Low [Abstain]";
    if (low.find("high") != std::string::npos) return "High";
    if (low.find("med") != std::string::npos) return "Medium";
    if (low.find("low") != std::string::npos) return "Low";
  }
  // Numeric ETD@10 fallback aligned with EMBL-EBI AlphaFold Kinome calibration
  // (e.g., 2.77..4.91 = Very High; <1.5 = Very Low [Abstain])
  if (etd10_val >= 2.5) return "Very High";
  if (etd10_val >= 2.0) return "High";
  if (etd10_val >= 1.6) return "Medium";
  if (etd10_val >= 1.35) return "Low";
  return "Very Low [Abstain]";
}

struct FilterStats {
  uint64_t total_rows{0ULL};
  uint64_t kept_ser_thr{0ULL};
  uint64_t flagged_tyrosine{0ULL};
  uint64_t abstained_very_low{0ULL};
  std::string output_sha256;
};

static int write_afk_9col_manifest(const std::string& payload,
                                   const std::string& out_path,
                                   const std::string& manifest_path,
                                   FilterStats& st) {
  Sha256 sha;
  sha.update_str(payload);
  st.output_sha256 = sha.finalize_hex();

  std::ofstream ofs(out_path, std::ios::binary | std::ios::trunc);
  if (!ofs.is_open()) {
    std::cerr << "[AFK-INGEST-ERR] unable to write output: " << out_path << "\n";
    return 1;
  }
  ofs << payload;
  ofs.close();

  if (!manifest_path.empty()) {
    std::ofstream mfs(manifest_path, std::ios::binary | std::ios::trunc);
    if (!mfs.is_open()) return 1;
    mfs << "{\n"
        << "  \"schema\": \"bespoke.stage10c.afk_14panel_manifest.v1_0_6\",\n"
        << "  \"license_attribution\": \"EMBL-EBI AlphaFold Kinome (CC BY-NC 4.0)\",\n"
        << "  \"total_rows_scanned\": " << st.total_rows << ",\n"
        << "  \"kept_ser_thr_rows\": " << st.kept_ser_thr << ",\n"
        << "  \"flagged_out_of_scope_tyrosine_rows\": " << st.flagged_tyrosine << ",\n"
        << "  \"abstained_very_low_rows\": " << st.abstained_very_low << ",\n"
        << "  \"output_sha256\": \"" << st.output_sha256 << "\"\n"
        << "}\n";
    mfs.close();
  }
  return 0;
}

static int run_filter_afk(std::istream& in,
                          const std::string& out_path,
                          bool keep_tyr_flags,
                          const std::string& manifest_path,
                          FilterStats* out_stats = nullptr) {
  std::string header;
  if (!std::getline(in, header)) {
    std::cerr << "[AFK-INGEST-ERR] empty input stream\n";
    return 1;
  }
  const char delim = (header.find('\t') != std::string::npos) ? '\t' : ',';
  const auto hcols = split_delim(header, delim);

  auto find_col = [&](std::initializer_list<const char*> names) -> int {
    for (size_t i = 0U; i < hcols.size(); ++i) {
      std::string low = hcols[i];
      for (char& c : low) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      for (const char* cand : names) {
        if (low == cand) return static_cast<int>(i);
      }
    }
    return -1;
  };

  const int c_s_uni = find_col({"substrate_uniprot", "substrate_accession", "substrate_id", "target_uniprot"});
  const int c_s_sym = find_col({"substrate_gene", "substrate_symbol", "substrate"});
  const int c_site  = find_col({"site", "phosphosite"});
  const int c_res   = find_col({"residue", "acceptor_residue", "aa"});
  const int c_pos   = find_col({"position", "site_position", "pos", "residue_number"});
  const int c_k_uni = find_col({"kinase_uniprot", "kinase_accession", "kinase_id"});
  const int c_k_sym = find_col({"kinase_gene", "kinase_symbol", "kinase"});
  const int c_score = find_col({"p_ks", "interaction_score", "score", "probability", "prediction_score"});
  const int c_rank  = find_col({"rank", "kinome_rank", "kinase_rank"});
  const int c_etd10 = find_col({"etd10", "etd_at_10", "etd_10"});
  const int c_tier  = find_col({"trust_tier", "etd10_tier", "confidence_tier", "confidence", "etd_tier"});

  if (c_s_uni < 0 || c_score < 0 || (c_site < 0 && (c_res < 0 || c_pos < 0))) {
    std::cerr << "[AFK-INGEST-ERR] missing required columns in header\n";
    return 1;
  }

  std::ostringstream out_buf;
  out_buf << "substrate_uniprot\tsubstrate_gene\tsite\tkinase_uniprot\tkinase_gene\tp_ks\trank\tetd10\ttrust_tier\n";

  FilterStats st{};
  const auto& panel = canonical_panel_uniprots();
  std::string line;
  while (std::getline(in, line)) {
    const std::string t = trim_ws(line);
    if (t.empty() || t[0] == '#') continue;
    ++st.total_rows;
    const auto cols = split_delim(t, delim);
    const int max_req = std::max({c_s_uni, c_score, c_site, c_res, c_pos});
    if (static_cast<int>(cols.size()) <= max_req) continue;

    const std::string s_uni = cols[static_cast<size_t>(c_s_uni)];
    auto it = panel.find(s_uni);
    if (it == panel.end()) continue;

    const std::string s_sym = normalize_hgnc_symbol(
        (c_s_sym >= 0 && static_cast<int>(cols.size()) > c_s_sym && !cols[static_cast<size_t>(c_s_sym)].empty())
            ? cols[static_cast<size_t>(c_s_sym)]
            : it->second);

    std::string site_str;
    if (c_site >= 0 && static_cast<int>(cols.size()) > c_site && !cols[static_cast<size_t>(c_site)].empty()) {
      site_str = cols[static_cast<size_t>(c_site)];
    } else {
      site_str = cols[static_cast<size_t>(c_res)] + cols[static_cast<size_t>(c_pos)];
    }

    const std::string k_uni =
        (c_k_uni >= 0 && static_cast<int>(cols.size()) > c_k_uni && !cols[static_cast<size_t>(c_k_uni)].empty())
            ? cols[static_cast<size_t>(c_k_uni)]
            : "NA";
    const std::string k_sym = normalize_hgnc_symbol(
        (c_k_sym >= 0 && static_cast<int>(cols.size()) > c_k_sym && !cols[static_cast<size_t>(c_k_sym)].empty())
            ? cols[static_cast<size_t>(c_k_sym)]
            : k_uni);

    const double p_ks = std::stod(cols[static_cast<size_t>(c_score)]);
    const int rank_v =
        (c_rank >= 0 && static_cast<int>(cols.size()) > c_rank && !cols[static_cast<size_t>(c_rank)].empty())
            ? std::stoi(cols[static_cast<size_t>(c_rank)])
            : 1;
    double etd10_v = 3.0;
    if (c_etd10 >= 0 && static_cast<int>(cols.size()) > c_etd10 && !cols[static_cast<size_t>(c_etd10)].empty()) {
      etd10_v = std::stod(cols[static_cast<size_t>(c_etd10)]);
    }
    const std::string raw_tier =
        (c_tier >= 0 && static_cast<int>(cols.size()) > c_tier) ? cols[static_cast<size_t>(c_tier)] : "";

    const bool is_tyr = (!site_str.empty() && (site_str[0] == 'Y' || site_str[0] == 'y')) ||
                        is_tyrosine_kinase(k_sym, k_uni);
    if (is_tyr) {
      ++st.flagged_tyrosine;
      if (!keep_tyr_flags) continue;
      out_buf << s_uni << "\t" << s_sym << "\t" << site_str << "\t"
              << k_uni << "\t" << k_sym << "\t" << std::fixed << std::setprecision(6) << p_ks << "\t"
              << rank_v << "\t" << std::setprecision(4) << etd10_v << "\tOUT_OF_SCOPE_TYROSINE_V1\n";
      continue;
    }

    const std::string tier_str = infer_tier_from_etd10(etd10_v, raw_tier);
    if (tier_str.find("Very Low") != std::string::npos) {
      ++st.abstained_very_low;
    }
    ++st.kept_ser_thr;
    out_buf << s_uni << "\t" << s_sym << "\t" << site_str << "\t"
            << k_uni << "\t" << k_sym << "\t" << std::fixed << std::setprecision(6) << p_ks << "\t"
            << rank_v << "\t" << std::setprecision(4) << etd10_v << "\t" << tier_str << "\n";
  }

  const int rc = write_afk_9col_manifest(out_buf.str(), out_path, manifest_path, st);
  if (out_stats != nullptr) *out_stats = st;
  return rc;
}

// Minimal recursive-descent JSON value tree for EMBL-EBI /api/kinase-annotations/{substrate_accession}
struct JVal {
  enum Kind { kNull, kBool, kNum, kStr, kArr, kObj } kind{kNull};
  double num{0.0};
  bool b{false};
  std::string str;
  std::vector<JVal> arr;
  std::map<std::string, JVal> obj;

  const JVal* get(std::initializer_list<const char*> keys) const {
    if (kind != kObj) return nullptr;
    for (const char* k : keys) {
      auto it = obj.find(k);
      if (it != obj.end()) return &it->second;
    }
    return nullptr;
  }

  std::string get_str(std::initializer_list<const char*> keys, const std::string& def = "") const {
    const JVal* v = get(keys);
    if (v == nullptr) return def;
    if (v->kind == kStr) return v->str;
    if (v->kind == kNum) {
      std::ostringstream oss;
      oss << v->num;
      return oss.str();
    }
    return def;
  }

  double get_num(std::initializer_list<const char*> keys, double def = 0.0) const {
    const JVal* v = get(keys);
    if (v == nullptr) return def;
    if (v->kind == kNum) return v->num;
    if (v->kind == kStr && !v->str.empty()) return std::stod(v->str);
    return def;
  }
};

class JParser {
public:
  explicit JParser(const std::string& s) : s_(s), i_(0U) {}

  JVal parse() {
    skip_ws();
    return parse_val();
  }

private:
  void skip_ws() {
    while (i_ < s_.size() && (s_[i_] == ' ' || s_[i_] == '\t' || s_[i_] == '\r' || s_[i_] == '\n')) ++i_;
  }

  std::string parse_raw_str() {
    if (i_ >= s_.size() || s_[i_] != '"') throw std::runtime_error("Expected JSON quote");
    ++i_;
    std::string out;
    while (i_ < s_.size()) {
      char c = s_[i_++];
      if (c == '"') return out;
      if (c == '\\' && i_ < s_.size()) {
        char e = s_[i_++];
        if (e == 'n') out.push_back('\n');
        else if (e == 't') out.push_back('\t');
        else if (e == 'r') out.push_back('\r');
        else out.push_back(e);
      } else {
        out.push_back(c);
      }
    }
    throw std::runtime_error("Unterminated JSON string");
  }

  JVal parse_val() {
    skip_ws();
    if (i_ >= s_.size()) return JVal{};
    const char c = s_[i_];
    if (c == '"') {
      JVal v; v.kind = JVal::kStr; v.str = parse_raw_str(); return v;
    }
    if (c == '{') {
      ++i_;
      JVal v; v.kind = JVal::kObj;
      skip_ws();
      if (i_ < s_.size() && s_[i_] == '}') { ++i_; return v; }
      while (i_ < s_.size()) {
        skip_ws();
        std::string k = parse_raw_str();
        skip_ws();
        if (i_ < s_.size() && s_[i_] == ':') ++i_;
        v.obj[k] = parse_val();
        skip_ws();
        if (i_ < s_.size() && s_[i_] == ',') { ++i_; continue; }
        if (i_ < s_.size() && s_[i_] == '}') { ++i_; break; }
        break;
      }
      return v;
    }
    if (c == '[') {
      ++i_;
      JVal v; v.kind = JVal::kArr;
      skip_ws();
      if (i_ < s_.size() && s_[i_] == ']') { ++i_; return v; }
      while (i_ < s_.size()) {
        v.arr.push_back(parse_val());
        skip_ws();
        if (i_ < s_.size() && s_[i_] == ',') { ++i_; continue; }
        if (i_ < s_.size() && s_[i_] == ']') { ++i_; break; }
        break;
      }
      return v;
    }
    if (s_.compare(i_, 4U, "true") == 0) { i_ += 4U; JVal v; v.kind = JVal::kBool; v.b = true; return v; }
    if (s_.compare(i_, 5U, "false") == 0) { i_ += 5U; JVal v; v.kind = JVal::kBool; v.b = false; return v; }
    if (s_.compare(i_, 4U, "null") == 0) { i_ += 4U; return JVal{}; }
    size_t start = i_;
    while (i_ < s_.size() && (std::isdigit(static_cast<unsigned char>(s_[i_])) ||
                              s_[i_] == '-' || s_[i_] == '+' || s_[i_] == '.' || s_[i_] == 'e' || s_[i_] == 'E')) {
      ++i_;
    }
    JVal v; v.kind = JVal::kNum;
    v.num = std::stod(s_.substr(start, i_ - start));
    return v;
  }

  const std::string& s_;
  size_t i_;
};

// Recursively extracts site->kinase annotations from EMBL-EBI /api/kinase-annotations/{substrate_accession} JSON
static int run_ingest_ebi_json(const std::vector<std::string>& json_files,
                               const std::string& out_path,
                               bool keep_tyr_flags,
                               const std::string& manifest_path,
                               FilterStats* out_stats = nullptr) {
  std::ostringstream out_buf;
  out_buf << "substrate_uniprot\tsubstrate_gene\tsite\tkinase_uniprot\tkinase_gene\tp_ks\trank\tetd10\ttrust_tier\n";

  FilterStats st{};
  const auto& panel = canonical_panel_uniprots();

  for (const auto& jf : json_files) {
    std::ifstream ifs(jf);
    if (!ifs.is_open()) {
      std::cerr << "[AFK-INGEST-ERR] cannot open EBI JSON file: " << jf << "\n";
      return 1;
    }
    const std::string raw((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    const JVal root = JParser(raw).parse();

    // Infer substrate accession from root fields or filename stem (e.g., P40763.json)
    std::string sub_uni = root.get_str({"substrate_accession", "substrate_uniprot", "uniprot_accession", "accession"});
    if (sub_uni.empty()) {
      size_t slash = jf.find_last_of('/');
      std::string base = (slash == std::string::npos) ? jf : jf.substr(slash + 1U);
      size_t dot = base.find('.');
      sub_uni = (dot == std::string::npos) ? base : base.substr(0U, dot);
    }
    auto pit = panel.find(sub_uni);
    const std::string sub_gene_default = (pit != panel.end()) ? pit->second : sub_uni;
    const std::string sub_gene = normalize_hgnc_symbol(
        root.get_str({"substrate_gene", "substrate_symbol", "gene_name", "gene"}, sub_gene_default));

    // Collect site objects whether top-level array or nested under "sites" / "annotations" / "phosphosites" / "results"
    std::vector<const JVal*> site_nodes;
    if (root.kind == JVal::kArr) {
      for (const auto& el : root.arr) site_nodes.push_back(&el);
    } else if (root.kind == JVal::kObj) {
      const JVal* arr_p = root.get({"sites", "annotations", "kinase_annotations", "phosphosites", "results", "items"});
      if (arr_p != nullptr && arr_p->kind == JVal::kArr) {
        for (const auto& el : arr_p->arr) site_nodes.push_back(&el);
      }
    }

    for (const JVal* sn : site_nodes) {
      if (sn->kind != JVal::kObj) continue;
      const std::string node_sub_uni = sn->get_str({"substrate_accession", "substrate_uniprot"}, sub_uni);
      auto npit = panel.find(node_sub_uni);
      const std::string node_sub_gene = normalize_hgnc_symbol(
          sn->get_str({"substrate_gene", "substrate_symbol"},
                      (npit != panel.end()) ? npit->second : sub_gene));
      std::string site_str = sn->get_str({"site", "phosphosite", "residue_site"});
      if (site_str.empty()) {
        const std::string res = sn->get_str({"unp_residue_name", "residue", "acceptor_residue", "aa"});
        const std::string pos = sn->get_str({"unp_residue_number", "position", "residue_number", "site_position", "pos"});
        if (!res.empty() && !pos.empty()) site_str = res + pos;
      }
      const double site_etd10 = sn->get_num({"site_prediction_confidence", "etd10", "etd_at_10", "etd_10"}, 3.0);
      const std::string site_tier_raw = sn->get_str({"confidence_classification", "trust_tier", "etd10_tier", "confidence_tier", "confidence"});

      // Either nested kinases[] inside site object OR flat site+kinase record
      const JVal* kin_arr = sn->get({"kinases", "predictions", "top_kinases", "candidates"});
      std::vector<const JVal*> kin_nodes;
      if (kin_arr != nullptr && kin_arr->kind == JVal::kArr) {
        for (const auto& kn : kin_arr->arr) kin_nodes.push_back(&kn);
      } else {
        kin_nodes.push_back(sn);
      }

      int auto_rank = 0;
      for (const JVal* kn : kin_nodes) {
        if (kn->kind != JVal::kObj) continue;
        ++auto_rank;
        ++st.total_rows;

        const std::string k_uni = kn->get_str({"kinase_uniprot", "kinase_accession", "uniprot_id", "accession"}, "NA");
        const std::string k_sym = normalize_hgnc_symbol(
            kn->get_str({"kinase_name", "kinase_gene", "kinase_symbol", "gene_name", "kinase", "name"}, k_uni));
        const double p_ks = kn->get_num({"p_ks", "interaction_score", "score", "probability", "prediction_score"}, 0.0);
        const int rank_v = static_cast<int>(kn->get_num({"rank", "kinome_rank"}, static_cast<double>(auto_rank)));
        const double etd10_v = kn->get_num({"site_prediction_confidence", "etd10", "etd_at_10", "etd_10"}, site_etd10);
        const std::string raw_tier = kn->get_str({"confidence_classification", "trust_tier", "etd10_tier", "confidence_tier", "confidence"}, site_tier_raw);

        const bool is_tyr = (!site_str.empty() && (site_str[0] == 'Y' || site_str[0] == 'y')) ||
                            is_tyrosine_kinase(k_sym, k_uni);
        if (is_tyr) {
          ++st.flagged_tyrosine;
          if (!keep_tyr_flags) continue;
          out_buf << node_sub_uni << "\t" << node_sub_gene << "\t" << site_str << "\t"
                  << k_uni << "\t" << k_sym << "\t" << std::fixed << std::setprecision(6) << p_ks << "\t"
                  << rank_v << "\t" << std::setprecision(4) << etd10_v << "\tOUT_OF_SCOPE_TYROSINE_V1\n";
          continue;
        }

        const std::string tier_str = infer_tier_from_etd10(etd10_v, raw_tier);
        if (tier_str.find("Very Low") != std::string::npos) {
          ++st.abstained_very_low;
        }
        ++st.kept_ser_thr;
        out_buf << node_sub_uni << "\t" << node_sub_gene << "\t" << site_str << "\t"
                << k_uni << "\t" << k_sym << "\t" << std::fixed << std::setprecision(6) << p_ks << "\t"
                << rank_v << "\t" << std::setprecision(4) << etd10_v << "\t" << tier_str << "\n";
      }
    }
  }

  const int rc = write_afk_9col_manifest(out_buf.str(), out_path, manifest_path, st);
  if (out_stats != nullptr) *out_stats = st;
  return rc;
}

static int run_extract_10x(const std::string& cohort_id,
                           const std::string& mtx_path,
                           const std::string& feat_path,
                           const std::string& bc_path,
                           const std::string& clust_path,
                           const std::string& out_path,
                           bool append_mode,
                           const std::string& genes_csv = "") {
  std::ifstream f_feat(feat_path);
  std::ifstream f_bc(bc_path);
  std::ifstream f_cl(clust_path);
  std::ifstream f_mtx(mtx_path);
  if (!f_feat.is_open() || !f_bc.is_open() || !f_cl.is_open() || !f_mtx.is_open()) {
    std::cerr << "[AFK-INGEST-ERR] unable to open 10x MatrixMarket input files\n";
    return 1;
  }

  std::unordered_set<std::string> filter_genes;
  if (!genes_csv.empty()) {
    for (const auto& g : split_delim(genes_csv, ',')) {
      if (!g.empty()) filter_genes.insert(normalize_hgnc_symbol(g));
    }
  }

  std::vector<std::string> gene_symbols;
  std::vector<bool> is_rna_feature;
  std::string line;
  while (std::getline(f_feat, line)) {
    const std::string t = trim_ws(line);
    if (t.empty()) continue;
    const auto cols = split_delim(t, '\t');
    gene_symbols.push_back(normalize_hgnc_symbol(cols.size() >= 2U ? cols[1] : cols[0]));
    const bool rna = (cols.size() < 3U) || (cols[2].find("Antibody") == std::string::npos);
    is_rna_feature.push_back(rna);
  }

  std::vector<std::string> barcodes;
  while (std::getline(f_bc, line)) {
    const std::string t = trim_ws(line);
    if (!t.empty()) barcodes.push_back(split_delim(t, '\t')[0]);
  }

  std::unordered_map<std::string, std::string> bc_to_cluster;
  while (std::getline(f_cl, line)) {
    const std::string t = trim_ws(line);
    if (t.empty() || t[0] == '#') continue;
    const auto cols = split_delim(t, '\t');
    if (cols.size() >= 2U && cols[0] != "barcode") {
      bc_to_cluster[cols[0]] = cols[1];
    }
  }

  size_t n_genes = 0U, n_cells = 0U, nnz = 0U;
  while (std::getline(f_mtx, line)) {
    const std::string t = trim_ws(line);
    if (t.empty() || t[0] == '%') continue;
    std::istringstream iss(t);
    iss >> n_genes >> n_cells >> nnz;
    break;
  }
  if (n_genes == 0U || n_cells == 0U || n_genes > gene_symbols.size() || n_cells > barcodes.size()) {
    std::cerr << "[AFK-INGEST-ERR] invalid MatrixMarket dimensions\n";
    return 1;
  }

  std::vector<bool> keep_gene(n_genes, filter_genes.empty());
  if (!filter_genes.empty()) {
    for (size_t gi = 0U; gi < n_genes; ++gi) {
      if (is_rna_feature[gi] && filter_genes.count(gene_symbols[gi]) > 0U) keep_gene[gi] = true;
    }
  }

  struct Entry {
    size_t gene_idx;
    size_t cell_idx;
    double count;
  };
  std::vector<Entry> entries;
  if (filter_genes.empty()) entries.reserve(nnz);
  std::vector<double> cell_totals(n_cells, 0.0);

  while (std::getline(f_mtx, line)) {
    const std::string t = trim_ws(line);
    if (t.empty() || t[0] == '%') continue;
    std::istringstream iss(t);
    size_t g1 = 0U, c1 = 0U;
    double val = 0.0;
    if (!(iss >> g1 >> c1 >> val)) continue;
    if (g1 == 0U || c1 == 0U || g1 > n_genes || c1 > n_cells) continue;
    if (is_rna_feature[g1 - 1U]) cell_totals[c1 - 1U] += val;
    if (keep_gene[g1 - 1U]) {
      entries.push_back({g1 - 1U, c1 - 1U, val});
    }
  }

  std::map<std::string, size_t> cluster_cell_counts;
  for (size_t c = 0U; c < n_cells; ++c) {
    auto it = bc_to_cluster.find(barcodes[c]);
    if (it != bc_to_cluster.end() && cell_totals[c] > 0.0) {
      cluster_cell_counts[it->second] += 1U;
    }
  }

  std::map<std::pair<std::string, std::string>, double> cluster_gene_sum;
  for (const auto& e : entries) {
    auto it = bc_to_cluster.find(barcodes[e.cell_idx]);
    if (it == bc_to_cluster.end() || cell_totals[e.cell_idx] <= 0.0) continue;
    const double cp10k = (e.count / cell_totals[e.cell_idx]) * 10000.0;
    const double l1p = std::log1p(cp10k);
    cluster_gene_sum[{it->second, gene_symbols[e.gene_idx]}] += l1p;
  }

  std::set<std::string> out_genes;
  if (!filter_genes.empty()) {
    out_genes.insert(filter_genes.begin(), filter_genes.end());
  } else {
    out_genes.insert(gene_symbols.begin(),
                     gene_symbols.begin() + static_cast<std::ptrdiff_t>(n_genes));
  }

  const std::string coh = cohort_id.empty() ? "GSE178833" : cohort_id;
  std::ofstream ofs(out_path, std::ios::binary | (append_mode ? std::ios::app : std::ios::trunc));
  if (!ofs.is_open()) return 1;
  if (!append_mode) {
    ofs << "cohort_id\tcluster_id\tgene_symbol\tmean_log1p_cp10k\n";
  }
  ofs << std::fixed << std::setprecision(6);
  for (const auto& kv : cluster_cell_counts) {
    const std::string& cid = kv.first;
    const size_t nc = kv.second;
    for (const auto& g : out_genes) {
      const double s = cluster_gene_sum[{cid, g}];
      ofs << coh << "\t" << cid << "\t" << g << "\t"
          << (nc > 0U ? (s / static_cast<double>(nc)) : 0.0) << "\n";
    }
  }
  ofs.close();
  return 0;
}

static std::string join_csv(const JVal* arr_node) {
  if (arr_node == nullptr || arr_node->kind != JVal::kArr) return "";
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(8);
  for (size_t i = 0U; i < arr_node->arr.size(); ++i) {
    if (i > 0U) oss << ",";
    oss << arr_node->arr[i].num;
  }
  return oss.str();
}

static int run_pack_mc32(const std::string& jsonl_path, const std::string& out_path) {
  std::ifstream ifs(jsonl_path);
  if (!ifs.is_open()) {
    std::cerr << "[AFK-INGEST-ERR] unable to open MC32 JSONL: " << jsonl_path << "\n";
    return 1;
  }
  std::ofstream ofs(out_path, std::ios::binary | std::ios::trunc);
  if (!ofs.is_open()) return 1;
  ofs << "cohort_id\tcluster_id\tbaseline_csv\tarmA_repA_csv\tarmA_repB_csv\tarmB_repA_csv\tarmB_repB_csv\n";

  std::string line;
  while (std::getline(ifs, line)) {
    const std::string t = trim_ws(line);
    if (t.empty()) continue;
    const JVal row = JParser(t).parse();
    const std::string cohort = row.get_str({"cohort_id", "cohort"}, "GSE178833");
    const std::string cluster = row.get_str({"cluster_id", "cluster"}, "HLA_B27_Treg");
    const std::string base_csv = join_csv(row.get({"baseline", "baseline_scores"}));
    const std::string a_ra = join_csv(row.get({"armA_repA", "mtx_repA"}));
    const std::string a_rb = join_csv(row.get({"armA_repB", "mtx_repB"}));
    const std::string b_ra = join_csv(row.get({"armB_repA", "afk_repA"}));
    const std::string b_rb = join_csv(row.get({"armB_repB", "afk_repB"}));
    if (base_csv.empty() || a_ra.empty() || b_ra.empty()) continue;
    ofs << cohort << "\t" << cluster << "\t" << base_csv << "\t"
        << a_ra << "\t" << (a_rb.empty() ? a_ra : a_rb) << "\t"
        << b_ra << "\t" << (b_rb.empty() ? b_ra : b_rb) << "\n";
  }
  ofs.close();
  return 0;
}

static int run_self_test() {
  int passed = 0;
  auto check = [&](const char* name, bool ok) {
    if (ok) {
      ++passed;
      std::cout << "  [PASS] " << name << "\n";
    } else {
      std::cerr << "  [FAIL] " << name << "\n";
    }
  };

  std::cout << "=== Stage 10C Pure-C++17 Stream & EBI JSON Ingestor Self-Test (14 Invariants) ===\n";

  // 1-2. NIST FIPS 180-4 SHA-256 KATs
  {
    Sha256 s0;
    check(" 1/14 SHA-256 empty string NIST KAT",
          s0.finalize_hex() == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    Sha256 s1;
    s1.update_str("abc");
    check(" 2/14 SHA-256 'abc' NIST KAT",
          s1.finalize_hex() == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  }

  // 3-7. Filter-AFK exact 9-col output + ADRBK1->GRK2 normalization + TYMS P04818 + JAK1 guard
  {
    const std::string sample_tsv =
        "substrate_uniprot\tsubstrate_gene\tresidue\tposition\tkinase_uniprot\tkinase_gene\tinteraction_score\trank\tetd10\ttrust_tier\n"
        "P40763\tSTAT3\tS\t727\tP28482\tMAPK1\t0.914\t1\t3.28\tVery High\n"
        "P29274\tADORA2A\tS\t335\tP25098\tADRBK1\t0.942\t1\t4.91\tVery High\n"
        "P04818\tTYMS\tS\t124\tP17612\tPRKACA\t0.710\t3\t2.40\tHigh\n"
        "P40763\tSTAT3\tY\t705\tP23458\tJAK1\t0.950\t1\t3.90\tVery High\n"
        "Q13546\tRIPK1\tS\t166\tQ13546\tRIPK1\t0.410\t9\t1.22\tVery Low\n";
    std::istringstream iss(sample_tsv);
    FilterStats st{};
    const int rc = run_filter_afk(iss, "/tmp/afk_9col_test.tsv", true, "/tmp/afk_9col_man.json", &st);
    std::ifstream ifs("/tmp/afk_9col_test.tsv");
    const std::string out_txt((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    check(" 3/14 filter-afk emits exact 9-col header consumed by afk_cellgemma_concordance",
          rc == 0 && out_txt.find("substrate_uniprot\tsubstrate_gene\tsite\tkinase_uniprot\tkinase_gene\tp_ks\trank\tetd10\ttrust_tier\n") == 0U);
    check(" 4/14 filter-afk normalizes ADRBK1 -> GRK2 on ADORA2A S335 (ETD@10=4.91)",
          out_txt.find("P29274\tADORA2A\tS335\tP25098\tGRK2\t") != std::string::npos);
    check(" 5/14 filter-afk retains TYMS (P04818) & flags JAK1 Y705 OUT_OF_SCOPE_TYROSINE_V1",
          st.kept_ser_thr == 4ULL && st.flagged_tyrosine == 1ULL);
    check(" 6/14 filter-afk marks RIPK1 S166 (ETD@10=1.22) as Very Low [Abstain]",
          st.abstained_very_low == 1ULL);
    check(" 7/14 filter-afk emits 64-hex SHA-256 receipt",
          st.output_sha256.size() == 64U);
    std::remove("/tmp/afk_9col_test.tsv");
    std::remove("/tmp/afk_9col_man.json");
  }

  // 8-10. Direct EMBL-EBI /api/kinase-annotations/{substrate_accession} JSON ingestion
  {
    {
      std::ofstream jf("/tmp/P29274.json");
      jf << "{\n"
         << "  \"substrate_accession\": \"P29274\",\n"
         << "  \"substrate_gene\": \"ADORA2A\",\n"
         << "  \"sites\": [\n"
         << "    {\"site\": \"S335\", \"etd10\": 4.91, \"confidence\": \"Very High\",\n"
         << "     \"kinases\": [{\"kinase_accession\": \"P25098\", \"kinase_gene\": \"ADRBK1\", \"score\": 0.945, \"rank\": 1}]}\n"
         << "  ]\n"
         << "}\n";
    }
    FilterStats jst{};
    const int jrc = run_ingest_ebi_json({"/tmp/P29274.json"}, "/tmp/ebi_json_out.tsv", true, "", &jst);
    std::ifstream ifs("/tmp/ebi_json_out.tsv");
    const std::string jtxt((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    check(" 8/14 ingest-ebi-json parses cached EMBL-EBI API JSON directly in C++17", jrc == 0 && jst.kept_ser_thr == 1ULL);
    check(" 9/14 ingest-ebi-json maps ADRBK1 -> GRK2 and ETD@10=4.91 -> Very High",
          jtxt.find("P29274\tADORA2A\tS335\tP25098\tGRK2\t0.945000\t1\t4.9100\tVery High") != std::string::npos);
    std::remove("/tmp/P29274.json");
    std::remove("/tmp/ebi_json_out.tsv");
  }

  // 10-12. 10x MatrixMarket 4-col cohort_id \t cluster_id \t gene_symbol \t mean_log1p_cp10k
  {
    {
      std::ofstream f("/tmp/t_feat.tsv");
      f << "ENSG0001\tENTPD1\nENSG0002\tADRBK1\n";
    }
    {
      std::ofstream f("/tmp/t_bc.tsv");
      f << "CELL_A\nCELL_B\n";
    }
    {
      std::ofstream f("/tmp/t_cl.tsv");
      f << "barcode\tcluster_id\nCELL_A\tHLA_B27_Treg\nCELL_B\tHLA_B27_Treg\n";
    }
    {
      std::ofstream f("/tmp/t_mat.mtx");
      f << "%%MatrixMarket matrix coordinate integer general\n2 2 3\n1 1 1\n2 1 9\n2 2 10\n";
    }
    const int rc = run_extract_10x("GSE178833", "/tmp/t_mat.mtx", "/tmp/t_feat.tsv",
                                   "/tmp/t_bc.tsv", "/tmp/t_cl.tsv", "/tmp/t_expr4.tsv", false);
    std::ifstream ifs("/tmp/t_expr4.tsv");
    const std::string all((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    check("10/14 extract-10x emits exact 4-col cohort_id header",
          rc == 0 && all.find("cohort_id\tcluster_id\tgene_symbol\tmean_log1p_cp10k\n") == 0U);
    check("11/14 extract-10x normalizes ADRBK1 -> GRK2 and evaluates exact log1p(1000)/2",
          all.find("GSE178833\tHLA_B27_Treg\tGRK2\t") != std::string::npos &&
          (all.find("3.454377") != std::string::npos || all.find("3.454378") != std::string::npos));
    check("12/14 extract-10x preserves ENTPD1 cluster profile",
          all.find("GSE178833\tHLA_B27_Treg\tENTPD1\t") != std::string::npos);
    std::remove("/tmp/t_feat.tsv");
    std::remove("/tmp/t_bc.tsv");
    std::remove("/tmp/t_cl.tsv");
    std::remove("/tmp/t_mat.mtx");
    std::remove("/tmp/t_expr4.tsv");
  }

  // 13-14. pack-mc32 exact 7-col cohort_id \t cluster_id \t baseline_csv \t armA_repA_csv ...
  {
    {
      std::ofstream f("/tmp/t_mc32.jsonl");
      f << "{\"cohort_id\":\"GSE178833\",\"cluster_id\":\"HLA_B27_Treg\","
        << "\"baseline\":[0.81,0.82,0.83],\"armA_repA\":[0.80,0.81,0.82],\"armA_repB\":[0.80,0.81,0.82],"
        << "\"armB_repA\":[0.31,0.32,0.33],\"armB_repB\":[0.31,0.32,0.33]}\n";
    }
    const int rc = run_pack_mc32("/tmp/t_mc32.jsonl", "/tmp/t_mc32_7col.tsv");
    std::ifstream ifs("/tmp/t_mc32_7col.tsv");
    const std::string all((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    check("13/14 pack-mc32 emits exact 7-col header consumed by afk_cellgemma_concordance",
          rc == 0 && all.find("cohort_id\tcluster_id\tbaseline_csv\tarmA_repA_csv\tarmA_repB_csv\tarmB_repA_csv\tarmB_repB_csv\n") == 0U);
    check("14/14 pack-mc32 serializes paired MC32 comma-delimited vectors cleanly",
          all.find("GSE178833\tHLA_B27_Treg\t0.81000000,0.82000000,0.83000000\t") != std::string::npos);
    std::remove("/tmp/t_mc32.jsonl");
    std::remove("/tmp/t_mc32_7col.tsv");
  }

  std::cout << "[AFK-INGEST-SELFTEST] " << passed << "/14 invariants PASSED\n";
  return (passed == 14) ? 0 : 1;
}

}  // namespace bespoke_afk_ingest

int main(int argc, char** argv) {
  if (argc >= 2 && std::string(argv[1]) == "--self-test") {
    return bespoke_afk_ingest::run_self_test();
  }
  if (argc < 2) {
    std::cerr << "Usage: afk_stream_ingest <--self-test | filter-afk | ingest-ebi-json | extract-10x | pack-mc32> [options]\n";
    return 1;
  }
  const std::string cmd = argv[1];
  auto get_arg = [&](const std::string& flag) -> std::string {
    for (int i = 2; i + 1 < argc; ++i) {
      if (std::string(argv[i]) == flag) return argv[i + 1];
    }
    return "";
  };
  auto has_flag = [&](const std::string& flag) -> bool {
    for (int i = 2; i < argc; ++i) {
      if (std::string(argv[i]) == flag) return true;
    }
    return false;
  };

  if (cmd == "filter-afk") {
    const std::string in_p = get_arg("--input");
    const std::string out_p = get_arg("--output");
    const std::string man_p = get_arg("--manifest-json");
    const bool keep_tyr = has_flag("--keep-tyrosine-flags");
    if (in_p.empty() || out_p.empty()) return 1;
    if (in_p == "-") {
      return bespoke_afk_ingest::run_filter_afk(std::cin, out_p, keep_tyr, man_p);
    }
    std::ifstream ifs(in_p);
    if (!ifs.is_open()) return 1;
    return bespoke_afk_ingest::run_filter_afk(ifs, out_p, keep_tyr, man_p);
  }
  if (cmd == "ingest-ebi-json") {
    const std::string inputs_csv = get_arg("--inputs");
    const std::string out_p = get_arg("--output");
    const std::string man_p = get_arg("--manifest-json");
    const bool keep_tyr = has_flag("--keep-tyrosine-flags");
    if (inputs_csv.empty() || out_p.empty()) {
      std::cerr << "Usage: afk_stream_ingest ingest-ebi-json --inputs <f1.json,f2.json,...> --output <afk_14panel.tsv> [--keep-tyrosine-flags] [--manifest-json <m.json>]\n";
      return 1;
    }
    const auto files = bespoke_afk_ingest::split_delim(inputs_csv, ',');
    return bespoke_afk_ingest::run_ingest_ebi_json(files, out_p, keep_tyr, man_p);
  }
  if (cmd == "extract-10x") {
    return bespoke_afk_ingest::run_extract_10x(
        get_arg("--cohort"), get_arg("--mtx"), get_arg("--features"),
        get_arg("--barcodes"), get_arg("--clusters"), get_arg("--output"),
        has_flag("--append"), get_arg("--genes"));
  }
  if (cmd == "pack-mc32") {
    return bespoke_afk_ingest::run_pack_mc32(get_arg("--input-jsonl"), get_arg("--output"));
  }
  std::cerr << "[AFK-INGEST-ERR] unknown subcommand: " << cmd << "\n";
  return 1;
}
