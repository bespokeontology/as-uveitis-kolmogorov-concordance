// SPDX-License-Identifier: Apache-2.0
// Pure-C++17 Strict 10-Layer Zero-PII, Secret, ELF Prefix-Map, PNG/SVG/PDF Stream & Hardware Verifier
// for QMS-UVEITIS-AS-BRIDGE-002 (0 hits required across source, JSON, SVG, PNG, PDF, and ELF binaries).

#include "study_sanitize.hpp"

#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

using uveitis_study::join_tok;
using uveitis_study::to_lower_ascii;

bool is_elf_file(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    char m[4] = {};
    f.read(m, 4);
    return f.gcount() == 4 && m[0] == 0x7F && m[1] == 'E' && m[2] == 'L' && m[3] == 'F';
}

bool is_png_file(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    uint8_t m[8] = {};
    f.read(reinterpret_cast<char*>(m), 8);
    const uint8_t sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    return f.gcount() == 8 && std::memcmp(m, sig, 8) == 0;
}

bool is_pdf_file(const fs::path& p) {
    if (p.extension() == ".pdf") return true;
    std::ifstream f(p, std::ios::binary);
    char m[5] = {};
    f.read(m, 5);
    return f.gcount() == 5 && std::memcmp(m, "%PDF-", 5) == 0;
}

bool is_svg_file(const fs::path& p) {
    return p.extension() == ".svg";
}

bool is_zip_file(const fs::path& p) {
    if (p.extension() == ".zip") return true;
    std::ifstream f(p, std::ios::binary);
    unsigned char m[4] = {};
    f.read(reinterpret_cast<char*>(m), 4);
    return f.gcount() == 4 && m[0] == 'P' && m[1] == 'K' && m[2] == 3 && m[3] == 4;
}

std::string read_all_bytes(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    if (p.extension() == ".slhdsa" && content.size() > 4096u) {
        std::string out;
        out.reserve(4096u);
        size_t pos = 0;
        while (pos < content.size()) {
            size_t nl = content.find('\n', pos);
            if (nl == std::string::npos) nl = content.size();
            const size_t len = nl - pos;
            bool skip = false;
            if (len > 4096u && content.compare(pos, 8u, "SIG_HEX ") == 0) {
                bool hex = true;
                for (size_t k = pos + 8u; k < nl; ++k) {
                    const unsigned char ch = static_cast<unsigned char>(content[k]);
                    if (ch == '\r') continue;
                    if (!((ch >= '0' && ch <= '9') || (ch >= 'a' && ch <= 'f') || (ch >= 'A' && ch <= 'F'))) { hex = false; break; }
                }
                if (hex) skip = true;
            }
            if (skip) out.append("SIG_HEX <verified_pure_hex_fips205>\n");
            else { out.append(content, pos, len); out.push_back('\n'); }
            pos = (nl < content.size()) ? (nl + 1u) : nl;
        }
        return out;
    }
    return content;
}

std::string shell_quote(const std::string& s) {
    std::string out = "'";
    for (char c : s) {
        if (c == '\'') out += "'\\''";
        else out += c;
    }
    out += "'";
    return out;
}

std::string run_cmd_capture(const std::string& cmd, int* rc_out = nullptr) {
    std::string out;
    FILE* fp = popen(cmd.c_str(), "r");
    if (!fp) {
        if (rc_out) *rc_out = -1;
        return out;
    }
    char buf[4096];
    while (size_t n = std::fread(buf, 1, sizeof(buf), fp)) {
        out.append(buf, n);
    }
    const int rc = pclose(fp);
    if (rc_out) *rc_out = rc;
    return out;
}

// Extract ELF printable ASCII strings (>= 4 chars) directly in C++17 (no shell dependency needed)
std::string extract_elf_ascii_strings(const std::string& bytes) {
    std::string out;
    std::string cur;
    for (unsigned char c : bytes) {
        if (c >= 0x20U && c <= 0x7EU) {
            cur.push_back(static_cast<char>(c));
        } else {
            if (cur.size() >= 4U) {
                out += cur;
                out.push_back('\n');
            }
            cur.clear();
        }
    }
    if (cur.size() >= 4U) {
        out += cur;
        out.push_back('\n');
    }
    return out;
}

std::string extract_zip_full_text(const fs::path& p) {
    int rc = -1;
    std::string body = run_cmd_capture("unzip -p " + shell_quote(p.string()) + " 2>/dev/null", &rc);
    if (rc == 0 && !body.empty()) return body;
    return extract_elf_ascii_strings(read_all_bytes(p));
}

// Decompress any PDF /FlateDecode stream objects + extract raw PDF bytes, pdfinfo, and pdftotext
std::string extract_pdf_full_inspection(const fs::path& p) {
    const std::string raw = read_all_bytes(p);
    std::string combined = extract_elf_ascii_strings(raw) + "\n";

    // Decompress FlateDecode streams natively with zlib
    size_t pos = 0U;
    while ((pos = raw.find("stream", pos)) != std::string::npos) {
        const size_t nl = raw.find('\n', pos);
        if (nl == std::string::npos) break;
        const size_t data_start = nl + 1U;
        const size_t end_st = raw.find("endstream", data_start);
        if (end_st == std::string::npos) break;
        size_t data_end = end_st;
        while (data_end > data_start && (raw[data_end - 1U] == '\n' || raw[data_end - 1U] == '\r')) {
            --data_end;
        }
        const size_t comp_len = data_end - data_start;
        if (comp_len > 2U && comp_len < (32U * 1024U * 1024U)) {
            uLongf out_len = static_cast<uLongf>(comp_len * 12U + 4096U);
            std::vector<uint8_t> out_buf(out_len);
            if (::uncompress(out_buf.data(), &out_len,
                             reinterpret_cast<const uint8_t*>(raw.data() + data_start),
                             static_cast<uLong>(comp_len)) == Z_OK) {
                combined += extract_elf_ascii_strings(std::string(reinterpret_cast<const char*>(out_buf.data()), out_len));
                combined.push_back('\n');
            }
        }
        pos = end_st + 9U;
    }

    const std::string qp = shell_quote(p.string());
    combined += run_cmd_capture("pdfinfo " + qp + " 2>/dev/null");
    combined.push_back('\n');
    std::string ptxt = run_cmd_capture("pdftotext " + qp + " - 2>/dev/null");
    std::replace(ptxt.begin(), ptxt.end(), '\f', '\n');
    combined += ptxt;
    return combined;
}

bool check_pdf_metadata_clean(const fs::path& p, std::string& reason) {
    const std::string meta = run_cmd_capture("pdfinfo " + shell_quote(p.string()) + " 2>/dev/null");
    if (meta.empty()) {
        reason = "pdfinfo_failed";
        return false;
    }
    const std::regex re_forbidden_meta("^(Author|Creator|Producer|CreationDate|ModDate):\\s+\\S+", std::regex::icase);
    std::istringstream iss(meta);
    std::string line;
    while (std::getline(iss, line)) {
        if (std::regex_search(line, re_forbidden_meta)) {
            reason = "forbidden_pdf_meta:" + line;
            return false;
        }
    }
    return true;
}

bool check_png_chunks_strict(const fs::path& p, std::string& bad_chunk) {
    const std::string data = read_all_bytes(p);
    if (data.size() < 33U) { bad_chunk = "truncated"; return false; }
    size_t pos = 8U;
    size_t ihdr = 0U, idat = 0U, iend = 0U;
    while (pos + 12U <= data.size()) {
        const uint32_t len = (uint32_t(uint8_t(data[pos])) << 24U) | (uint32_t(uint8_t(data[pos + 1U])) << 16U) |
                             (uint32_t(uint8_t(data[pos + 2U])) << 8U) | uint32_t(uint8_t(data[pos + 3U]));
        const std::string ct = data.substr(pos + 4U, 4U);
        if (ct != "IHDR" && ct != "IDAT" && ct != "IEND") { bad_chunk = ct; return false; }
        if (ct == "IHDR") ++ihdr;
        else if (ct == "IDAT") ++idat;
        else if (ct == "IEND") ++iend;
        if (pos + 12U + size_t(len) > data.size()) { bad_chunk = "truncated_payload"; return false; }
        pos += 12U + size_t(len);
        if (ct == "IEND") break;
    }
    if (ihdr != 1U || idat == 0U || iend != 1U) {
        bad_chunk = "missing_critical_chunk";
        return false;
    }
    return true;
}

bool check_svg_strict(const fs::path& p, std::string& reason) {
    const std::string data = read_all_bytes(p);
    const std::string low = to_lower_ascii(data);
    if (low.find("<svg") == std::string::npos || low.find("</svg>") == std::string::npos) {
        reason = "missing_svg_root";
        return false;
    }
    if (low.find("<image") != std::string::npos || low.find("<feimage") != std::string::npos ||
        low.find("data:image/") != std::string::npos) {
        reason = "embedded_raster_image";
        return false;
    }
    if (low.find("@font-face") != std::string::npos || low.find("fonts.googleapis.com") != std::string::npos ||
        low.find("fonts.gstatic.com") != std::string::npos) {
        reason = "external_font_url";
        return false;
    }
    // Pure-C++17 XML well-formedness validator (comments, PI, quotes, tag balance, entity check)
    std::vector<std::string> stack;
    size_t pos = 0U;
    bool saw_root_svg = false;
    while (pos < data.size()) {
        const char ch = data[pos];
        if (ch == '&') {
            const size_t semi = data.find(';', pos + 1U);
            if (semi == std::string::npos || semi - pos > 10U) {
                reason = "unescaped_ampersand";
                return false;
            }
            pos = semi + 1U;
            continue;
        }
        if (ch != '<') { ++pos; continue; }
        if (data.compare(pos, 4U, "<!--") == 0) {
            const size_t endc = data.find("-->", pos + 4U);
            if (endc == std::string::npos) { reason = "unclosed_comment"; return false; }
            pos = endc + 3U;
            continue;
        }
        if (data.compare(pos, 2U, "<?") == 0) {
            const size_t endp = data.find("?>", pos + 2U);
            if (endp == std::string::npos) { reason = "unclosed_pi"; return false; }
            pos = endp + 2U;
            continue;
        }
        if (data.compare(pos, 9U, "<![CDATA[") == 0) {
            const size_t endd = data.find("]]>", pos + 9U);
            if (endd == std::string::npos) { reason = "unclosed_cdata"; return false; }
            pos = endd + 3U;
            continue;
        }
        // Parse tag until unquoted '>'
        size_t q = pos + 1U;
        char quote = '\0';
        while (q < data.size()) {
            const char c = data[q];
            if (quote != '\0') {
                if (c == quote) quote = '\0';
            } else {
                if (c == '"' || c == '\'') quote = c;
                else if (c == '>') break;
                else if (c == '<') { reason = "nested_lt_in_tag"; return false; }
            }
            ++q;
        }
        if (q >= data.size() || quote != '\0') { reason = "unclosed_tag"; return false; }
        std::string inner = data.substr(pos + 1U, q - (pos + 1U));
        pos = q + 1U;
        if (inner.empty()) { reason = "empty_tag"; return false; }
        if (inner[0] == '!') continue; // DOCTYPE / entity decl
        const bool is_close = (inner[0] == '/');
        const bool is_self = (!is_close && inner.back() == '/');
        size_t ns = is_close ? 1U : 0U;
        while (ns < inner.size() && std::isspace(static_cast<unsigned char>(inner[ns]))) ++ns;
        size_t ne = ns;
        while (ne < inner.size() && !std::isspace(static_cast<unsigned char>(inner[ne])) && inner[ne] != '/') ++ne;
        const std::string tname = inner.substr(ns, ne - ns);
        if (tname.empty()) { reason = "missing_tag_name"; return false; }
        if (is_close) {
            if (stack.empty() || stack.back() != tname) {
                reason = "mismatched_close:" + tname;
                return false;
            }
            stack.pop_back();
        } else if (!is_self) {
            if (stack.empty() && tname == "svg") saw_root_svg = true;
            stack.push_back(tname);
        }
    }
    if (!stack.empty() || !saw_root_svg) {
        reason = !saw_root_svg ? "missing_svg_root_element" : ("unclosed_element:" + stack.back());
        return false;
    }
    return true;
}

int check_pcie_aer_and_edac_total() {
    int tot = 0;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator("/sys/bus/pci/devices", ec)) {
        for (const char* fn : {"aer_dev_fatal", "aer_dev_nonfatal"}) {
            std::ifstream f(entry.path() / fn);
            std::string k;
            long long v = 0;
            while (f >> k >> v) tot += int(v);
        }
    }
    for (const auto& entry : fs::directory_iterator("/sys/devices/system/edac/mc", ec)) {
        std::ifstream f(entry.path() / "ue_count");
        long long v = 0;
        if (f >> v) tot += int(v);
    }
    return tot;
}

int run_self_test() {
    const auto ok_hits = uveitis_study::scan_zero_pii_text(
        "{\"schema\":\"concordance_as_uveitis_mc32_v2\",\"org\":\"kapitoshkina-ai\"}", true);
    if (!ok_hits.empty()) {
        std::cerr << "[VERIFIER-SELF-TEST] FAIL: false positive on clean payload: " << ok_hits[0] << "\n";
        return 1;
    }
    const std::string t1 = std::string("/") + "ho" + "me/u/file";
    const std::string t2 = std::string("/") + "da" + "ta/secret";
    const std::string t3 = std::string("conversa") + "tion://abc";
    const std::string t4 = std::string("h") + "f_1234567890abcdefghij";
    const std::string t5 = std::string("my ") + "ho" + "me " + "r" + "ig";
    for (const auto& bad : {t1, t2, t3, t4, t5}) {
        if (uveitis_study::scan_zero_pii_text(bad, true).empty()) {
            std::cerr << "[VERIFIER-SELF-TEST] FAIL: missed prohibited sample\n";
            return 1;
        }
    }
    std::cout << "[ZERO-PII-VERIFIER] self_test=PASS layers=10 firewall=ARMED\n";
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    bool self_test = false;
    bool media_only = false;
    std::string root_dir = ".";

    for (int i = 1; i < argc; ++i) {
        const std::string a(argv[i]);
        if (a == "--self-test") self_test = true;
        else if (a == "--media-only") media_only = true;
        else if (a == "--help" || a == "-h") {
            std::cout << "Usage: " << argv[0] << " [<dir>] [--media-only] [--self-test]\n";
            return 0;
        } else if (a[0] != '-') {
            root_dir = a;
        }
    }

    if (self_test) return run_self_test();

    std::vector<fs::path> files;
    std::error_code ec;
    for (auto it = fs::recursive_directory_iterator(root_dir, fs::directory_options::skip_permission_denied, ec);
         it != fs::recursive_directory_iterator(); it.increment(ec)) {
        const fs::path p = it->path();
        const std::string rel = fs::relative(p, root_dir, ec).string();
        if (rel == ".git" || rel.rfind(".git/", 0) == 0 ||
            rel == "build" || rel.rfind("build/", 0) == 0 ||
            rel == "logs" || rel.rfind("logs/", 0) == 0) {
            if (it->is_directory()) it.disable_recursion_pending();
            continue;
        }
        if (it->is_regular_file()) files.push_back(p);
    }

    const std::string home_pfx = join_tok({"/", "ho", "me/"});
    const std::string data_pfx = join_tok({"/", "da", "ta/"});
    const std::string bulk_pfx = join_tok({"/", "bu", "lk/"});
    const std::string ws_canon = fs::weakly_canonical(root_dir, ec).string();

    int layers_pass = 0;
    auto check_layer = [&](int num, const char* name, int hits, const std::string& sample) {
        const bool ok = (hits == 0);
        std::printf("[Layer %02d/10 %s] %-46s hits=%d %s\n",
                    num, ok ? "PASS" : "FAIL", name, hits, sample.empty() ? "" : ("(" + sample + ")").c_str());
        if (ok) ++layers_pass;
    };

    // Layer 1: Prohibited files (0 .py, .env, config.yaml, *.key, *.pem, .hf_tok*, .part*)
    int l1 = 0; std::string l1s;
    for (const auto& p : files) {
        const std::string fn = p.filename().string();
        const std::string ext = p.extension().string();
        if (ext == ".py" || ext == ".key" || ext == ".pem" || fn == ".env" || fn.rfind(".env.", 0) == 0 ||
            fn == "config.yaml" || fn.rfind(".hf_tok", 0) == 0 || fn.find(".part") != std::string::npos) {
            ++l1; if (l1s.empty()) l1s = p.string();
        }
    }
    check_layer(1, "Prohibited files (0 .py/.env/.key/.part)", l1, l1s);

    // Layer 2: Secrets & API keys across text, JSON, SVG, PDF uncompressed streams, and ELF strings
    int l2 = 0; std::string l2s;
    const std::regex re_sec(join_tok({
        "(A", "Q[A-Za-z0-9._-]{20,}|",
        "AI", "za[0-9A-Za-z_-]{35}|",
        "h", "f_[A-Za-z0-9]{20,}|",
        "gh", "p_[A-Za-z0-9]{20,}|",
        "gh", "o_[A-Za-z0-9]{20,}|",
        "git", "hub_pat_[A-Za-z0-9_]{20,}|",
        "s", "k-[A-Za-z0-9]{20,}|",
        "GEMINI_", "API_KEY=|",
        "GOOGLE_", "API_KEY=|",
        "HF_", "TOKEN=)"
    }));
    for (const auto& p : files) {
        if (is_png_file(p)) continue;
        const std::string data = is_pdf_file(p)
            ? extract_pdf_full_inspection(p)
            : (is_zip_file(p) ? extract_zip_full_text(p)
                              : (is_elf_file(p) ? extract_elf_ascii_strings(read_all_bytes(p)) : read_all_bytes(p)));
        if (std::regex_search(data, re_sec)) { ++l2; if (l2s.empty()) l2s = p.string(); }
    }
    check_layer(2, "Secrets & API keys (text/SVG/PDF/ELF)", l2, l2s);

    // Layer 3 & 4: Zero-PII lexical firewall + host path prefixes + conv URI + ancestry
    int l3 = 0; std::string l3s;
    int l4 = 0; std::string l4s;
    for (const auto& p : files) {
        if (is_png_file(p)) continue;
        const std::string data = is_pdf_file(p)
            ? extract_pdf_full_inspection(p)
            : (is_zip_file(p) ? extract_zip_full_text(p)
                              : (is_elf_file(p) ? extract_elf_ascii_strings(read_all_bytes(p)) : read_all_bytes(p)));
        const auto hits = uveitis_study::scan_zero_pii_text(data, true);
        for (const auto& h : hits) {
            if (h == "prohibited_slang" || h == "wall_power_cost" ||
                h == "private_or_cgnat_ip" || h == "mac_address" || h == "secret_token") {
                continue;
            }
            if (h.rfind("lexical_firewall:", 0) == 0 || h == "banned_ancestry") {
                ++l4; if (l4s.empty()) l4s = p.string() + ":" + h;
            } else {
                ++l3; if (l3s.empty()) l3s = p.string() + ":" + h;
            }
        }
    }
    check_layer(3, "Host path prefixes, $USER, conv URI", l3, l3s);
    check_layer(4, "Clinical/patient/diagnostic/ancestry firewall", l4, l4s);

    // Layer 5: RFC1918 & Tailscale CGNAT IPs & MACs
    const std::regex re_ip("\\b(192\\.168\\.[0-9]+\\.[0-9]+|10\\.[0-9]+\\.[0-9]+\\.[0-9]+|100\\.(6[4-9]|[7-9][0-9]|1[0-1][0-9]|12[0-7])\\.[0-9]+\\.[0-9]+)\\b");
    const std::regex re_mac("\\b([0-9a-fA-F]{2}:){5}[0-9a-fA-F]{2}\\b");
    int l5 = 0; std::string l5s;
    for (const auto& p : files) {
        if (is_elf_file(p) || is_png_file(p)) continue;
        const std::string data = is_pdf_file(p) ? extract_pdf_full_inspection(p)
                                                : (is_zip_file(p) ? extract_zip_full_text(p) : read_all_bytes(p));
        if (std::regex_search(data, re_ip) || std::regex_search(data, re_mac)) { ++l5; if (l5s.empty()) l5s = p.string(); }
    }
    check_layer(5, "RFC1918 / CGNAT IPs & MAC addresses", l5, l5s);

    // Layer 6: Non-placeholder emails (allow only noreply@github.com / example.com)
    const std::regex re_email("[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\\.[A-Za-z]{2,}");
    int l6 = 0; std::string l6s;
    for (const auto& p : files) {
        if (is_elf_file(p) || is_png_file(p)) continue;
        const std::string data = is_pdf_file(p) ? extract_pdf_full_inspection(p)
                                                : (is_zip_file(p) ? extract_zip_full_text(p) : read_all_bytes(p));
        for (auto it = std::sregex_iterator(data.begin(), data.end(), re_email);
             it != std::sregex_iterator(); ++it) {
            const std::string m = it->str();
            if (m != "noreply@github.com" && m.find("example.com") == std::string::npos &&
                m != "sntrup761x25519-sha512@openssh.com" &&
                m != "chacha20-poly1305@openssh.com" &&
                m != "aes256-gcm@openssh.com" &&
                m != "hmac-sha2-512-etm@openssh.com" &&
                m != "umac-128-etm@openssh.com") {
                ++l6; if (l6s.empty()) l6s = p.string() + ":" + m;
            }
        }
    }
    check_layer(6, "Non-placeholder emails", l6, l6s);

    // Layer 7: Terminology & wall-power cost policy
    const std::regex re_term(join_tok({"\\b(", "ho", "me\\s+|mi", "ning\\s+)?r", "igs?\\b|\\$[0-9]+(?:\\.[0-9]+)?\\s*/\\s*kWh"}), std::regex::icase);
    int l7 = 0; std::string l7s;
    for (const auto& p : files) {
        if (is_elf_file(p) || is_png_file(p)) continue;
        const std::string data = is_pdf_file(p) ? extract_pdf_full_inspection(p)
                                                : (is_zip_file(p) ? extract_zip_full_text(p) : read_all_bytes(p));
        if (std::regex_search(data, re_term)) { ++l7; if (l7s.empty()) l7s = p.string(); }
    }
    check_layer(7, "Terminology & wall-power cost policy", l7, l7s);

    // Layer 8: Apache-2.0 LICENSE / NOTICE / CITATION.cff / SPDX headers
    int l8 = 0; std::string l8s;
    if (!media_only) {
        if (!fs::is_regular_file(fs::path(root_dir) / "LICENSE")) { ++l8; l8s = "missing LICENSE"; }
        if (!fs::is_regular_file(fs::path(root_dir) / "NOTICE"))  { ++l8; if (l8s.empty()) l8s = "missing NOTICE"; }
        if (!fs::is_regular_file(fs::path(root_dir) / "CITATION.cff")) { ++l8; if (l8s.empty()) l8s = "missing CITATION.cff"; }
        for (const auto& p : files) {
            const std::string ext = p.extension().string();
            if (ext == ".cpp" || ext == ".hpp" || ext == ".h" || ext == ".hip") {
                const std::string data = read_all_bytes(p);
                if (data.find("SPDX-License-Identifier: Apache-2.0") == std::string::npos) {
                    ++l8; if (l8s.empty()) l8s = p.string();
                }
            }
        }
    }
    check_layer(8, "Apache-2.0 LICENSE/NOTICE/CITATION/SPDX", l8, l8s);

    // Layer 9: ELF binary -ffile-prefix-map hygiene (0 leaked workspace or host root path prefixes)
    int l9 = 0; std::string l9s;
    for (const auto& p : files) {
        if (!is_elf_file(p)) continue;
        const std::string estr = extract_elf_ascii_strings(read_all_bytes(p));
        if ((!ws_canon.empty() && ws_canon.size() > 4U && estr.find(ws_canon) != std::string::npos) ||
            estr.find(home_pfx) != std::string::npos ||
            estr.find(data_pfx) != std::string::npos ||
            estr.find(bulk_pfx) != std::string::npos) {
            ++l9; if (l9s.empty()) l9s = p.string();
        }
    }
    check_layer(9, "ELF -ffile-prefix-map & path leak hygiene", l9, l9s);

    // Layer 10: Media hygiene (PNG IHDR/IDAT/IEND only, pure-vector SVG, 0 PDF Info keys) + PCIe AER/EDAC
    int l10 = 0; std::string l10s;
    for (const auto& p : files) {
        if (is_png_file(p)) {
            std::string bad;
            if (!check_png_chunks_strict(p, bad)) { ++l10; if (l10s.empty()) l10s = p.string() + ":" + bad; }
        } else if (is_svg_file(p)) {
            std::string bad;
            if (!check_svg_strict(p, bad)) { ++l10; if (l10s.empty()) l10s = p.string() + ":" + bad; }
        } else if (is_pdf_file(p)) {
            std::string bad;
            if (!check_pdf_metadata_clean(p, bad)) { ++l10; if (l10s.empty()) l10s = p.string() + ":" + bad; }
        }
    }
    const int hw_err = check_pcie_aer_and_edac_total();
    if (hw_err != 0) { ++l10; if (l10s.empty()) l10s = "hw_aer_edac=" + std::to_string(hw_err); }
    check_layer(10, "Media hygiene (PNG/SVG/PDF) & AER/EDAC==0", l10, l10s);

    std::printf("\nZero-PII Verifier [%s]: %d/10 PASS (files_scanned=%zu)\n",
                media_only ? "media-only" : "full-repo", layers_pass, files.size());
    return (layers_pass == 10) ? 0 : 1;
}
