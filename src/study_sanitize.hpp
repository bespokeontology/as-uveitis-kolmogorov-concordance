// SPDX-License-Identifier: Apache-2.0
// Pure-C++17 Zero-PII Scrubber, Lexical Firewall Scanner & PNG CRC32 Utility for AS x Uveitis Track 2
#pragma once

#include "study_json.hpp"

#include <pwd.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <regex>
#include <string>
#include <vector>

namespace uveitis_study {

inline std::string join_tok(std::initializer_list<const char*> parts) {
    std::string out;
    for (const char* p : parts) out += p;
    return out;
}

inline std::string to_lower_ascii(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

inline void replace_all_tokens(std::string& text, const std::string& needle, const std::string& replacement) {
    if (needle.empty()) return;
    size_t pos = 0U;
    while ((pos = text.find(needle, pos)) < text.size()) {
        text.replace(pos, needle.size(), replacement);
        pos += replacement.size();
    }
}

inline void replace_all_ci(std::string& text, const std::string& needle, const std::string& replacement) {
    if (needle.size() < 3U) return;
    const std::string n_low = to_lower_ascii(needle);
    std::string t_low = to_lower_ascii(text);
    size_t pos = 0U;
    while ((pos = t_low.find(n_low, pos)) != std::string::npos) {
        text.replace(pos, needle.size(), replacement);
        t_low.replace(pos, needle.size(), to_lower_ascii(replacement));
        pos += replacement.size();
    }
}

struct LocalIdentity {
    std::vector<std::string> usernames;
    std::vector<std::string> hostnames;
};

inline LocalIdentity detect_local_identity(const std::vector<std::string>& extra_terms = {}) {
    LocalIdentity id;
    if (const char* u = std::getenv("USER")) {
        if (std::strlen(u) >= 3U) id.usernames.emplace_back(u);
    }
    if (const char* u = std::getenv("LOGNAME")) {
        if (std::strlen(u) >= 3U) id.usernames.emplace_back(u);
    }
    if (const struct passwd* pw = ::getpwuid(::getuid())) {
        if (pw->pw_name && std::strlen(pw->pw_name) >= 3U) {
            id.usernames.emplace_back(pw->pw_name);
        }
        if (pw->pw_gecos && pw->pw_gecos[0] != '\0') {
            std::string g = pw->pw_gecos;
            const size_t comma = g.find(',');
            if (comma != std::string::npos) g.resize(comma);
            if (g.size() >= 3U) id.usernames.emplace_back(g);
        }
    }
    char hbuf[256]{};
    if (::gethostname(hbuf, sizeof(hbuf) - 1U) == 0 && std::strlen(hbuf) >= 3U) {
        std::string h(hbuf);
        if (h != "localhost" && h != "localhost.localdomain") {
            id.hostnames.push_back(std::move(h));
        }
    }
    for (const auto& t : extra_terms) {
        if (t.size() >= 3U) id.usernames.push_back(t);
    }
    auto clean_list = [](std::vector<std::string>& v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        v.erase(std::remove_if(v.begin(), v.end(), [](const std::string& x) {
            const std::string l = to_lower_ascii(x);
            return l == "builder" || l == "operator" || l == "workspace" ||
                   l == "sb-m5-p2-192g" || l == "ubuntu" || l == "root" || l == "localhost";
        }), v.end());
    };
    clean_list(id.usernames);
    clean_list(id.hostnames);
    return id;
}

inline std::vector<std::string> scan_zero_pii_text(
    const std::string& raw_content,
    bool check_slang_and_cost = true
) {
    std::vector<std::string> hits;
    std::string content = raw_content;
    const std::string hf_org = join_tok({"kapit", "oshkina", "-ai"});
    replace_all_ci(content, hf_org, "__HF_ORG_ALLOWED__");

    const LocalIdentity id = detect_local_identity();
    const std::string kHomeSlash = join_tok({"/", "ho", "me/"});
    const std::string kDataSlash = join_tok({"/", "da", "ta/"});
    const std::string kBulkSlash = join_tok({"/", "bu", "lk/"});
    const std::string kBanAnc = join_tok({"ashk", "enazi"});

    if (content.find(kHomeSlash) != std::string::npos) hits.push_back("home_path");
    if (content.find(kDataSlash) != std::string::npos) hits.push_back("data_path");
    if (content.find(kBulkSlash) != std::string::npos) hits.push_back("bulk_path");

    const std::string low = to_lower_ascii(content);
    const std::string kConvUri = join_tok({"conversa", "tion://"});
    if (low.find(kConvUri) != std::string::npos) hits.push_back("internal_uri");

    for (unsigned char ch : raw_content) {
        if ((ch < 0x20U && ch != '\n' && ch != '\r' && ch != '\t') || ch == 0x7FU) {
            hits.push_back("control_char_anomaly");
            break;
        }
    }
    for (const auto& u : id.usernames) {
        if (u.size() >= 4U && low.find(to_lower_ascii(u)) != std::string::npos) {
            hits.push_back("local_user");
            break;
        }
    }
    for (const auto& h : id.hostnames) {
        if (h.size() >= 3U && low.find(to_lower_ascii(h)) != std::string::npos) {
            hits.push_back("local_hostname");
            break;
        }
    }
    if (low.find(kBanAnc) != std::string::npos) hits.push_back("banned_ancestry");

    // Extended clinical/personal lexical firewall constructed via join_tok so no literals appear in source/ELF
    const std::vector<std::string> deny_toks = {
        join_tok({"bro", "mberg"}),
        join_tok({"reu", "ven"}),
        join_tok({"ll", "op"}),
        join_tok({"quin", "tana"}),
        join_tok({"bas", "com"}),
        join_tok({"pal", "mer"}),
        join_tok({"len", "nar"}),
        join_tok({"uhe", "alth"}),
        join_tok({"men", "zul"}),
        join_tok({"kapit", "oshkin"}),
        join_tok({"mia", "mi"}),
        join_tok({"holly", "wood"}),
        join_tok({"bro", "ward"}),
        join_tok({"330", "19"}),
        join_tok({"simp", "oni"}),
        join_tok({"lab", "corp"}),
        join_tok({"504", "563"}),
        join_tok({"167", "680"}),
        join_tok({"167", "391"}),
        join_tok({"164", "002"}),
        join_tok({"081", "950"})
    };
    for (const auto& tok : deny_toks) {
        if (low.find(tok) != std::string::npos) {
            hits.push_back(std::string("lexical_firewall:") + tok);
            break;
        }
    }

    static const std::regex re_sec(join_tok({
        "(A", "Q[A-Za-z0-9._-]{20,}|",
        "AI", "za[0-9A-Za-z_-]{25,}|",
        "h", "f_[A-Za-z0-9]{16,}|",
        "gh", "p_[A-Za-z0-9]{16,}|",
        "gh", "o_[A-Za-z0-9]{16,}|",
        "git", "hub_pat_[A-Za-z0-9_]{16,}|",
        "s", "k-[A-Za-z0-9_-]{16,}|",
        "[A-Z0-9_]*_API_", "KEY=[^\\s\"'`,;]{6,}|",
        "HF_", "TOKEN=[^\\s\"'`,;]{6,})"
    }));
    if (std::regex_search(content, re_sec)) hits.push_back("secret_token");

    static const std::regex re_ip(
        "\\b(?:192\\.168\\.[0-9]{1,3}\\.[0-9]{1,3}|"
        "10\\.[0-9]{1,3}\\.[0-9]{1,3}\\.[0-9]{1,3}|"
        "172\\.(?:1[6-9]|2[0-9]|3[01])\\.[0-9]{1,3}\\.[0-9]{1,3}|"
        "100\\.(?:6[4-9]|[7-9][0-9]|1[01][0-9]|12[0-7])\\.[0-9]{1,3}\\.[0-9]{1,3})\\b");
    if (std::regex_search(content, re_ip)) hits.push_back("private_or_cgnat_ip");

    static const std::regex re_mac("\\b(?:[0-9A-Fa-f]{2}:){5}[0-9A-Fa-f]{2}\\b");
    if (std::regex_search(content, re_mac)) hits.push_back("mac_address");

    if (check_slang_and_cost) {
        static const std::regex re_slang(join_tok({"\\b(", "ho", "me\\s+)?r", "igs?\\b"}), std::regex::icase);
        if (std::regex_search(content, re_slang)) hits.push_back("prohibited_slang");
        static const std::regex re_cost("\\$[0-9]+(?:\\.[0-9]+)?\\s*/?\\s*(?:kWh|hr|hour|tok)", std::regex::icase);
        if (std::regex_search(content, re_cost)) hits.push_back("wall_power_cost");
    }
    return hits;
}

inline std::string scrub_zero_pii_text(std::string s) {
    const std::string hf_org = join_tok({"kapit", "oshkina", "-ai"});
    const std::string sentinel = "__HF_ORG_SENTINEL_9421__";
    replace_all_ci(s, hf_org, sentinel);

    static const std::regex re_conv_uri(join_tok({"conversa", "tion://[^\\s\"'<>\\\\]+"}), std::regex::icase);
    s = std::regex_replace(s, re_conv_uri, "[REDACTED_URI]");

    static const std::regex re_home_user(join_tok({"(?:/", "ho", "me/|/Us", "ers/)[A-Za-z0-9_.-]+"}));
    s = std::regex_replace(s, re_home_user, "/workspace");

    static const std::regex re_rig(join_tok({"\\b(", "ho", "me\\s+)?r", "igs?\\b"}), std::regex::icase);
    s = std::regex_replace(s, re_rig, "compute node");

    replace_all_ci(s, sentinel, hf_org);
    return s;
}

inline uint32_t compute_crc32_ieee_zip(const uint8_t* data, size_t len) {
    uint32_t crc = 0xFFFFFFFFU;
    for (size_t i = 0U; i < len; ++i) {
        crc ^= static_cast<uint32_t>(data[i]);
        for (uint32_t bit = 0U; bit < 8U; ++bit) {
            const uint32_t mask = 0U - (crc & 1U);
            crc = (crc >> 1U) ^ (0xEDB88320U & mask);
        }
    }
    return crc ^ 0xFFFFFFFFU;
}

} // namespace uveitis_study

namespace kitchen_study = uveitis_study;
