// SPDX-License-Identifier: Apache-2.0
// Pure-C++17 FP64 Bayesian Log-Odds TDM Decision Calculator:
//   HLA-DQA1*05 (Negative vs Positive)
//   x Free Monoclonal Anti-TNF Trough (Sub-therapeutic <1.0 vs Therapeutic Mid-Range 1.0-2.5 vs High/Robust >=2.5 ug/mL, ADA==0)
//   x MTX ADA-Prophylaxis (On MTX vs Stopped)
//   x Adjunct 25-OH Vitamin D Variance Damping (Sufficient >=30 ng/mL vs Insufficient <30 ng/mL)
// Grounded in 2025-2026 published priors (OR~1.7-2.4 attenuated by therapeutic TDM / human mAb, GO-EASY, Frontiers Immunol 2025 10.3389/fimmu.2025.1556313).
// Output: receipts/bayesian_tdm_dqa1_matrix.json (100% Zero-PII)

#include "study_json.hpp"
#include "study_sanitize.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

using uveitis_study::JsonValue;

inline double logit(double p) noexcept {
    const double pc = std::min(1.0 - 1e-12, std::max(1e-12, p));
    return std::log(pc / (1.0 - pc));
}

inline double inv_logit(double eta) noexcept {
    if (eta >= 0.0) {
        const double z = std::exp(-eta);
        return 1.0 / (1.0 + z);
    }
    const double z = std::exp(eta);
    return z / (1.0 + z);
}

struct BayesCell {
    std::string dqa1_status;       // "Negative" | "Positive"
    std::string trough_tier;       // "Sub-therapeutic (<1.0 ug/mL)" | "Therapeutic Mid-Range (1.0-2.5 ug/mL)" | "High/Robust (>=2.5 ug/mL)"
    std::string mtx_status;        // "On MTX" | "Stopped"
    std::string vitd_status;       // "Sufficient (>=30 ng/mL)" | "Insufficient (<30 ng/mL)"
    std::string decision_zone;     // "Green" | "Amber" | "Red"
    std::string action_guidance;

    double prior_slor_prob = 0.0;
    double post_slor_log_odds = 0.0;
    double post_slor_prob = 0.0;
    double post_slor_ci95_lo = 0.0;
    double post_slor_ci95_hi = 0.0;

    double prior_eair_prob = 0.0;
    double post_eair_log_odds = 0.0;
    double post_eair_prob = 0.0;
    double post_eair_ci95_lo = 0.0;
    double post_eair_ci95_hi = 0.0;

    double net_slor_or = 1.0;
    double net_eair_or = 1.0;
};

BayesCell evaluate_cell(bool dqa1_pos, int trough_idx, bool mtx_stopped, bool vitd_sufficient) {
    // Baseline reference state: HLA-DQA1*05(-), Therapeutic Mid-Range (1.0-2.5 ug/mL, ADA==0), On MTX, Vit D Sufficient
    // Anchored to human mAb (golimumab) 12-month immunogenic SLOR baseline ~5.5% and HLA-B27+ AAU quiescent EAIR ~6.5%.
    constexpr double kPriorSlorRef = 0.055;
    constexpr double kPriorEairRef = 0.065;
    constexpr double kLogitSlorSe0 = 0.14; // prior baseline log-odds SE
    constexpr double kLogitEairSe0 = 0.15;

    double eta_slor = logit(kPriorSlorRef);
    double eta_eair = logit(kPriorEairRef);
    double var_slor = kLogitSlorSe0 * kLogitSlorSe0;
    double var_eair = kLogitEairSe0 * kLogitEairSe0;

    // 1. Trough main effect (ADA == 0 at baseline assay)
    //    trough_idx: 0 = Sub-therapeutic (<1.0), 1 = Therapeutic Mid-Range (1.0-2.5), 2 = High/Robust (>=2.5)
    double or_trough_slor = 1.0, se_trough_slor = 0.10;
    double or_trough_eair = 1.0, se_trough_eair = 0.10;
    std::string trough_label;
    if (trough_idx == 0) {
        trough_label = "Sub-therapeutic (<1.0 ug/mL)";
        or_trough_slor = 3.80; se_trough_slor = 0.22;
        or_trough_eair = 3.20; se_trough_eair = 0.20;
    } else if (trough_idx == 1) {
        trough_label = "Therapeutic Mid-Range (1.0-2.5 ug/mL)";
        or_trough_slor = 1.00; se_trough_slor = 0.06;
        or_trough_eair = 1.00; se_trough_eair = 0.06;
    } else {
        trough_label = "High/Robust (>=2.5 ug/mL)";
        or_trough_slor = 0.42; se_trough_slor = 0.14;
        or_trough_eair = 0.48; se_trough_eair = 0.14;
    }
    eta_slor += std::log(or_trough_slor);
    eta_eair += std::log(or_trough_eair);
    var_slor += se_trough_slor * se_trough_slor;
    var_eair += se_trough_eair * se_trough_eair;

    // 2. HLA-DQA1*05 effect modified by free-trough saturation (Frontiers Immunol 2025 OR ~1.7-2.4 mitigated by therapeutic TDM / human mAb)
    double or_dqa1_slor = 1.0, se_dqa1_slor = 0.05;
    double or_dqa1_eair = 1.0, se_dqa1_eair = 0.05;
    if (dqa1_pos) {
        if (trough_idx == 0) {
            or_dqa1_slor = 2.15; se_dqa1_slor = 0.11; // full published OR~2.15 under sub-therapeutic exposure
            or_dqa1_eair = 1.75; se_dqa1_eair = 0.12;
        } else if (trough_idx == 1) {
            or_dqa1_slor = 1.55; se_dqa1_slor = 0.10; // partially attenuated by therapeutic trough
            or_dqa1_eair = 1.35; se_dqa1_eair = 0.10;
        } else {
            or_dqa1_slor = 1.22; se_dqa1_slor = 0.10; // high-zone tolerance / TDM mitigation
            or_dqa1_eair = 1.14; se_dqa1_eair = 0.10;
        }
    }
    eta_slor += std::log(or_dqa1_slor);
    eta_eair += std::log(or_dqa1_eair);
    var_slor += se_dqa1_slor * se_dqa1_slor;
    var_eair += se_dqa1_eair * se_dqa1_eair;

    // 3. MTX withdrawal effect (reflecting ~15-25% clearance rise + loss of ADA prophylaxis; interacting with DQA1*05 & trough)
    double or_mtx_slor = 1.0, se_mtx_slor = 0.04;
    double or_mtx_eair = 1.0, se_mtx_eair = 0.04;
    if (mtx_stopped) {
        if (trough_idx == 0) {
            or_mtx_slor = dqa1_pos ? 1.85 : 1.50;
            or_mtx_eair = dqa1_pos ? 1.55 : 1.35;
            se_mtx_slor = 0.14; se_mtx_eair = 0.13;
        } else if (trough_idx == 1) {
            or_mtx_slor = dqa1_pos ? 1.58 : 1.24;
            or_mtx_eair = dqa1_pos ? 1.38 : 1.15;
            se_mtx_slor = 0.11; se_mtx_eair = 0.10;
        } else {
            or_mtx_slor = dqa1_pos ? 1.24 : 1.10;
            or_mtx_eair = dqa1_pos ? 1.15 : 1.06;
            se_mtx_slor = 0.09; se_mtx_eair = 0.08;
        }
    }
    eta_slor += std::log(or_mtx_slor);
    eta_eair += std::log(or_mtx_eair);
    var_slor += se_mtx_slor * se_mtx_slor;
    var_eair += se_mtx_eair * se_mtx_eair;

    // 4. Adjunct 25-OH Vitamin D variance damping (VDR/Calcitriol/Menadione transcriptional axis)
    const double or_vitd_slor = vitd_sufficient ? 1.00 : 1.14;
    const double or_vitd_eair = vitd_sufficient ? 1.00 : 1.20;
    const double se_vitd      = vitd_sufficient ? 0.03 : 0.08;
    eta_slor += std::log(or_vitd_slor);
    eta_eair += std::log(or_vitd_eair);
    var_slor += se_vitd * se_vitd;
    var_eair += se_vitd * se_vitd;

    const double sd_slor = std::sqrt(var_slor);
    const double sd_eair = std::sqrt(var_eair);

    BayesCell c;
    c.dqa1_status  = dqa1_pos ? "Positive" : "Negative";
    c.trough_tier  = trough_label;
    c.mtx_status   = mtx_stopped ? "Stopped" : "On MTX";
    c.vitd_status  = vitd_sufficient ? "Sufficient (>=30 ng/mL)" : "Insufficient (<30 ng/mL)";

    c.prior_slor_prob    = kPriorSlorRef;
    c.post_slor_log_odds = eta_slor;
    c.post_slor_prob     = inv_logit(eta_slor);
    c.post_slor_ci95_lo  = inv_logit(eta_slor - 1.96 * sd_slor);
    c.post_slor_ci95_hi  = inv_logit(eta_slor + 1.96 * sd_slor);

    c.prior_eair_prob    = kPriorEairRef;
    c.post_eair_log_odds = eta_eair;
    c.post_eair_prob     = inv_logit(eta_eair);
    c.post_eair_ci95_lo  = inv_logit(eta_eair - 1.96 * sd_eair);
    c.post_eair_ci95_hi  = inv_logit(eta_eair + 1.96 * sd_eair);

    c.net_slor_or = std::exp(eta_slor - logit(kPriorSlorRef));
    c.net_eair_or = std::exp(eta_eair - logit(kPriorEairRef));

    if (trough_idx == 0) {
        c.decision_zone = "Red";
        c.action_guidance = "Hold MTX exit; evaluate anti-TNF interval tightening (Q8W->Q6W/weight) or Quadrant I class-switch (adalimumab / upadacitinib / bimekizumab).";
    } else if (!dqa1_pos) {
        c.decision_zone = "Green";
        c.action_guidance = (trough_idx == 2)
            ? "Eligible for direct low-dose MTX exit with +6 wk slit-lamp check and repeat TDM at Infusion #4/#5 (account for 15-25% clearance shift)."
            : "Eligible for MTX exit under quiescent baseline with mandatory pre-Infusion #4 (Week +8) repeat trough TDM and +6 wk slit-lamp recheck.";
    } else {
        c.decision_zone = "Amber";
        c.action_guidance = (trough_idx == 2)
            ? "High trough mitigates DQA1*05+; compare direct MTX exit vs 50% step-down (4-8 wks) with mandatory pre-Infusion #4 (Week +8) repeat TDM."
            : "DQA1*05+ mid-range trough: prefer 50% MTX step-down bridge (4-8 wks) before full stop + mandatory Week +8 repeat TDM + +6 wk slit-lamp check.";
    }
    return c;
}

JsonValue cell_to_json(const BayesCell& c) {
    JsonValue j = JsonValue::object();
    j.set("hla_dqa1_05", c.dqa1_status);
    j.set("free_trough_tier", c.trough_tier);
    j.set("mtx_prophylaxis", c.mtx_status);
    j.set("vitd_25oh_status", c.vitd_status);
    j.set("decision_zone", c.decision_zone);
    j.set("action_guidance", c.action_guidance);
    j.set("prior_slor_12m", c.prior_slor_prob);
    j.set("post_slor_log_odds", c.post_slor_log_odds);
    j.set("post_slor_12m_prob", c.post_slor_prob);
    j.set("post_slor_12m_ci95_lo", c.post_slor_ci95_lo);
    j.set("post_slor_12m_ci95_hi", c.post_slor_ci95_hi);
    j.set("net_slor_odds_ratio", c.net_slor_or);
    j.set("prior_eair_12m", c.prior_eair_prob);
    j.set("post_eair_log_odds", c.post_eair_log_odds);
    j.set("post_eair_12m_prob", c.post_eair_prob);
    j.set("post_eair_12m_ci95_lo", c.post_eair_ci95_lo);
    j.set("post_eair_12m_ci95_hi", c.post_eair_ci95_hi);
    j.set("net_eair_odds_ratio", c.net_eair_or);
    return j;
}

int run_self_test() {
    // 1. Logit / inv_logit roundtrip precision
    for (double p : {0.01, 0.055, 0.25, 0.5, 0.85}) {
        const double rt = inv_logit(logit(p));
        if (std::fabs(rt - p) > 1e-12) {
            std::cerr << "[BAYES-TDM] FAIL: logit roundtrip error for p=" << p << "\n";
            return 1;
        }
    }
    // 2. Monotonicity invariants across DQA1*05, Trough, MTX, Vit D
    const auto g_hi  = evaluate_cell(false, 2, true,  true);
    const auto g_mid = evaluate_cell(false, 1, true,  true);
    const auto r_sub = evaluate_cell(false, 0, true,  true);
    const auto a_mid = evaluate_cell(true,  1, true,  true);
    const auto a_on  = evaluate_cell(true,  1, false, true);
    const auto a_lowd= evaluate_cell(true,  1, true,  false);

    if (!(g_hi.post_slor_prob < g_mid.post_slor_prob && g_mid.post_slor_prob < r_sub.post_slor_prob)) {
        std::cerr << "[BAYES-TDM] FAIL: trough monotonicity violated\n";
        return 1;
    }
    if (!(g_mid.post_slor_prob < a_mid.post_slor_prob && a_on.post_slor_prob < a_mid.post_slor_prob)) {
        std::cerr << "[BAYES-TDM] FAIL: DQA1*05 / MTX stop monotonicity violated\n";
        return 1;
    }
    if (!(a_mid.post_eair_prob < a_lowd.post_eair_prob)) {
        std::cerr << "[BAYES-TDM] FAIL: Vit D variance damping monotonicity violated\n";
        return 1;
    }
    if (g_hi.decision_zone != "Green" || a_mid.decision_zone != "Amber" || r_sub.decision_zone != "Red") {
        std::cerr << "[BAYES-TDM] FAIL: Green/Amber/Red zone classification mismatch\n";
        return 1;
    }
    std::cout << "[BAYES-TDM] self_test=PASS logit_err<1e-12 monotonic=1 zones=Green/Amber/Red\n";
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    bool self_test = false;
    std::string out_json_path = "receipts/bayesian_tdm_dqa1_matrix.json";
    for (int i = 1; i < argc; ++i) {
        const std::string a(argv[i]);
        if (a == "--self-test") self_test = true;
        else if (a == "--out" && (i + 1) < argc) out_json_path = argv[++i];
        else if (a == "--help" || a == "-h") {
            std::cout << "Usage: " << argv[0] << " [--out <path>] [--self-test]\n";
            return 0;
        }
    }
    if (self_test) return run_self_test();

    JsonValue root = JsonValue::object();
    root.set("schema", "bayesian_tdm_dqa1_matrix_v1");
    root.set("document_control_id", "QMS-UVEITIS-AS-BRIDGE-002");
    root.set("zero_pii_certified", true);
    root.set("ada_precondition", "ADA == 0 at baseline assay for Green/Amber stratification; ADA(+) routes directly to Red.");

    JsonValue priors = JsonValue::object();
    priors.set("hla_dqa1_05_published_or_range", "1.7-2.4 (mitigated by therapeutic TDM and human mAb)");
    priors.set("baseline_12m_slor_ref_prob", 0.055);
    priors.set("baseline_12m_uveitis_eair_ref_prob", 0.065);
    priors.set("mtx_withdrawal_clearance_shift_pct", "15-25% post-MTX free trough decrease");
    priors.set("references", JsonValue::array());
    priors["references"].push("Frontiers Immunol 2025 (doi:10.3389/fimmu.2025.1556313, PMC12226306)");
    priors["references"].push("GO-EASY / TDM-guided TNF inhibitor withdrawal and HLA-DQA1*05 stratification");
    priors["references"].push("Campaign A CellGemma-E4B adjunct variance damping: tahoe_calcitriol (CVaR96=0.0530/0.0527), tahoe_menadione (0.0483/0.0481), k562_VDR_ko (0.3822/0.2287)");
    root.set("literature_and_campaign_priors", std::move(priors));

    // Primary 2 x 3 x 2 matrix (Vit D Sufficient baseline)
    JsonValue primary_2x3x2 = JsonValue::array();
    // Full 2 x 3 x 2 x 2 matrix (including Vit D Insufficient)
    JsonValue full_2x3x2x2 = JsonValue::array();

    for (bool dqa1_pos : {false, true}) {
        for (int trough_idx : {0, 1, 2}) {
            for (bool mtx_stopped : {false, true}) {
                const auto c_suff = evaluate_cell(dqa1_pos, trough_idx, mtx_stopped, true);
                primary_2x3x2.push(cell_to_json(c_suff));
                full_2x3x2x2.push(cell_to_json(c_suff));
                const auto c_insuff = evaluate_cell(dqa1_pos, trough_idx, mtx_stopped, false);
                full_2x3x2x2.push(cell_to_json(c_insuff));
            }
        }
    }
    root.set("state_matrix_2x3_by_mtx_vitd_sufficient", std::move(primary_2x3x2));
    root.set("full_state_matrix_24_cells", std::move(full_2x3x2x2));

    // Amber Taper vs Direct Stop sensitivity (for DQA1*05(+) Therapeutic Mid-Range)
    JsonValue amber_cmp = JsonValue::object();
    const auto amber_on_mtx    = evaluate_cell(true, 1, false, true);
    const auto amber_stop      = evaluate_cell(true, 1, true,  true);
    // 50% step-down (4-8 wks) retains ~55% of ADA prophylaxis during post-exit steady-state equilibration
    const double eta_taper_slor = 0.55 * amber_on_mtx.post_slor_log_odds + 0.45 * amber_stop.post_slor_log_odds;
    const double eta_taper_eair = 0.55 * amber_on_mtx.post_eair_log_odds + 0.45 * amber_stop.post_eair_log_odds;
    amber_cmp.set("on_mtx_slor_12m_prob", amber_on_mtx.post_slor_prob);
    amber_cmp.set("direct_stop_slor_12m_prob", amber_stop.post_slor_prob);
    amber_cmp.set("stepdown_50pct_bridge_slor_12m_prob", inv_logit(eta_taper_slor));
    amber_cmp.set("on_mtx_eair_12m_prob", amber_on_mtx.post_eair_prob);
    amber_cmp.set("direct_stop_eair_12m_prob", amber_stop.post_eair_prob);
    amber_cmp.set("stepdown_50pct_bridge_eair_12m_prob", inv_logit(eta_taper_eair));
    root.set("amber_dqa1_pos_stepdown_comparison", std::move(amber_cmp));

    // 15-25% post-MTX trough clearance shift sensitivity across representative baseline troughs
    JsonValue clr_sweep = JsonValue::array();
    for (double c_pre : {1.15, 1.50, 2.00, 3.00}) {
        for (double drop_frac : {0.15, 0.20, 0.25}) {
            const double c_post = c_pre * (1.0 - drop_frac);
            const std::string post_tier = (c_post < 1.0)
                ? "Sub-therapeutic (<1.0 ug/mL)"
                : ((c_post < 2.5) ? "Therapeutic Mid-Range (1.0-2.5 ug/mL)" : "High/Robust (>=2.5 ug/mL)");
            JsonValue row = JsonValue::object();
            row.set("pre_exit_trough_ug_ml", c_pre);
            row.set("mtx_clearance_drop_pct", drop_frac * 100.0);
            row.set("projected_post_exit_trough_ug_ml", c_post);
            row.set("projected_post_exit_tier", post_tier);
            row.set("crosses_subtherapeutic_threshold", c_post < 1.0);
            clr_sweep.push(std::move(row));
        }
    }
    root.set("post_mtx_clearance_sensitivity_15_25pct", std::move(clr_sweep));

    const std::string text = root.dumps_pretty(2) + "\n";
    const auto hits = uveitis_study::scan_zero_pii_text(text, true);
    if (!hits.empty()) {
        std::cerr << "[BAYES-TDM] FAIL: Zero-PII firewall hit: " << hits.front() << "\n";
        return 2;
    }

    const fs::path out_p(out_json_path);
    if (out_p.has_parent_path()) fs::create_directories(out_p.parent_path());
    std::ofstream ofs(out_p, std::ios::binary | std::ios::trunc);
    if (!ofs) {
        std::cerr << "[BAYES-TDM] FAIL: cannot write " << out_json_path << "\n";
        return 1;
    }
    ofs << text;
    ofs.close();

    const auto g_hi = evaluate_cell(false, 2, true, true);
    const auto r_sub_pos = evaluate_cell(true, 0, true, true);
    std::printf("[BAYES-TDM] PASS cells=24 green_hi_stop_slor=%.4f amber_mid_stop_slor=%.4f amber_taper_slor=%.4f red_sub_pos_slor=%.4f zero_pii=PASS\n",
                g_hi.post_slor_prob, amber_stop.post_slor_prob, inv_logit(eta_taper_slor), r_sub_pos.post_slor_prob);
    return 0;
}
