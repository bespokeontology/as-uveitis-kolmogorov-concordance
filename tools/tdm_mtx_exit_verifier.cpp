// SPDX-License-Identifier: Apache-2.0
// bespoke ontology — Stage 10C Pure-C++17 TDM, MTX-PG Washout & D3+K2 Cofactor Gate Verifier
// Pure C++17 | Zero Python | Zero external dependencies | Zero network sockets | Full RELRO
//
// Evaluates:
//   1. IV Golimumab (FDA BLA 125433 Q8W, drug-tolerant TDM assay): 0.74 ug/mL FDA AS Week-8 steady-state mean,
//      ~9% FDA pop-PK methotrexate clearance shift (1.0 / 1.09), conservative 25% shift bound,
//      and <20 ng/mL drug-tolerant Anti-Golimumab Antibody gate (plus SC Adalimumab <12 AU/mL mode).
//   2. Intracellular erythrocyte MTX-polyglutamate first-order exponential elimination decay
//      (median t1/2(e) = 3.1 weeks, PMC8450605: 40.9% remaining at Week +4, 16.7% at Week +8)
//      contrasted against sub-therapeutic biologic interval-spacing hazard (16.89x ADA odds;
//      anterior uveitis flare OR = 4.92, PMC12467712; DREAM Registry N = 1,331 direct-stop parity).
//   3. Mucosal & mineral cofactors: IgA-verified celiac enteropathy screen (2.4x biologic clearance
//      confounder, PMC9034531) and Vitamin D3 + K2 (cholecalciferol + menaquinone-7 / MK-7) coupling
//      (TRPV6/calbindin intestinal calcium absorption paired with gamma-carboxylation of osteocalcin
//      and matrix Gla protein MGP for bone-matrix deposition).

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace bespoke_tdm {

struct GateInputs {
  std::string biologic{"golimumab_iv"};
  double trough_ug_ml{1.50};
  double ada_ng_ml{0.0};
  double ada_au_ml{0.0};
  double esr_mm_hr{3.0};
  double crp_mg_l{0.5};
  double vitd_ng_ml{23.0};
  double calcium_mg_dl{9.0};
  bool celiac_negative{true};
  bool hla_b27_pos{true};
};

struct GateEvaluation {
  bool tdm_gate_pass{false};
  bool systemic_quiescent{false};
  bool celiac_clear{false};
  bool vitd_d3_k2_indicated{false};
  double iv_as_mean_multiple{0.0};
  double projected_trough_pop_pk_ug_ml{0.0};
  double projected_trough_conserv_ug_ml{0.0};
  double mtx_pg_rem_wk4_pct{0.0};
  double mtx_pg_rem_wk8_pct{0.0};
  std::string markdown_report;
};

static constexpr double kFdaIvGolimumabAsMeanUgMl = 0.74;
static constexpr double kFdaPopPkMtxClearanceFactor = 1.09;
static constexpr double kConservClearanceRetention = 0.75;
static constexpr double kMtxPgHalfLifeWeeks = 3.1;

static double mtx_pg_remaining_pct(double weeks_after_stop) {
  const double k = std::log(2.0) / kMtxPgHalfLifeWeeks;
  return 100.0 * std::exp(-k * weeks_after_stop);
}

static GateEvaluation evaluate_gates(const GateInputs& in) {
  GateEvaluation ev{};
  ev.systemic_quiescent = (in.esr_mm_hr <= 15.0) && (in.crp_mg_l <= 3.0);
  ev.celiac_clear = in.celiac_negative;
  ev.vitd_d3_k2_indicated = (in.vitd_ng_ml < 30.0);
  ev.mtx_pg_rem_wk4_pct = mtx_pg_remaining_pct(4.0);
  ev.mtx_pg_rem_wk8_pct = mtx_pg_remaining_pct(8.0);

  std::ostringstream md;
  md << std::fixed << std::setprecision(2);
  md << "# Stage 10C Offline TDM, MTX-PG Washout & Cofactor Gate Receipt (v1.0.6)\n\n";

  if (in.biologic == "golimumab_iv") {
    ev.iv_as_mean_multiple = in.trough_ug_ml / kFdaIvGolimumabAsMeanUgMl;
    ev.projected_trough_pop_pk_ug_ml = in.trough_ug_ml / kFdaPopPkMtxClearanceFactor;
    ev.projected_trough_conserv_ug_ml = in.trough_ug_ml * kConservClearanceRetention;
    ev.tdm_gate_pass = (in.trough_ug_ml >= 1.0) && (in.ada_ng_ml < 20.0);

    md << "- **IV Golimumab (`FDA BLA 125433` Drug-Tolerant TDM) Gate**: " << (ev.tdm_gate_pass ? "PASSED" : "HOLD")
       << " — Free Week-8 trough = `" << in.trough_ug_ml << " ug/mL` (`" << ev.iv_as_mean_multiple
       << "x` FDA IV golimumab ankylosing spondylitis steady-state mean `0.74 ug/mL`), "
       << "drug-tolerant Anti-Golimumab Antibody `<20 ng/mL`.\n";
    md << "- **Off-Methotrexate Projected IV Trough**: `" << ev.projected_trough_pop_pk_ug_ml
       << " ug/mL` under FDA `~9%` population-PK clearance delta (`"
       << ev.projected_trough_conserv_ug_ml << " ug/mL` under conservative `25%` bound).\n";
  } else {
    ev.tdm_gate_pass = (in.trough_ug_ml >= 5.0) && (in.ada_au_ml < 12.0);
    md << "- **SC Adalimumab TDM Gate**: " << (ev.tdm_gate_pass ? "PASSED" : "HOLD")
       << " — Trough = `" << in.trough_ug_ml << " ug/mL`, ADA = `" << in.ada_au_ml << " AU/mL`.\n";
  }

  md << std::setprecision(1);
  md << "- **Built-In Cellular `MTX-PG` Washout (`PMC8450605`, `t1/2(e) = 3.1 wk`)**: "
     << "`" << ev.mtx_pg_rem_wk4_pct << "%` intracellular polyglutamates remaining at Week `+4` and `"
     << ev.mtx_pg_rem_wk8_pct << "%` at Week `+8` after direct cessation (matching `DREAM` Registry "
     << "`N = 1,331` direct-stop parity while uninterrupted `Q8W` IV biologic occupancy avoids the "
     << "`16.89x` biologic-spacing immunogenicity hazard in `PMC12467712`).\n";

  md << "- **Systemic & Mucosal Gates**: ESR `" << in.esr_mm_hr << " mm/hr`, CRP `" << in.crp_mg_l
     << " mg/L` (" << (ev.systemic_quiescent ? "quiescent" : "elevated") << "); "
     << "IgA-verified celiac mucosal screen: " << (ev.celiac_clear ? "negative (`PMC9034531` confounder excluded)" : "pending") << ".\n";

  if (ev.vitd_d3_k2_indicated) {
    md << "- **Mineral & VDR Cofactor (`25-OH Vitamin D = " << in.vitd_ng_ml
       << " ng/mL`, `Calcium = " << in.calcium_mg_dl << " mg/dL`)**: Below `30.0 ng/mL` sufficiency floor; "
       << "supports clinician-guided Vitamin D3 (`cholecalciferol`, upregulating intestinal `TRPV6`/calbindin calcium transport) "
       << "paired with Vitamin K2 (`menaquinone-7` / `MK-7`, gamma-carboxylating `osteocalcin` and `matrix Gla protein` "
       << "to direct absorbed calcium into growing bone matrix).\n";
  } else {
    md << "- **Mineral & VDR Cofactor**: `25-OH Vitamin D = " << in.vitd_ng_ml << " ng/mL` (`>=30.0 ng/mL` target met).\n";
  }

  ev.markdown_report = md.str();
  return ev;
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

  std::cout << "=== Stage 10C Pure-C++17 TDM & D3+K2 Cofactor Verifier Self-Test (10 Invariants) ===\n";

  GateInputs in{};
  in.biologic = "golimumab_iv";
  in.trough_ug_ml = 1.50;
  in.ada_ng_ml = 0.0;
  in.esr_mm_hr = 3.0;
  in.crp_mg_l = 0.5;
  in.vitd_ng_ml = 23.0;
  in.calcium_mg_dl = 9.0;
  in.celiac_negative = true;

  const GateEvaluation ev = evaluate_gates(in);
  check(" 1/10 IV Golimumab 1.50 ug/mL + <20 ng/mL ADA passes drug-tolerant TDM gate", ev.tdm_gate_pass);
  check(" 2/10 IV Golimumab 1.50 ug/mL equals 2.027x FDA AS mean (0.74 ug/mL)",
        std::fabs(ev.iv_as_mean_multiple - (1.50 / 0.74)) < 1e-9);
  check(" 3/10 Off-MTX FDA ~9% pop-PK projection equals 1.376147 ug/mL (>1.0 gate)",
        std::fabs(ev.projected_trough_pop_pk_ug_ml - (1.50 / 1.09)) < 1e-9 &&
        ev.projected_trough_pop_pk_ug_ml > 1.0);
  check(" 4/10 Off-MTX conservative 25% bound equals 1.125 ug/mL (>1.0 gate)",
        std::fabs(ev.projected_trough_conserv_ug_ml - 1.125) < 1e-9);
  check(" 5/10 MTX-PG remaining at Week +4 (t1/2=3.1 wk) is 40.88% +- 0.05%",
        std::fabs(ev.mtx_pg_rem_wk4_pct - 40.884) < 0.05);
  check(" 6/10 MTX-PG remaining at Week +8 (Infusion #4) is 16.71% +- 0.05%",
        std::fabs(ev.mtx_pg_rem_wk8_pct - 16.715) < 0.05);
  check(" 7/10 Systemic quiescence gate passes on ESR 3 / CRP 0.5", ev.systemic_quiescent);
  check(" 8/10 Celiac mucosal confounder gate passes", ev.celiac_clear);
  check(" 9/10 25-OH Vitamin D 23.0 ng/mL triggers D3 + K2 (MK-7) osteocalcin/MGP note",
        ev.vitd_d3_k2_indicated &&
        ev.markdown_report.find("menaquinone-7") != std::string::npos &&
        ev.markdown_report.find("osteocalcin") != std::string::npos);

  GateInputs hold_in = in;
  hold_in.trough_ug_ml = 0.45;
  hold_in.ada_ng_ml = 45.0;
  const GateEvaluation hold_ev = evaluate_gates(hold_in);
  check("10/10 Sub-therapeutic 0.45 ug/mL + positive ADA 45 ng/mL fails closed (HOLD)",
        !hold_ev.tdm_gate_pass);

  std::cout << "[TDM-MTX-VERIFIER-SELFTEST] " << passed << "/10 invariants PASSED\n";
  return (passed == 10) ? 0 : 1;
}

}  // namespace bespoke_tdm

int main(int argc, char** argv) {
  if (argc >= 2 && std::string(argv[1]) == "--self-test") {
    return bespoke_tdm::run_self_test();
  }
  bespoke_tdm::GateInputs in{};
  std::string out_md;
  for (int i = 1; i + 1 < argc; ++i) {
    const std::string f = argv[i];
    const std::string v = argv[i + 1];
    if (f == "--biologic") { in.biologic = v; ++i; }
    else if (f == "--trough-ug-ml") { in.trough_ug_ml = std::stod(v); ++i; }
    else if (f == "--ada-ng-ml") { in.ada_ng_ml = std::stod(v); ++i; }
    else if (f == "--ada-au-ml") { in.ada_au_ml = std::stod(v); ++i; }
    else if (f == "--esr-mm-hr") { in.esr_mm_hr = std::stod(v); ++i; }
    else if (f == "--crp-mg-l") { in.crp_mg_l = std::stod(v); ++i; }
    else if (f == "--vitd-ng-ml") { in.vitd_ng_ml = std::stod(v); ++i; }
    else if (f == "--calcium-mg-dl") { in.calcium_mg_dl = std::stod(v); ++i; }
    else if (f == "--celiac-negative") { in.celiac_negative = (v == "yes" || v == "true" || v == "1"); ++i; }
    else if (f == "--out-md") { out_md = v; ++i; }
  }
  const auto ev = bespoke_tdm::evaluate_gates(in);
  if (!out_md.empty()) {
    std::ofstream ofs(out_md, std::ios::binary | std::ios::trunc);
    if (!ofs.is_open()) return 1;
    ofs << ev.markdown_report;
    ofs.close();
  } else {
    std::cout << ev.markdown_report;
  }
  return 0;
}
