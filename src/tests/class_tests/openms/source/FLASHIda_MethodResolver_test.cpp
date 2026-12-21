// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIdaBridgeFunctions.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MethodResolver.h>

#include <nlohmann/json.hpp>

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The method resolver (MethodResolver.h): an authored method resolves to the complete method the C# host's
// ToCppJson wrote before the defaults moved into the engine. These sections pin its rules one at a time; the equality
// with the C# host over every committed method is MethodResolverParityTests (C#), which runs this code through the
// ResolveMethodConfig export.

using namespace OpenMS;
using json = nlohmann::json;

namespace
{
  json resolve(const std::string& authored) { return json::parse(FLASHIdaMethod::resolveMethodJson(authored)); }

  // The reason a method is refused, or "" when it resolves.
  std::string refusal(const std::string& authored)
  {
    try
    {
      FLASHIdaMethod::resolveMethodJson(authored);
      return "";
    }
    catch (const std::invalid_argument& e)
    {
      return e.what();
    }
  }

  bool contains(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }

  std::string readFile(const std::string& path)
  {
    std::ifstream in(path, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }
} // namespace

START_TEST(FLASHIda_MethodResolver, "$Id$")

/////////////////////////////////////////////////////////////

START_SECTION(a_complete_method_resolves_to_itself)
{
  // The schema reference is ToCppJson's output for a config with every key set; resolving it changes nothing, so a
  // host that sends the complete method (the C# host until now) gets exactly the method it sent.
  const std::string text = readFile("../../FlashIDA/test-data/config_schema_reference.json");
  TEST_EQUAL(text.empty(), false)
  const json full = json::parse(text);
  TEST_EQUAL(resolve(text) == full, true)
  const json empty = resolve("{}");
  TEST_EQUAL(resolve(empty.dump()) == empty, true)
}
END_SECTION

START_SECTION(an_empty_method_gets_the_defaults)
{
  const json r = resolve("{}");
  TEST_EQUAL(r["faims"]["cv_values"] == json::array({-50}), true)   // the engine's own fallback is FAIMS off
  TEST_EQUAL(r["faims"]["cv_precursor_threshold"].get<int>(), 15)
  TEST_REAL_SIMILAR(r["global"]["duration"].get<double>(), 90.0)
  TEST_EQUAL(r["deconvolution"]["tol"] == json::array({10, 10}), true)
  TEST_EQUAL(r["precursor_selection"]["targeting"].get<std::string>(), "none")
  TEST_EQUAL(r["precursor_selection"]["max_precursors"].get<int>(), 10)
  TEST_EQUAL(r["precursor_selection"]["charge_check"] == json(false), true)
  TEST_EQUAL(r["identification"].is_null(), true)   // no identification section: no MS2 is matched
  TEST_EQUAL(r["ms_settings"]["ms2"].is_null(), true)   // the engine refuses a method without ms2
  TEST_EQUAL(r["ms_settings"]["additional_ms2"].is_null(), true)
  TEST_EQUAL(r["quantification"]["conditions"].is_null(), true)
  TEST_EQUAL(r["scheduling"]["target_depth"].get<int>(), 2)
  TEST_EQUAL(resolve(R"({"faims":{"cv_values":[]}})")["faims"]["cv_values"] == json::array(), true)
}
END_SECTION

START_SECTION(a_scan_inherits_the_source_region_of_ms1)
{
  // ADR-0011: an MSn scan's rf_lens, source_cid and source_cid_scaling at 0 take the survey's
  const json r = resolve(R"({"ms_settings":{"ms1":{"rf_lens":60,"source_cid":5},
    "ms2":{"collision_energy":30},
    "ms2_rescue":[{"collision_energy":25},{"rf_lens":7}],
    "additional_ms2":{"x":{"collision_energy":20}},
    "window_scan":{"resolution":60000}}})");
  TEST_REAL_SIMILAR(r["ms_settings"]["ms2"]["rf_lens"].get<double>(), 60.0)
  TEST_REAL_SIMILAR(r["ms_settings"]["ms2"]["source_cid"].get<double>(), 5.0)
  TEST_REAL_SIMILAR(r["ms_settings"]["ms2_rescue"][0]["rf_lens"].get<double>(), 60.0)
  TEST_REAL_SIMILAR(r["ms_settings"]["ms2_rescue"][1]["rf_lens"].get<double>(), 7.0)
  TEST_REAL_SIMILAR(r["ms_settings"]["additional_ms2"]["x"]["rf_lens"].get<double>(), 60.0)
  TEST_REAL_SIMILAR(r["ms_settings"]["window_scan"]["rf_lens"].get<double>(), 60.0)
  // a scan block is built from zero, not from a default scan: its analyzer is "" until authored
  TEST_EQUAL(r["ms_settings"]["ms2"]["analyzer"].get<std::string>(), "")
  TEST_EQUAL(r["ms_settings"]["ms2"]["collision_energy"].get<int>(), 30)
}
END_SECTION

START_SECTION(enumerations_are_lower_cased)
{
  const json r = resolve(R"({"precursor_selection":{"targeting":"Inclusion","rank_by":"QSCORE",
    "exploration":{"metric":"MASS_COUNT"}},
    "identification":{"reference":{"sequence":"PEPTIDE"},"characterization":{"mode":"Coverage"}}})");
  TEST_EQUAL(r["precursor_selection"]["targeting"].get<std::string>(), "inclusion")
  TEST_EQUAL(r["precursor_selection"]["rank_by"].get<std::string>(), "qscore")
  TEST_EQUAL(r["precursor_selection"]["exploration"]["metric"].get<std::string>(), "mass_count")
  TEST_EQUAL(r["identification"]["characterization"]["mode"].get<std::string>(), "coverage")
}
END_SECTION

START_SECTION(metric_none_is_the_placeholder_block)
{
  // An exploration block whose metric is "none" (that spelling) keeps only monitor_ms1 of what was authored
  const json r = resolve(R"({"precursor_selection":{"exploration":{"metric":"none","ce_min":11,
    "kinetic_model":{"k2":{"HCD":1}},"monitor_ms1":{"enabled":true,"interval_ms":5}}}})");
  const json& e = r["precursor_selection"]["exploration"];
  TEST_EQUAL(e["metric"].get<std::string>(), "none")
  TEST_REAL_SIMILAR(e["ce_min"].get<double>(), 20.0)
  TEST_EQUAL(e["kinetic_model"].is_null(), true)
  TEST_EQUAL(e["monitor_ms1"]["enabled"].get<bool>(), true)
  TEST_REAL_SIMILAR(e["monitor_ms1"]["interval_ms"].get<double>(), 5.0)
  // any other metric keeps the block, a kinetic model included
  const json k = resolve(R"({"precursor_selection":{"exploration":{"metric":"raw_score","kinetic_model":{"k2":{"HCD":0.5}}}}})");
  TEST_REAL_SIMILAR(k["precursor_selection"]["exploration"]["kinetic_model"]["k2"]["HCD"].get<double>(), 0.5)
}
END_SECTION

START_SECTION(a_retired_key_is_refused_with_its_migration)
{
  TEST_EQUAL(contains(refusal(R"({"quantification":{"active":true}})"), "renamed to quantification.enabled"), true)
  TEST_EQUAL(contains(refusal(R"({"conditional_ms2":{}})"), "Tag-based targeting was retired (ADR-0061)"), true)
  TEST_EQUAL(contains(refusal(R"({"tagging":{}})"), "tagging (follow_up_scan, active, conditional_ms2) was removed"), true)
  TEST_EQUAL(contains(refusal(R"({"files":{"fasta":"x.fasta"}})"), "files.fasta was the tag-targeting database"), true)
  TEST_EQUAL(contains(refusal(R"({"files":{"ptm_list":"x"}})"), "files.ptm_list expanded tag-targeting hits"), true)
  TEST_EQUAL(contains(refusal(R"({"precursor_selection":{"tag_expansion":{}}})"), "tag_expansion bounded the tag-targeting PTM expansion"), true)
  TEST_EQUAL(contains(refusal(R"({"characterization":{}})"), "migrate_identification.py"), true)
  // every refusal names the keys first
  TEST_EQUAL(contains(refusal(R"({"tagging":{}})"), "Unknown config key(s) not in the FLASHIda schema: tagging."), true)
}
END_SECTION

START_SECTION(a_retired_key_is_refused_even_as_null)
{
  const std::string r = refusal(R"({"identification":{"reference":{"sequence":"PEPTIDE"},
    "characterization":{"mode":"coverage","yield_gate":{"model":null}}}})");
  TEST_EQUAL(contains(r, "identification.characterization.yield_gate.model is removed"), true)
  TEST_EQUAL(contains(refusal(R"({"tagging":null})"), "Unknown config key(s)"), true)
}
END_SECTION

START_SECTION(a_key_in_the_wrong_place_is_refused)
{
  TEST_EQUAL(contains(refusal(R"({"ms_settings":{"ms1":{"collision_energy":30}}})"), "ms_settings.ms1.collision_energy"), true)
  TEST_EQUAL(contains(refusal(R"({"ms_settings":{"window_scan":{"first_mass":300}}})"), "ms_settings.window_scan.first_mass"), true)
  TEST_EQUAL(contains(refusal(R"({"deconvolution":{"tol":{}}})"), "deconvolution.tol is a list, not an object"), true)
  TEST_EQUAL(contains(refusal(R"({"ms_settings":{"ms2_rescue":{"collision_energy":30}}})"), "ms_settings.ms2_rescue is a list"), true)
  TEST_EQUAL(contains(refusal(R"({"precursor_selection":{"charge_check":"yes"}})"), "charge_check must be true, false or a block"), true)
  TEST_EQUAL(contains(refusal(R"({"identification":{"window_scan":3}})"), "window_scan must be true, false or a block"), true)
  TEST_EQUAL(contains(refusal("[1,2]"), "must be a JSON object"), true)
  TEST_EQUAL(contains(refusal("{\"a\":"), "not valid JSON"), true)
  TEST_EQUAL(refusal(R"({"precursor_selection":{"max_precursors":"abc"}})").empty(), false)
  TEST_EQUAL(refusal(R"({"precursor_selection":{"max_precursors":3000000000}})").empty(), false)
}
END_SECTION

START_SECTION(values_are_read_as_the_host_reads_them)
{
  // strings for numbers and booleans; half to even into an integer; a non-object section is its default; the
  // legacy array form of a scan is a zero-filled scan; an authored null keeps the default
  const json r = resolve(R"({"precursor_selection":{"max_precursors":"5","strict_inclusion":"TRUE","min_charge_states":2.5,
    "max_charge_states":3.5,"exploration":true},
    "deconvolution":{"tol":[5,"6"],"min_charge":null},
    "ms_settings":{"ms2":{"collision_energy":27.5}},
    "global":"hello"})");
  TEST_EQUAL(r["precursor_selection"]["max_precursors"].get<int>(), 5)
  TEST_EQUAL(r["precursor_selection"]["strict_inclusion"].get<bool>(), true)
  TEST_EQUAL(r["precursor_selection"]["min_charge_states"].get<int>(), 2)
  TEST_EQUAL(r["precursor_selection"]["max_charge_states"].get<int>(), 4)
  TEST_EQUAL(r["precursor_selection"]["exploration"]["metric"].get<std::string>(), "none")
  TEST_EQUAL(r["deconvolution"]["tol"] == json::array({5, 6}), true)
  TEST_EQUAL(r["deconvolution"]["min_charge"].get<int>(), 4)
  TEST_EQUAL(r["ms_settings"]["ms2"]["collision_energy"].get<int>(), 28)
  TEST_REAL_SIMILAR(r["global"]["duration"].get<double>(), 90.0)
  const json legacy = resolve(R"({"ms_settings":{"ms2":[{"collision_energy":30}]}})");
  TEST_EQUAL(legacy["ms_settings"]["ms2"].is_object(), true)
  TEST_EQUAL(legacy["ms_settings"]["ms2"]["collision_energy"].get<int>(), 0)
  // true is a block at its defaults, false none
  TEST_REAL_SIMILAR(resolve(R"({"precursor_selection":{"charge_check":true}})")["precursor_selection"]["charge_check"]["min_score"].get<double>(), 0.3)
  TEST_EQUAL(resolve(R"({"precursor_selection":{"charge_check":false}})")["precursor_selection"]["charge_check"] == json(false), true)
}
END_SECTION

START_SECTION(log_dir_passes_through)
{
  TEST_EQUAL(resolve("{}")["runtime"]["log_dir"].get<std::string>(), "")   // "" opens no logs (ADR-0015)
  TEST_EQUAL(resolve(R"({"runtime":{"log_dir":"C:/runs/x"}})")["runtime"]["log_dir"].get<std::string>(), "C:/runs/x")
}
END_SECTION

START_SECTION(the_export_reports_size_and_refusal)
{
  const std::string expected = FLASHIdaMethod::resolveMethodJson("{}");
  char tiny[1] = {'x'};
  TEST_EQUAL(ResolveMethodConfig("{}", tiny, 1), -static_cast<int>(expected.size() + 1))
  std::vector<char> buffer(expected.size() + 1, 'x');
  TEST_EQUAL(ResolveMethodConfig("{}", buffer.data(), static_cast<int>(buffer.size())), static_cast<int>(expected.size()))
  TEST_EQUAL(std::string(buffer.data()), expected)
  std::vector<char> error(4096, 'x');
  TEST_EQUAL(ResolveMethodConfig(R"({"tagging":{}})", error.data(), static_cast<int>(error.size())), -1)
  TEST_EQUAL(contains(std::string(error.data()), "Unknown config key(s)"), true)
  TEST_EQUAL(ResolveMethodConfig("{", error.data(), 8), -1)   // the reason, cut to fit
  TEST_EQUAL(std::string(error.data()).size(), 7u)
}
END_SECTION

END_TEST
