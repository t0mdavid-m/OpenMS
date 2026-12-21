// Copyright (c) 2002-2026, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#pragma once

#include <string>

namespace OpenMS
{
  namespace FLASHIdaMethod
  {
    /**
     * @brief The method schema the resolver (MethodResolver.h) reads: every type of the authored method, its
     * members and their kinds, and each type's default instance (every member written, nulls included).
     *
     * Kinds: int | double | bool | string | double[] | List<string> | List<T> | Dict<V> | Nullable<T> | a type name.
     * A struct is replaced whole when authored (absent fields are zero); a class member authored as an object starts
     * from its type's default. "class_key" marks the classes the C# loader may build from an object.
     *
     * This is the method's single default source for every caller of the bridge (C# and Python). It was generated
     * once from the C# model (MethodConfig.cs) and is edited here by hand from now on; MethodResolverParityTests
     * (C#) fails on any drift between this table and the C# model. Split into pieces because MSVC caps one string
     * literal at 16 KB.
     */
    inline std::string methodSchemaJson()
    {
      static const char* const pieces[] = {
R"schema({
 "root": "MethodConfig",
 "types": {
  "MethodConfig": {
   "kind": "class", "class_key": false,
   "members": [
    {"key": "global", "type": "GlobalConfig"},
    {"key": "deconvolution", "type": "DeconvolutionConfig"},
    {"key": "precursor_selection", "type": "PrecursorSelectionConfig"},
    {"key": "identification", "type": "IdentificationConfig"},
    {"key": "quantification", "type": "QuantificationConfig"},
    {"key": "faims", "type": "FaimsConfig"},
    {"key": "ms_settings", "type": "MsSettingsConfig"},
    {"key": "scheduling", "type": "SchedulingConfig"},
    {"key": "files", "type": "FilesConfig"},
    {"key": "runtime", "type": "RuntimeConfig"}
   ],
   "default": {"global": {"method_name": "", "method_description": "", "duration": 90}, "deconvolution": {"score_threshold": -1, "tqscore_threshold": 0.9, "min_charge": 4, "max_charge": 50, "min_mass": 500, "max_mass": 50000, "tol": [10, 10], "ms3_min_cos": 0.5, "mass_offset_start_ppm": null}, "precursor_selection": {"rt_window": 180, "targeting": "none", "strict_inclusion": false, "tie_threshold": 0.1, "consider_all_charges": false, "charge_selection": "snr", "precursor_charges": "single", "snr_threshold": 1, "max_charge_states": 0, "min_charge_states": 1, "max_isolation_width": 0, "log_target_rt_window": true, "log_target_charges": "any", "charge_check": null, "rank_by": "qscore", "max_precursors": 10, "min_precursor_charge": 0, "additional_scans": [], "exploration": null}, "identification": null, "quantification": {"enabled": false, "scan": "ms2", "ms3_targets": 1, "sps_windows": 1, "reporter_mz_tol": 0.002, "fold_change_threshold": 1.4, "test": "fold_change", "p_value_threshold": 0.05, "empty_condition": "differential", "scan_normalize": true, "aggregate": "median", "min_usable_scans": 1, "labelling": "tmt6plex", "identify": "differential", "enriched_in": "either", "conditions": [], "correction_matrix": [], "channel_normalization": null}, "faims": {"cv_values": [-50], "max_cv_skip": 0, "cv_precursor_threshold": 15}, "ms_settings": {"ms1": {"analyzer": null, "first_mass": 0, "last_mass": 0, "resolution": 0, "agc_target": 0, "max_it": 0, "microscans": 0, "data_type": null, "scan_rate": null, "rf_lens": 0, "source_cid": 0, "source_cid_scaling": 0}, "ms2": null, "ms2_quant": null, "ms3_quant": null, "ms2_rescue": null, "ms3": null, "additional_ms2": null, "window_scan": null}, "scheduling": {"cycle_time": {"enabled": false, "value_ms": 60000}, "scan_timeout": {"enabled": false, "value_ms": 30000}, "agc_interval_seconds": 1, "target_depth": 2}, "files": {"target_logs": [], "inclusion_list": ""}, "runtime": {"log_dir": ""}}
  },
  "GlobalConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "method_name", "type": "string"},
    {"key": "method_description", "type": "string"},
    {"key": "duration", "type": "double"}
   ],
   "default": {"method_name": "", "method_description": "", "duration": 90}
  },
  "DeconvolutionConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "score_threshold", "type": "double"},
    {"key": "tqscore_threshold", "type": "double"},
    {"key": "min_charge", "type": "int"},
    {"key": "max_charge", "type": "int"},
    {"key": "min_mass", "type": "double"},
    {"key": "max_mass", "type": "double"},
    {"key": "tol", "type": "double[]"},
    {"key": "ms3_min_cos", "type": "double"},
    {"key": "mass_offset_start_ppm", "type": "MassOffsetStartConfig"}
   ],
   "default": {"score_threshold": -1, "tqscore_threshold": 0.9, "min_charge": 4, "max_charge": 50, "min_mass": 500, "max_mass": 50000, "tol": [10, 10], "ms3_min_cos": 0.5, "mass_offset_start_ppm": null}
  },
  "MassOffsetStartConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "ms2", "type": "Nullable<double>"},
    {"key": "ms3", "type": "Nullable<double>"}
   ],
   "default": {"ms2": null, "ms3": null}
  },
  "PrecursorSelectionConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "rt_window", "type": "double"},
    {"key": "targeting", "type": "string"},
    {"key": "strict_inclusion", "type": "bool"},
    {"key": "tie_threshold", "type": "double"},
    {"key": "consider_all_charges", "type": "bool"},
    {"key": "charge_selection", "type": "string"},
    {"key": "precursor_charges", "type": "string"},
    {"key": "snr_threshold", "type": "double"},
    {"key": "max_charge_states", "type": "int"},
    {"key": "min_charge_states", "type": "int"},
    {"key": "max_isolation_width", "type": "double"},
    {"key": "log_target_rt_window", "type": "bool"},
    {"key": "log_target_charges", "type": "string"},
    {"key": "charge_check", "type": "ChargeCheckConfig"},
    {"key": "rank_by", "type": "string"},
    {"key": "max_precursors", "type": "int"},
    {"key": "min_precursor_charge", "type": "int"},
    {"key": "additional_scans", "type": "List<string>"},
    {"key": "exploration", "type": "ExplorationBlockConfig"}
   ],
   "default": {"rt_window": 180, "targeting": "none", "strict_inclusion": false, "tie_threshold": 0.1, "consider_all_charges": false, "charge_selection": "snr", "precursor_charges": "single", "snr_threshold": 1, "max_charge_states": 0, "min_charge_states": 1, "max_isolation_width": 0, "log_target_rt_window": true, "log_target_charges": "any", "charge_check": null, "rank_by": "qscore", "max_precursors": 10, "min_precursor_charge": 0, "additional_scans": [], "exploration": null}
  },
  "ChargeCheckConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "min_score", "type": "double"},
    {"key": "max_dz", "type": "int"},
    {"key": "min_resolvability", "type": "double"}
   ],
   "default": {"min_score": 0.3, "max_dz": 3, "min_resolvability": 2.5}
  },
  "ExplorationBlockConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "metric", "type": "string"},
    {"key": "order", "type": "string"},
    {"key": "ce_min", "type": "double"},
    {"key": "ce_max", "type": "double"},
    {"key": "ce_step", "type": "double"},
    {"key": "overrides", "type": "Dict<string>"},
    {"key": "remaining_precursor_target", "type": "double"},
    {"key": "reaction_time_min", "type": "double"},
    {"key": "reaction_time_max", "type": "double"},
    {"key": "reaction_time_step", "type": "double"},
    {"key": "tolerance_ppm", "type": "double"},
    {"key": "activations", "type": "List<string>"},
    {"key": "monitor_ms1", "type": "MonitorMs1Config"},
    {"key": "kinetic_model", "type": "KineticModelConfig"}
   ],
   "default": {"metric": "none", "order": "ascending", "ce_min": 20, "ce_max": 40, "ce_step": 5, "overrides": null, "remaining_precursor_target": 0.1, "reaction_time_min": 0, "reaction_time_max": 0, "reaction_time_step": 1, "tolerance_ppm": 0, "activations": null, "monitor_ms1": {"enabled": false, "interval_ms": 30000}, "kinetic_model": null}
  },
  "MonitorMs1Config": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "enabled", "type": "bool"},
    {"key": "interval_ms", "type": "double"}
   ],
   "default": {"enabled": false, "interval_ms": 30000}
  },
  "KineticModelConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "k2", "type": "Dict<double>"}
   ],
   "default": {"k2": null}
  },
  "IdentificationConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "reference", "type": "ReferenceConfig"},
    {"key": "method", "type": "string"},
    {"key": "flashtnt", "type": "FlashTnTConfig"},
    {"key": "refine", "type": "RefineBlockConfig"},
    {"key": "search_threads", "type": "Nullable<int>"},
    {"key": "threshold", "type": "Nullable<double>"},
    {"key": "window_scan", "type": "WindowScanConfig"},
    {"key": "characterization", "type": "CharacterizationConfig"}
   ],
   "default": {"reference": {"fasta": null, "sequence": null}, "method": "flashtnt", "flashtnt": {"min_length": null, "max_length": null, "fixed_mod": null, "max_blind_mod_count": null, "max_mod_mass": null, "var_mod": null, "max_var_mod_count": null, "max_protein_hits": null, "gapped_tags": null, "terminal_ladders": null, "precursor_ladders": null, "skip_precursor_inference": null}, "refine": null, "search_threads": null, "threshold": null, "window_scan": null, "characterization": null}
  },
  "ReferenceConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "fasta", "type": "string"},
    {"key": "sequence", "type": "string"}
   ],
   "default": {"fasta": null, "sequence": null}
  },
  "FlashTnTConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "min_length", "type": "Nullable<int>"},
    {"key": "max_length", "type": "Nullable<int>"},
    {"key": "fixed_mod", "type": "List<string>"},
    {"key": "max_blind_mod_count", "type": "Nullable<int>"},
    {"key": "max_mod_mass", "type": "Nullable<double>"},
    {"key": "var_mod", "type": "List<string>"},
    {"key": "max_var_mod_count", "type": "Nullable<int>"},
    {"key": "max_protein_hits", "type": "Nullable<int>"},
    {"key": "gapped_tags", "type": "string"},
    {"key": "terminal_ladders", "type": "Nullable<bool>"},
    {"key": "precursor_ladders", "type": "Nullable<bool>"},
    {"key": "skip_precursor_inference", "type": "Nullable<bool>"}
   ],
   "default": {"min_length": null, "max_length": null, "fixed_mod": null, "max_blind_mod_count": null, "max_mod_mass": null, "var_mod": null, "max_var_mod_count": null, "max_protein_hits": null, "gapped_tags": null, "terminal_ladders": null, "precursor_ladders": null, "skip_precursor_inference": null}
  },
  "RefineBlockConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "fdr", "type": "double"},
    {"key": "shuffles", "type": "int"},
    {"key": "grid_da", "type": "double"},
    {"key": "max_shift_da", "type": "double"},
    {"key": "min_ions", "type": "int"},
    {"key": "max_levels", "type": "int"},
    {"key": "jump_penalty", "type": "int"}
   ],
   "default": {"fdr": 0.2, "shuffles": 300, "grid_da": 0.01, "max_shift_da": 700, "min_ions": 3, "max_levels": 20, "jump_penalty": 2}
  },
  "WindowScanConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "margin", "type": "double"}
   ],
   "default": {"margin": 0}
  },
  "CharacterizationConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "mode", "type": "string"},
    {"key": "max_targets", "type": "int"},
    {"key": "min_fragment_charge", "type": "int"},
    {"key": "fragment_charges", "type": "string"},
    {"key": "per_proteoform", "type": "bool"},
    {"key": "yield_gate", "type": "YieldGateConfig"},
    {"key": "proteins", "type": "List<string>"},
    {"key": "order", "type": "string"},
    {"key": "exploration", "type": "ExplorationBlockConfig"},
    {"key": "min_target_mass", "type": "double"}
   ],
   "default": {"mode": null, "max_targets": 3, "min_fragment_charge": 0, "fragment_charges": "single", "per_proteoform": false, "yield_gate": null, "proteins": null, "order": "ranked", "exploration": null, "min_target_mass": 0}
  },
  "YieldGateConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "thresholds", "type": "double[]"},
    {"key": "live_calibration", "type": "bool"}
   ],
   "default": {"thresholds": null, "live_calibration": true}
  },
  "QuantificationConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "enabled", "type": "bool"},
    {"key": "scan", "type": "string"},
    {"key": "ms3_targets", "type": "int"},
    {"key": "sps_windows", "type": "int"},
    {"key": "reporter_mz_tol", "type": "double"},
    {"key": "fold_change_threshold", "type": "double"},
    {"key": "test", "type": "string"},
    {"key": "p_value_threshold", "type": "double"},
    {"key": "empty_condition", "type": "string"},
    {"key": "scan_normalize", "type": "bool"},
    {"key": "aggregate", "type": "string"},
    {"key": "min_usable_scans", "type": "int"},
    {"key": "labelling", "type": "string"},
    {"key": "identify", "type": "string"},
    {"key": "enriched_in", "type": "string"},
    {"key": "conditions", "type": "List<QuantConditionConfig>"},
    {"key": "correction_matrix", "type": "List<string>"},
    {"key": "channel_normalization", "type": "Dict<double>"}
   ],
   "default": {"enabled": false, "scan": "ms2", "ms3_targets": 1, "sps_windows": 1, "reporter_mz_tol": 0.002, "fold_change_threshold": 1.4, "test": "fold_change", "p_value_threshold": 0.05, "empty_condition": "differential", "scan_normalize": true, "aggregate": "median", "min_usable_scans": 1, "labelling": "tmt6plex", "identify": "differential", "enriched_in": "either", "conditions": [], "correction_matrix": [], "channel_normalization": null}
  },
  "QuantConditionConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "name", "type": "string"},
    {"key": "channels", "type": "List<string>"}
   ],
   "default": {"name": "", "channels": []}
  },
  "FaimsConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "cv_values", "type": "double[]"},
    {"key": "max_cv_skip", "type": "int"},
    {"key": "cv_precursor_threshold", "type": "int"}
   ],
   "default": {"cv_values": [-50], "max_cv_skip": 0, "cv_precursor_threshold": 15}
  },
  "MsSettingsConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "ms1", "type": "MS1Parameters"},
    {"key": "ms2", "type": "Nullable<MS2Parameters>"},
    {"key": "ms2_quant", "type": "Nullable<MS2Parameters>"},
    {"key": "ms3_quant", "type": "Nullable<MS3Parameters>"},
    {"key": "ms2_rescue", "type": "List<MS2Parameters>"},
    {"key": "ms3", "type": "Nullable<MS3Parameters>"},
    {"key": "additional_ms2", "type": "Dict<MS2Parameters>"},
    {"key": "window_scan", "type": "Nullable<WindowScanParameters>"}
   ],
)schema",
R"schema(   "default": {"ms1": {"analyzer": null, "first_mass": 0, "last_mass": 0, "resolution": 0, "agc_target": 0, "max_it": 0, "microscans": 0, "data_type": null, "scan_rate": null, "rf_lens": 0, "source_cid": 0, "source_cid_scaling": 0}, "ms2": null, "ms2_quant": null, "ms3_quant": null, "ms2_rescue": null, "ms3": null, "additional_ms2": null, "window_scan": null}
  },
  "MS1Parameters": {
   "kind": "struct", "class_key": false,
   "members": [
    {"key": "analyzer", "type": "string"},
    {"key": "first_mass", "type": "double"},
    {"key": "last_mass", "type": "double"},
    {"key": "resolution", "type": "int"},
    {"key": "agc_target", "type": "int"},
    {"key": "max_it", "type": "double"},
    {"key": "microscans", "type": "int"},
    {"key": "data_type", "type": "string"},
    {"key": "scan_rate", "type": "string"},
    {"key": "rf_lens", "type": "double"},
    {"key": "source_cid", "type": "double"},
    {"key": "source_cid_scaling", "type": "double"}
   ],
   "default": {"analyzer": null, "first_mass": 0, "last_mass": 0, "resolution": 0, "agc_target": 0, "max_it": 0, "microscans": 0, "data_type": null, "scan_rate": null, "rf_lens": 0, "source_cid": 0, "source_cid_scaling": 0}
  },
  "MS2Parameters": {
   "kind": "struct", "class_key": false,
   "members": [
    {"key": "analyzer", "type": "string"},
    {"key": "first_mass", "type": "double"},
    {"key": "last_mass", "type": "double"},
    {"key": "resolution", "type": "int"},
    {"key": "agc_target", "type": "int"},
    {"key": "max_it", "type": "double"},
    {"key": "microscans", "type": "int"},
    {"key": "data_type", "type": "string"},
    {"key": "scan_rate", "type": "string"},
    {"key": "activation", "type": "string"},
    {"key": "reaction_time", "type": "double"},
    {"key": "reagent_max_it", "type": "double"},
    {"key": "reagent_agc_target", "type": "int"},
    {"key": "collision_energy", "type": "int"},
    {"key": "rf_lens", "type": "double"},
    {"key": "source_cid", "type": "double"},
    {"key": "source_cid_scaling", "type": "double"}
   ],
   "default": {"analyzer": null, "first_mass": 0, "last_mass": 0, "resolution": 0, "agc_target": 0, "max_it": 0, "microscans": 0, "data_type": null, "scan_rate": null, "activation": null, "reaction_time": 0, "reagent_max_it": 0, "reagent_agc_target": 0, "collision_energy": 0, "rf_lens": 0, "source_cid": 0, "source_cid_scaling": 0}
  },
  "MS3Parameters": {
   "kind": "struct", "class_key": false,
   "members": [
    {"key": "analyzer", "type": "string"},
    {"key": "first_mass", "type": "double"},
    {"key": "last_mass", "type": "double"},
    {"key": "resolution", "type": "int"},
    {"key": "agc_target", "type": "int"},
    {"key": "max_it", "type": "double"},
    {"key": "microscans", "type": "int"},
    {"key": "data_type", "type": "string"},
    {"key": "scan_rate", "type": "string"},
    {"key": "activation", "type": "string"},
    {"key": "reaction_time", "type": "double"},
    {"key": "reagent_max_it", "type": "double"},
    {"key": "reagent_agc_target", "type": "int"},
    {"key": "collision_energy", "type": "int"},
    {"key": "rf_lens", "type": "double"},
    {"key": "source_cid", "type": "double"},
    {"key": "source_cid_scaling", "type": "double"}
   ],
   "default": {"analyzer": null, "first_mass": 0, "last_mass": 0, "resolution": 0, "agc_target": 0, "max_it": 0, "microscans": 0, "data_type": null, "scan_rate": null, "activation": null, "reaction_time": 0, "reagent_max_it": 0, "reagent_agc_target": 0, "collision_energy": 0, "rf_lens": 0, "source_cid": 0, "source_cid_scaling": 0}
  },
  "WindowScanParameters": {
   "kind": "struct", "class_key": false,
   "members": [
    {"key": "analyzer", "type": "string"},
    {"key": "resolution", "type": "int"},
    {"key": "agc_target", "type": "int"},
    {"key": "max_it", "type": "double"},
    {"key": "microscans", "type": "int"},
    {"key": "data_type", "type": "string"},
    {"key": "scan_rate", "type": "string"},
    {"key": "rf_lens", "type": "double"},
    {"key": "source_cid", "type": "double"},
    {"key": "source_cid_scaling", "type": "double"}
   ],
   "default": {"analyzer": null, "resolution": 0, "agc_target": 0, "max_it": 0, "microscans": 0, "data_type": null, "scan_rate": null, "rf_lens": 0, "source_cid": 0, "source_cid_scaling": 0}
  },
  "SchedulingConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "cycle_time", "type": "CycleTimeConfig"},
    {"key": "scan_timeout", "type": "ScanTimeoutConfig"},
    {"key": "agc_interval_seconds", "type": "double"},
    {"key": "target_depth", "type": "int"}
   ],
   "default": {"cycle_time": {"enabled": false, "value_ms": 60000}, "scan_timeout": {"enabled": false, "value_ms": 30000}, "agc_interval_seconds": 1, "target_depth": 2}
  },
  "CycleTimeConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "enabled", "type": "bool"},
    {"key": "value_ms", "type": "double"}
   ],
   "default": {"enabled": false, "value_ms": 60000}
  },
  "ScanTimeoutConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "enabled", "type": "bool"},
    {"key": "value_ms", "type": "double"}
   ],
   "default": {"enabled": false, "value_ms": 30000}
  },
  "FilesConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "target_logs", "type": "List<string>"},
    {"key": "inclusion_list", "type": "string"}
   ],
   "default": {"target_logs": [], "inclusion_list": ""}
  },
  "RuntimeConfig": {
   "kind": "class", "class_key": true,
   "members": [
    {"key": "log_dir", "type": "string"}
   ],
   "default": {"log_dir": ""}
  }
 }
}
)schema",
      };
      std::string s;
      for (const char* p : pieces) s += p;
      return s;
    }
  } // namespace FLASHIdaMethod
} // namespace OpenMS
