// Copyright (c) 2002-2026, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MethodResolver.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MethodSchema.h>

#include <nlohmann/json.hpp>

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Each step below mirrors one site of the C# host as it was when the defaults moved here (FlashIDA
// src/Flash/IDA/MethodConfigSerializer.cs: the loader; src/Flash/MethodParameters.cs: ToCppJson and its helpers).
// The comments name the C# function a block mirrors. Behaviour, not code, is what must stay equal:
// MethodResolverParityTests compares this resolver with the C# host over every committed method.

namespace OpenMS
{
  namespace FLASHIdaMethod
  {
    namespace
    {
      using ojson = nlohmann::ordered_json;

      // ---------------------------------------------------------------- schema

      struct Kind
      {
        enum Tag { Int, Double, Bool, String, DoubleArray, StringList, ListOf, DictOf, NullableOf, Named };
        Tag tag = Named;
        std::string name;              // Named: the type name
        std::shared_ptr<Kind> inner;   // ListOf, DictOf, NullableOf
      };
      using KindPtr = std::shared_ptr<Kind>;

      struct Member
      {
        std::string key;
        KindPtr kind;
      };

      struct TypeInfo
      {
        bool is_struct = false;
        bool class_key = false;
        std::vector<Member> members;
        ojson def;
      };

      struct Schema
      {
        std::string root;
        std::map<std::string, TypeInfo> types;
      };

      KindPtr parseKind(const std::string& s)
      {
        auto k = std::make_shared<Kind>();
        auto between = [&s](const std::string& prefix) { return s.substr(prefix.size(), s.size() - prefix.size() - 1); };
        if (s == "int") k->tag = Kind::Int;
        else if (s == "double") k->tag = Kind::Double;
        else if (s == "bool") k->tag = Kind::Bool;
        else if (s == "string") k->tag = Kind::String;
        else if (s == "double[]") k->tag = Kind::DoubleArray;
        else if (s == "List<string>") k->tag = Kind::StringList;
        else if (s.rfind("Nullable<", 0) == 0) { k->tag = Kind::NullableOf; k->inner = parseKind(between("Nullable<")); }
        else if (s.rfind("List<", 0) == 0) { k->tag = Kind::ListOf; k->inner = parseKind(between("List<")); }
        else if (s.rfind("Dict<", 0) == 0) { k->tag = Kind::DictOf; k->inner = parseKind(between("Dict<")); }
        else { k->tag = Kind::Named; k->name = s; }
        return k;
      }

      Schema loadSchema()
      {
        const ojson doc = ojson::parse(methodSchemaJson());
        Schema s;
        s.root = doc.at("root").get<std::string>();
        for (const auto& [name, t] : doc.at("types").items())
        {
          TypeInfo info;
          info.is_struct = t.at("kind").get<std::string>() == "struct";
          info.class_key = t.at("class_key").get<bool>();
          for (const auto& m : t.at("members")) info.members.push_back({m.at("key").get<std::string>(), parseKind(m.at("type").get<std::string>())});
          info.def = t.at("default");
          s.types.emplace(name, std::move(info));
        }
        return s;
      }

      const Schema& schema()
      {
        static const Schema s = loadSchema();
        return s;
      }

      const TypeInfo& typeOf(const std::string& name)
      {
        auto it = schema().types.find(name);
        if (it == schema().types.end()) throw std::logic_error("MethodSchema.h has no type " + name);
        return it->second;
      }

      const Kind* unwrapNullable(const Kind* k) { return k->tag == Kind::NullableOf ? k->inner.get() : k; }

      // C# Type.IsValueType: numbers, bool, Nullable<T> and structs.
      bool isValueType(const Kind* k)
      {
        switch (k->tag)
        {
          case Kind::Int:
          case Kind::Double:
          case Kind::Bool:
          case Kind::NullableOf: return true;
          case Kind::Named: return typeOf(k->name).is_struct;
          default: return false;
        }
      }

      // MethodConfigSerializer.GetElementType: the element kind of an array or a List<T>, else null.
      const Kind* elementOf(const Kind* k)
      {
        static const Kind doubleKind = [] { Kind d; d.tag = Kind::Double; return d; }();
        static const Kind stringKind = [] { Kind d; d.tag = Kind::String; return d; }();
        switch (k->tag)
        {
          case Kind::DoubleArray: return &doubleKind;
          case Kind::StringList: return &stringKind;
          case Kind::ListOf: return k->inner.get();
          default: return nullptr;
        }
      }

      // ---------------------------------------------------------------- MethodConfigSerializer.ValidateNoUnknownKeys

      const std::map<std::string, std::string>& retiredKeyHints()
      {
        static const std::string yieldGatePath = "identification.characterization.yield_gate.";
        static const std::string retiredYieldGate =
          "The MS3 send gate (ADR-0082) has one model (W8), decides every MS3 when it is sent and is always applied. Write "
          "\"thresholds\": [t0, t1, ...] (the i-th MS3 a proteoform sends needs W_live >= t[i]; coverage [0.0, 0.4, 0.4], "
          "ambiguity [0.0, 0.7]) and, optionally, \"live_calibration\" (default true); delete the old keys. The quantification "
          "('Q') MS3 is ungated.";
        static const std::string migrateIdentification =
          "FlashIDA/test-scripts/migrate_identification.py rewrites a method file or folder (it also strips the tag-targeting keys).";
        static const std::string retiredTagTargeting =
          "Tag-based targeting was retired (ADR-0061): it existed only because nothing could search a proteome in real time, and "
          "real-time identification replaces it. Delete the key; FlashIDA/test-scripts/retire_tag_targeting.py strips all five "
          "retired keys from a method file or folder.";
        static const std::map<std::string, std::string> hints = {
          {"precursor_selection.charge_based_exclusion",
           "precursor_selection.charge_based_exclusion was removed (ADR-0021). It keyed exclusion per (mass, charge), and as a side "
           "effect it was the only thing that made precursor_charges: \"separate\" fan out. To acquire several charge states of one "
           "species, ask for it directly: precursor_charges: \"separate\" (one MS2 per charge state) or \"multiplexed\" (one MS2 "
           "co-isolating them). Exclusion is now always mass-keyed; re-selecting one mass at a different charge on a LATER survey has "
           "no replacement."},
          {"quantification.follow_up_scan",
           "quantification.follow_up_scan was removed (ADR-0038). It named the scan a differential verdict BOUGHT -- which the "
           "engine then never measured -- while the scan it DID measure was the base MS2, whose activation could not release the "
           "reporter ion. The two roles are now explicit slots: ms_settings.ms2_quant is the quantification scan (rostered once per "
           "precursor, and the only scan measured), and ms_settings.ms2 is the identification scan a differential verdict buys. Move "
           "the block you referenced here into ms_settings.ms2_quant."},
          {"quantification.only_one_condition",
           "quantification.only_one_condition was removed (ADR-0038). It was never reachable -- no emit DTO ever carried it, so the "
           "C++ branch behind it could not run. What a condition whose channels are ALL empty means is now authored as "
           "quantification.empty_condition: \"differential\" (the default) or \"incomplete\" (ADR-0056). Delete the key."},
          {"quantification.active", "quantification.active was renamed to quantification.enabled."},
          {"precursor_selection.reselect_charges",
           "precursor_selection.reselect_charges is retired: every survey now re-plans the waiting work of its CV (ADR-0060). "
           "Delete the key."},
          {"conditional_ms2", "conditional_ms2 was removed with the conditional ('C') follow-up MS2. " + retiredTagTargeting},
          {"tagging", "tagging (follow_up_scan, active, conditional_ms2) was removed with the conditional ('C') follow-up MS2. " + retiredTagTargeting},
          {"files.fasta", "files.fasta was the tag-targeting database. " + retiredTagTargeting},
          {"files.ptm_list", "files.ptm_list expanded tag-targeting hits into inclusion masses. " + retiredTagTargeting},
          {"precursor_selection.tag_expansion", "precursor_selection.tag_expansion bounded the tag-targeting PTM expansion. " + retiredTagTargeting},
          {"characterization",
           "characterization moved into the identification section (ADR-0061): protein_sequence -> identification.reference.sequence, "
           "method and refine -> identification.method and identification.refine, and mode with the MS3 keys -> "
           "identification.characterization. mode \"off\" is gone: no characterization block means no MS3, and no identification "
           "section means no MS2 is matched. " + migrateIdentification},
          {"flashtnt", "flashtnt moved to identification.flashtnt (ADR-0061), with the same keys and defaults. " + migrateIdentification},
          {"identification.characterization.protein_sequence",
           "identification.characterization.protein_sequence moved to identification.reference.sequence (ADR-0061)."},
          {"identification.characterization.method", "identification.characterization.method moved to identification.method (ADR-0061)."},
          {"identification.characterization.refine", "identification.characterization.refine moved to identification.refine (ADR-0061)."},
          {"identification.flashtnt.allow_gap",
           "identification.flashtnt.allow_gap is retired: FLASHTnT no longer has mass gaps in sequence tags (its gapped tags, "
           "identification.flashtnt.gapped_tags, search gaps of any length). Delete the key; " + migrateIdentification},
          {"identification.flashtnt.max_aa_in_gap",
           "identification.flashtnt.max_aa_in_gap is retired with allow_gap: FLASHTnT no longer has mass gaps in sequence tags. "
           "Delete the key; " + migrateIdentification},
          {yieldGatePath + "model", yieldGatePath + "model is removed. " + retiredYieldGate},
          {yieldGatePath + "threshold", yieldGatePath + "threshold is removed. " + retiredYieldGate},
          {yieldGatePath + "apply", yieldGatePath + "apply is removed: the send gate is always applied (no shadow mode). " + retiredYieldGate},
          {yieldGatePath + "rank_by", yieldGatePath + "rank_by is removed: every planner walks by intensity again. " + retiredYieldGate},
          {yieldGatePath + "intercept", yieldGatePath + "intercept is removed with the predicted bond yield. " + retiredYieldGate},
          {yieldGatePath + "fragment_intensity", yieldGatePath + "fragment_intensity is removed with the predicted bond yield. " + retiredYieldGate},
          {yieldGatePath + "precursor_intensity", yieldGatePath + "precursor_intensity is removed with the predicted bond yield. " + retiredYieldGate},
          {yieldGatePath + "precursor_charge", yieldGatePath + "precursor_charge is removed with the predicted bond yield. " + retiredYieldGate},
          {yieldGatePath + "mass_ratio", yieldGatePath + "mass_ratio is removed with the predicted bond yield. " + retiredYieldGate},
          {yieldGatePath + "fragment_iso_cos", yieldGatePath + "fragment_iso_cos is removed with the predicted bond yield. " + retiredYieldGate},
          {"quantification.ms3_yield_gate",
           "quantification.ms3_yield_gate is removed (ADR-0082): the quantification ('Q') MS3 is ungated, and an SPS window needs "
           "window SNR > 1 only. Delete the block."},
        };
        return hints;
      }

      // CollectUnknownKeys: a key is checked by its presence, whatever its value (a retired key is refused even as null).
      void collectUnknownKeys(const ojson& node, const Kind* kind, const std::string& path, std::vector<std::string>& problems)
      {
        kind = unwrapNullable(kind);
        if (node.is_array())
        {
          if (const Kind* elem = elementOf(kind))
            for (std::size_t i = 0; i < node.size(); ++i) collectUnknownKeys(node[i], elem, path + "[" + std::to_string(i) + "]", problems);
          return; // an array where the model holds no list (the legacy "ms2": [ ... ]) passes: ConvertValue reads it as a default
        }
        if (!node.is_object()) return;
        if (elementOf(kind) != nullptr)
        {
          problems.push_back(path + " is a list, not an object: wrap the object in [ ] (ADR-0070)");
          return;
        }
        if (kind->tag == Kind::DictOf)
        {
          for (const auto& [key, value] : node.items()) collectUnknownKeys(value, kind->inner.get(), path + "." + key, problems);
          return;
        }
        const std::vector<Member>* allowed = (kind->tag == Kind::Named) ? &typeOf(kind->name).members : nullptr;
        for (const auto& [key, value] : node.items())
        {
          const Member* m = nullptr;
          if (allowed != nullptr)
            for (const auto& candidate : *allowed)
              if (candidate.key == key) { m = &candidate; break; }
          if (m == nullptr) { problems.push_back(path + "." + key); continue; }
          collectUnknownKeys(value, m->kind.get(), path + "." + key, problems);
        }
      }

      void validateNoUnknownKeys(const ojson& raw)
      {
        std::vector<std::string> problems;
        const TypeInfo& root = typeOf(schema().root);
        for (const auto& [key, value] : raw.items())
        {
          const Member* m = nullptr;
          for (const auto& candidate : root.members)
            if (candidate.key == key) { m = &candidate; break; }
          if (m == nullptr) { problems.push_back(key); continue; }
          collectUnknownKeys(value, m->kind.get(), key, problems);
        }
        if (problems.empty()) return;
        std::string message = "Unknown config key(s) not in the FLASHIda schema: ";
        for (std::size_t i = 0; i < problems.size(); ++i) message += (i ? ", " : "") + problems[i];
        message += ". Keys are case-sensitive snake_case; see FlashIDA/test-data/config_schema_reference.json.";
        for (const auto& p : problems)
        {
          auto it = retiredKeyHints().find(p);
          if (it != retiredKeyHints().end()) message += "\n  " + it->second;
        }
        throw std::invalid_argument(message);
      }

      // ---------------------------------------------------------------- System.Convert, as the C# loader calls it

      // JavaScriptSerializer reads an integer literal as Int32 (else Int64) and any other number as Decimal; Convert then
      // narrows. Decimal-to-double is correctly rounded, so a JSON number reads here exactly as it does in C#.
      std::string trimmed(const std::string& s)
      {
        std::size_t b = 0, e = s.size();
        while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
        while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
        return s.substr(b, e - b);
      }

      [[noreturn]] void invalidCast(const std::string& path, const char* target)
      {
        throw std::invalid_argument("Config: " + path + " cannot be read as " + target + ".");
      }

      double toDouble(const ojson& v, const std::string& path)
      {
        if (v.is_null()) return 0.0; // Convert.ToDouble(null)
        if (v.is_number()) return v.get<double>();
        if (v.is_boolean()) return v.get<bool>() ? 1.0 : 0.0;
        if (v.is_string())
        {
          // Double.Parse: NumberStyles.Float | AllowThousands, en-US (the culture the host runs in)
          std::string s;
          for (char c : trimmed(v.get<std::string>())) if (c != ',') s += c;
          char* end = nullptr;
          const double d = s.empty() ? 0.0 : std::strtod(s.c_str(), &end);
          if (s.empty() || end != s.c_str() + s.size() || std::isnan(d) || std::isinf(d)) invalidCast(path, "a number");
          return d;
        }
        invalidCast(path, "a number");
      }

      int checkedInt(double d, const std::string& path)
      {
        if (!(d >= static_cast<double>(std::numeric_limits<std::int32_t>::min()) - 0.5 &&
              d < static_cast<double>(std::numeric_limits<std::int32_t>::max()) + 0.5))
          throw std::invalid_argument("Config: " + path + " is out of range for an integer.");
        const double r = std::nearbyint(d); // Convert.ToInt32 rounds half to even, as nearbyint does in the default mode
        return static_cast<int>(r);
      }

      int toInt(const ojson& v, const std::string& path)
      {
        if (v.is_null()) return 0;
        if (v.is_number_integer() || v.is_number_unsigned())
        {
          if (v.is_number_unsigned() && v.get<std::uint64_t>() > static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max()))
            throw std::invalid_argument("Config: " + path + " is out of range for an integer.");
          const std::int64_t i = v.get<std::int64_t>();
          if (i < std::numeric_limits<std::int32_t>::min() || i > std::numeric_limits<std::int32_t>::max())
            throw std::invalid_argument("Config: " + path + " is out of range for an integer.");
          return static_cast<int>(i);
        }
        if (v.is_number_float()) return checkedInt(v.get<double>(), path);
        if (v.is_boolean()) return v.get<bool>() ? 1 : 0;
        if (v.is_string())
        {
          // Int32.Parse: NumberStyles.Integer (surrounding white space, a leading sign, digits only)
          const std::string s = trimmed(v.get<std::string>());
          std::size_t i = (!s.empty() && (s[0] == '+' || s[0] == '-')) ? 1 : 0;
          if (i == s.size()) invalidCast(path, "an integer");
          for (std::size_t j = i; j < s.size(); ++j)
            if (!std::isdigit(static_cast<unsigned char>(s[j]))) invalidCast(path, "an integer");
          errno = 0;
          const long long parsed = std::strtoll(s.c_str(), nullptr, 10);
          if (errno != 0 || parsed < std::numeric_limits<std::int32_t>::min() || parsed > std::numeric_limits<std::int32_t>::max())
            throw std::invalid_argument("Config: " + path + " is out of range for an integer.");
          return static_cast<int>(parsed);
        }
        invalidCast(path, "an integer");
      }

      bool toBool(const ojson& v, const std::string& path)
      {
        if (v.is_null()) return false;
        if (v.is_boolean()) return v.get<bool>();
        if (v.is_number()) return v.get<double>() != 0.0;
        if (v.is_string())
        {
          // Boolean.Parse: "true" or "false", any case, surrounding white space allowed
          std::string s = trimmed(v.get<std::string>());
          for (auto& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
          if (s == "true") return true;
          if (s == "false") return false;
        }
        invalidCast(path, "true or false");
      }

      // Object.ToString of the value JavaScriptSerializer produced.
      std::string toStringValue(const ojson& v)
      {
        if (v.is_string()) return v.get<std::string>();
        if (v.is_boolean()) return v.get<bool>() ? "True" : "False";
        if (v.is_number_integer()) return std::to_string(v.get<std::int64_t>());
        if (v.is_number_unsigned()) return std::to_string(v.get<std::uint64_t>());
        if (v.is_number_float()) return v.dump(); // a Decimal's text (C# keeps the authored trailing zeros; this does not)
        if (v.is_object()) return "System.Collections.Generic.Dictionary`2[System.String,System.Object]";
        if (v.is_array()) return "System.Collections.ArrayList";
        return "";
      }

      // ---------------------------------------------------------------- MethodConfigSerializer.Deserialize

      ojson convertValue(const ojson& raw, const Kind* kind, const std::string& path);

      // PopulateStruct: a struct authored as an object starts from zero, not from its parent's default.
      ojson populateStruct(const std::string& typeName, const ojson& dict, const std::string& path)
      {
        const TypeInfo& t = typeOf(typeName);
        ojson out = t.def;
        for (const auto& m : t.members)
        {
          if (!dict.contains(m.key)) continue;
          const ojson& raw = dict.at(m.key);
          if (raw.is_null()) continue;
          const std::string p = path + "." + m.key;
          switch (m.kind->tag)
          {
            case Kind::String: out[m.key] = toStringValue(raw); break;
            case Kind::Double: out[m.key] = toDouble(raw, p); break;
            case Kind::Int: out[m.key] = toInt(raw, p); break;
            case Kind::Bool: out[m.key] = toBool(raw, p); break;
            default: invalidCast(p, "a scan parameter");
          }
        }
        return out;
      }

      // PopulateObject: a member authored as null is cleared when it is a reference type and keeps its default when it is
      // a value type (a number, a bool, a Nullable or a struct).
      void populateObject(ojson& target, const std::string& typeName, const ojson* dict, const std::string& path)
      {
        if (dict == nullptr) return;
        for (const auto& m : typeOf(typeName).members)
        {
          if (!dict->contains(m.key)) continue;
          const ojson& raw = dict->at(m.key);
          if (raw.is_null())
          {
            if (!isValueType(m.kind.get())) target[m.key] = nullptr;
            continue;
          }
          target[m.key] = convertValue(raw, m.kind.get(), path + "." + m.key);
        }
      }

      ojson convertValue(const ojson& raw, const Kind* kind, const std::string& path)
      {
        if (raw.is_null())
        {
          if (!isValueType(kind) || kind->tag == Kind::NullableOf) return nullptr;
          switch (kind->tag)
          {
            case Kind::Int: return 0;
            case Kind::Double: return 0.0;
            case Kind::Bool: return false;
            default: return typeOf(kind->name).def; // a struct: zero
          }
        }
        switch (kind->tag)
        {
          case Kind::NullableOf: return convertValue(raw, kind->inner.get(), path);
          case Kind::DoubleArray:
          {
            ojson arr = ojson::array();
            if (raw.is_array())
              for (std::size_t i = 0; i < raw.size(); ++i) arr.push_back(toDouble(raw[i], path + "[" + std::to_string(i) + "]"));
            return arr;
          }
          case Kind::StringList:
          {
            ojson arr = ojson::array();
            if (raw.is_array())
              for (const auto& item : raw) arr.push_back(item.is_null() ? std::string() : toStringValue(item));
            return arr;
          }
          case Kind::ListOf:
          {
            ojson arr = ojson::array();
            const Kind* elem = kind->inner.get();
            if (elem->tag == Kind::Named && typeOf(elem->name).is_struct)
            {
              // List<MS2Parameters> / List<MS3Parameters>: an element that is not an object is skipped
              if (raw.is_array())
                for (std::size_t i = 0; i < raw.size(); ++i)
                  if (raw[i].is_object()) arr.push_back(populateStruct(elem->name, raw[i], path + "[" + std::to_string(i) + "]"));
              return arr;
            }
            if (elem->tag == Kind::Named && typeOf(elem->name).class_key)
            {
              if (raw.is_array())
                for (std::size_t i = 0; i < raw.size(); ++i) arr.push_back(convertValue(raw[i], elem, path + "[" + std::to_string(i) + "]"));
              return arr;
            }
            invalidCast(path, "a list");
          }
          case Kind::DictOf:
          {
            ojson obj = ojson::object();
            if (raw.is_object())
              for (const auto& [key, value] : raw.items()) obj[key] = convertValue(value, kind->inner.get(), path + "." + key);
            return obj;
          }
          case Kind::Named:
          {
            const TypeInfo& t = typeOf(kind->name);
            if (t.is_struct) return raw.is_object() ? populateStruct(kind->name, raw, path) : t.def;
            // ADR-0071 / ADR-0078: the two blocks that also take true (the block at its defaults) or false (off)
            if ((kind->name == "WindowScanConfig" || kind->name == "ChargeCheckConfig") && !raw.is_object())
            {
              if (raw.is_boolean()) return raw.get<bool>() ? t.def : ojson(nullptr);
              throw std::invalid_argument(kind->name == "WindowScanConfig"
                ? "identification.window_scan must be true, false or a block { \"margin\": <Th> } (ADR-0071)."
                : "precursor_selection.charge_check must be true, false or a block { \"min_score\", \"max_dz\", \"min_resolvability\" } (ADR-0078).");
            }
            if (!t.class_key) invalidCast(path, "a block");
            if (!raw.is_object()) return t.def; // a non-object section reads as its default block
            ojson nested = t.def;
            populateObject(nested, kind->name, &raw, path);
            return nested;
          }
          case Kind::Double: return toDouble(raw, path);
          case Kind::Int: return toInt(raw, path);
          case Kind::Bool: return toBool(raw, path);
          case Kind::String: return toStringValue(raw);
        }
        invalidCast(path, "a value");
      }

      ojson deserialize(const ojson& raw)
      {
        validateNoUnknownKeys(raw);
        const TypeInfo& root = typeOf(schema().root);
        ojson config = root.def;
        for (const auto& m : root.members)
        {
          ojson section = config[m.key];
          const bool authored = raw.contains(m.key) && !raw.at(m.key).is_null();
          if (section.is_null())
          {
            if (!authored) continue; // identification: absent means no MS2 is matched
            section = typeOf(m.kind->name).def;
          }
          const ojson* dict = (raw.contains(m.key) && raw.at(m.key).is_object()) ? &raw.at(m.key) : nullptr;
          populateObject(section, m.kind->name, dict, m.key);
          config[m.key] = section;
        }
        return config;
      }

      // ---------------------------------------------------------------- MethodParameters.ToCppJson

      // A number as JavaScriptSerializer writes a double ("R" format): an integral value below 1e15 is written without a
      // fraction and so reads back as a JSON integer; anything else as a float.
      ojson num(const ojson& v)
      {
        if (!v.is_number_float()) return v;
        const double d = v.get<double>();
        if (std::isfinite(d) && std::fabs(d) < 1e15 && d == std::floor(d)) return static_cast<std::int64_t>(d);
        return v;
      }

      // Copy a typed value, writing every number as the host writes it.
      ojson wire(const ojson& v)
      {
        if (v.is_array())
        {
          ojson a = ojson::array();
          for (const auto& x : v) a.push_back(wire(x));
          return a;
        }
        if (v.is_object())
        {
          ojson o = ojson::object();
          for (const auto& [k, x] : v.items()) o[k] = wire(x);
          return o;
        }
        return num(v);
      }

      [[noreturn]] void nullSection(const std::string& path)
      {
        throw std::invalid_argument("Config: " + path + " is null; leave the key out to keep its default.");
      }

      const ojson& need(const ojson& parent, const std::string& key, const std::string& path)
      {
        const ojson& v = parent.at(key);
        if (v.is_null()) nullSection(path);
        return v;
      }

      ojson orEmpty(const ojson& s) { return s.is_null() ? ojson("") : s; }

      std::string lower(std::string s)
      {
        for (auto& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        return s;
      }

      // ToJsonMonitorMs1
      ojson monitorMs1(const ojson* m)
      {
        if (m == nullptr || m->is_null()) return ojson{{"enabled", false}, {"interval_ms", 30000}};
        return ojson{{"enabled", m->at("enabled")}, {"interval_ms", num(m->at("interval_ms"))}};
      }

      // ToJsonExploration: an absent block, a null metric and metric "none" (exactly that spelling) all become the same
      // placeholder, which keeps only monitor_ms1 of what was authored.
      ojson exploration(const ojson& e)
      {
        const bool none = e.is_null() || e.at("metric").is_null() || e.at("metric").get<std::string>() == "none";
        if (none)
        {
          const ojson* monitor = e.is_null() ? nullptr : &e.at("monitor_ms1");
          return ojson{{"metric", "none"}, {"order", "ascending"}, {"ce_min", 20}, {"ce_max", 40}, {"ce_step", 5},
                       {"overrides", nullptr}, {"remaining_precursor_target", 0.1}, {"reaction_time_min", 0},
                       {"reaction_time_max", 0}, {"reaction_time_step", 1}, {"activations", nullptr}, {"tolerance_ppm", 0},
                       {"monitor_ms1", monitorMs1(monitor)}, {"kinetic_model", nullptr}};
        }
        ojson out;
        out["metric"] = lower(e.at("metric").get<std::string>());
        out["order"] = e.at("order");
        out["ce_min"] = num(e.at("ce_min"));
        out["ce_max"] = num(e.at("ce_max"));
        out["ce_step"] = num(e.at("ce_step"));
        out["overrides"] = wire(e.at("overrides"));
        out["remaining_precursor_target"] = num(e.at("remaining_precursor_target"));
        out["reaction_time_min"] = num(e.at("reaction_time_min"));
        out["reaction_time_max"] = num(e.at("reaction_time_max"));
        out["reaction_time_step"] = num(e.at("reaction_time_step"));
        out["activations"] = wire(e.at("activations"));
        out["tolerance_ppm"] = num(e.at("tolerance_ppm"));
        out["monitor_ms1"] = monitorMs1(&e.at("monitor_ms1"));
        out["kinetic_model"] = e.at("kinetic_model").is_null() ? ojson(nullptr) : ojson{{"k2", wire(e.at("kinetic_model").at("k2"))}};
        return out;
      }

      // ToJsonScanConfig (MS2Parameters and MS3Parameters alike): source-region zeros inherit ms1's (ADR-0011)
      ojson scanConfig(const ojson& m, const ojson& ms1)
      {
        auto inherit = [&](const char* key) { return m.at(key).get<double>() != 0.0 ? num(m.at(key)) : num(ms1.at(key)); };
        ojson out;
        out["analyzer"] = orEmpty(m.at("analyzer"));
        out["activation"] = orEmpty(m.at("activation"));
        out["collision_energy"] = m.at("collision_energy");
        out["resolution"] = m.at("resolution");
        out["agc_target"] = m.at("agc_target");
        out["max_it"] = num(m.at("max_it"));
        out["first_mass"] = num(m.at("first_mass"));
        out["last_mass"] = num(m.at("last_mass"));
        out["microscans"] = m.at("microscans");
        out["data_type"] = orEmpty(m.at("data_type"));
        out["scan_rate"] = orEmpty(m.at("scan_rate"));
        out["rf_lens"] = inherit("rf_lens");
        out["source_cid"] = inherit("source_cid");
        out["source_cid_scaling"] = inherit("source_cid_scaling");
        out["reaction_time"] = num(m.at("reaction_time"));
        out["reagent_max_it"] = num(m.at("reagent_max_it"));
        out["reagent_agc_target"] = m.at("reagent_agc_target");
        return out;
      }

      // ToJsonWindowScan
      ojson windowScan(const ojson& w, const ojson& ms1)
      {
        auto inherit = [&](const char* key) { return w.at(key).get<double>() != 0.0 ? num(w.at(key)) : num(ms1.at(key)); };
        ojson out;
        out["analyzer"] = orEmpty(w.at("analyzer"));
        out["resolution"] = w.at("resolution");
        out["agc_target"] = w.at("agc_target");
        out["max_it"] = num(w.at("max_it"));
        out["microscans"] = w.at("microscans");
        out["rf_lens"] = inherit("rf_lens");
        out["source_cid"] = inherit("source_cid");
        out["source_cid_scaling"] = inherit("source_cid_scaling");
        out["data_type"] = orEmpty(w.at("data_type"));
        out["scan_rate"] = orEmpty(w.at("scan_rate"));
        return out;
      }

      // ToJsonIdentification, ToJsonRefine, ToJsonYieldGate
      ojson identification(const ojson& id)
      {
        if (id.is_null()) return nullptr;
        const ojson ft = id.at("flashtnt").is_null() ? typeOf("FlashTnTConfig").def : id.at("flashtnt");
        ojson out;
        const ojson& ref = id.at("reference");
        out["reference"] = ref.is_null() ? ojson(nullptr) : ojson{{"fasta", ref.at("fasta")}, {"sequence", ref.at("sequence")}};
        out["method"] = id.at("method").is_null() ? ojson("flashtnt") : id.at("method");
        ojson f;
        for (const char* key : {"min_length", "max_length", "fixed_mod", "max_blind_mod_count", "max_mod_mass", "var_mod", "max_var_mod_count",
                                "max_protein_hits", "gapped_tags", "terminal_ladders", "precursor_ladders", "skip_precursor_inference"})
          f[key] = wire(ft.at(key));
        out["flashtnt"] = f;
        const ojson& r = id.at("refine");
        if (r.is_null()) out["refine"] = nullptr;
        else
        {
          ojson rr;
          for (const char* key : {"fdr", "shuffles", "grid_da", "max_shift_da", "min_ions", "max_levels", "jump_penalty"}) rr[key] = num(r.at(key));
          out["refine"] = rr;
        }
        out["search_threads"] = id.at("search_threads");
        out["threshold"] = num(id.at("threshold"));
        const ojson& ws = id.at("window_scan");
        out["window_scan"] = ws.is_null() ? ojson(false) : ojson{{"margin", num(ws.at("margin"))}};
        const ojson& cz = id.at("characterization");
        if (cz.is_null()) out["characterization"] = nullptr;
        else
        {
          ojson c;
          c["mode"] = cz.at("mode").is_null() ? ojson(nullptr) : ojson(lower(cz.at("mode").get<std::string>()));
          c["max_targets"] = cz.at("max_targets");
          c["min_fragment_charge"] = cz.at("min_fragment_charge");
          c["min_target_mass"] = num(cz.at("min_target_mass"));
          c["fragment_charges"] = cz.at("fragment_charges");
          c["per_proteoform"] = cz.at("per_proteoform");
          const ojson& g = cz.at("yield_gate");
          c["yield_gate"] = g.is_null() ? ojson(nullptr) : ojson{{"thresholds", wire(g.at("thresholds"))}, {"live_calibration", g.at("live_calibration")}};
          c["proteins"] = wire(cz.at("proteins"));
          c["order"] = cz.at("order");
          c["exploration"] = exploration(cz.at("exploration"));
          out["characterization"] = c;
        }
        return out;
      }

      ojson emit(const ojson& c)
      {
        ojson out;

        const ojson& g = c.at("global");
        out["global"] = ojson{{"method_name", orEmpty(g.at("method_name"))}, {"method_description", orEmpty(g.at("method_description"))},
                              {"duration", num(g.at("duration"))}};

        const ojson& d = c.at("deconvolution");
        ojson dec;
        for (const char* key : {"score_threshold", "tqscore_threshold", "min_charge", "max_charge", "min_mass", "max_mass"}) dec[key] = num(d.at(key));
        dec["tol"] = wire(d.at("tol"));
        dec["ms3_min_cos"] = num(d.at("ms3_min_cos"));
        const ojson& mo = d.at("mass_offset_start_ppm");
        dec["mass_offset_start_ppm"] = mo.is_null() ? ojson(nullptr) : ojson{{"ms2", num(mo.at("ms2"))}, {"ms3", num(mo.at("ms3"))}};
        out["deconvolution"] = dec;

        const ojson& p = c.at("precursor_selection");
        ojson ps;
        ps["rt_window"] = num(p.at("rt_window"));
        ps["targeting"] = lower(p.at("targeting").is_null() ? std::string("none") : p.at("targeting").get<std::string>());
        ps["consider_all_charges"] = p.at("consider_all_charges");
        ps["strict_inclusion"] = p.at("strict_inclusion");
        ps["tie_threshold"] = num(p.at("tie_threshold"));
        ps["precursor_charges"] = p.at("precursor_charges");
        ps["snr_threshold"] = num(p.at("snr_threshold"));
        ps["max_charge_states"] = p.at("max_charge_states");
        ps["min_charge_states"] = p.at("min_charge_states");
        ps["max_isolation_width"] = num(p.at("max_isolation_width"));
        ps["charge_selection"] = p.at("charge_selection");
        ps["log_target_rt_window"] = p.at("log_target_rt_window");
        ps["log_target_charges"] = p.at("log_target_charges");
        const ojson& cc = p.at("charge_check");
        ps["charge_check"] = cc.is_null() ? ojson(false)
                                          : ojson{{"min_score", num(cc.at("min_score"))}, {"max_dz", cc.at("max_dz")}, {"min_resolvability", num(cc.at("min_resolvability"))}};
        ps["rank_by"] = lower(p.at("rank_by").is_null() ? std::string("qscore") : p.at("rank_by").get<std::string>());
        ps["max_precursors"] = p.at("max_precursors");
        ps["min_precursor_charge"] = p.at("min_precursor_charge");
        ps["additional_scans"] = p.at("additional_scans").is_null() ? ojson::array() : p.at("additional_scans");
        ps["exploration"] = exploration(p.at("exploration"));
        out["precursor_selection"] = ps;

        out["identification"] = identification(c.at("identification"));

        const ojson& q = c.at("quantification");
        ojson qu;
        qu["enabled"] = q.at("enabled");
        qu["scan"] = q.at("scan");
        qu["ms3_targets"] = q.at("ms3_targets");
        qu["sps_windows"] = q.at("sps_windows");
        qu["labelling"] = q.at("labelling");
        qu["reporter_mz_tol"] = num(q.at("reporter_mz_tol"));
        qu["fold_change_threshold"] = num(q.at("fold_change_threshold"));
        qu["identify"] = q.at("identify");
        qu["enriched_in"] = q.at("enriched_in");
        qu["test"] = q.at("test");
        qu["p_value_threshold"] = num(q.at("p_value_threshold"));
        qu["empty_condition"] = q.at("empty_condition");
        qu["scan_normalize"] = q.at("scan_normalize");
        qu["aggregate"] = q.at("aggregate");
        qu["min_usable_scans"] = q.at("min_usable_scans");
        const ojson& conds = q.at("conditions");
        if (conds.is_null() || conds.empty()) qu["conditions"] = nullptr;
        else
        {
          ojson arr = ojson::array();
          for (std::size_t i = 0; i < conds.size(); ++i)
          {
            if (conds[i].is_null()) nullSection("quantification.conditions[" + std::to_string(i) + "]");
            arr.push_back(ojson{{"name", conds[i].at("name")}, {"channels", conds[i].at("channels")}});
          }
          qu["conditions"] = arr;
        }
        const ojson& cm = q.at("correction_matrix");
        qu["correction_matrix"] = (cm.is_null() || cm.empty()) ? ojson(nullptr) : cm;
        const ojson& cn = q.at("channel_normalization");
        qu["channel_normalization"] = (cn.is_null() || cn.empty()) ? ojson(nullptr) : wire(cn);
        out["quantification"] = qu;

        const ojson& f = c.at("faims");
        out["faims"] = ojson{{"cv_values", wire(f.at("cv_values"))}, {"max_cv_skip", f.at("max_cv_skip")}, {"cv_precursor_threshold", f.at("cv_precursor_threshold")}};

        const ojson& ms = c.at("ms_settings");
        const ojson& ms1 = ms.at("ms1");
        ojson m;
        ojson s1;
        s1["analyzer"] = orEmpty(ms1.at("analyzer"));
        for (const char* key : {"first_mass", "last_mass", "resolution", "agc_target", "max_it", "microscans", "rf_lens", "source_cid", "source_cid_scaling"})
          s1[key] = num(ms1.at(key));
        s1["data_type"] = orEmpty(ms1.at("data_type"));
        s1["scan_rate"] = orEmpty(ms1.at("scan_rate"));
        m["ms1"] = s1;
        for (const char* key : {"ms2", "ms2_quant", "ms3", "ms3_quant"})
          m[key] = ms.at(key).is_null() ? ojson(nullptr) : scanConfig(ms.at(key), ms1);
        const ojson& rescue = ms.at("ms2_rescue");
        if (rescue.is_null()) m["ms2_rescue"] = nullptr;
        else
        {
          ojson arr = ojson::array();
          for (const auto& r : rescue) arr.push_back(scanConfig(r, ms1));
          m["ms2_rescue"] = arr;
        }
        const ojson& extra = ms.at("additional_ms2");
        if (extra.is_null() || extra.empty()) m["additional_ms2"] = nullptr;
        else
        {
          ojson obj = ojson::object();
          for (const auto& [name, scan] : extra.items()) obj[name] = scanConfig(scan, ms1);
          m["additional_ms2"] = obj;
        }
        m["window_scan"] = ms.at("window_scan").is_null() ? ojson(nullptr) : windowScan(ms.at("window_scan"), ms1);
        out["ms_settings"] = m;

        const ojson& sc = c.at("scheduling");
        const ojson& ct = need(sc, "cycle_time", "scheduling.cycle_time");
        const ojson& st = need(sc, "scan_timeout", "scheduling.scan_timeout");
        out["scheduling"] = ojson{{"cycle_time", {{"enabled", ct.at("enabled")}, {"value_ms", num(ct.at("value_ms"))}}},
                                  {"scan_timeout", {{"enabled", st.at("enabled")}, {"value_ms", num(st.at("value_ms"))}}},
                                  {"agc_interval_seconds", num(sc.at("agc_interval_seconds"))},
                                  {"target_depth", sc.at("target_depth")}};

        const ojson& fl = c.at("files");
        out["files"] = ojson{{"target_logs", fl.at("target_logs").is_null() ? ojson::array() : fl.at("target_logs")},
                             {"inclusion_list", orEmpty(fl.at("inclusion_list"))}};

        out["runtime"] = ojson{{"log_dir", orEmpty(c.at("runtime").at("log_dir"))}};
        return out;
      }
    } // namespace

    std::string resolveMethodJson(const std::string& authored)
    {
      ojson raw;
      try
      {
        raw = ojson::parse(authored);
      }
      catch (const nlohmann::json::parse_error& e)
      {
        throw std::invalid_argument(std::string("The method is not valid JSON: ") + e.what());
      }
      if (!raw.is_object()) throw std::invalid_argument("The method must be a JSON object.");
      return emit(deserialize(raw)).dump();
    }
  } // namespace FLASHIdaMethod
} // namespace OpenMS
