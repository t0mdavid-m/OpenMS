// Copyright (c) 2002-2026, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <string>

namespace OpenMS
{
  namespace FLASHIdaMethod
  {
    /**
     * @brief Resolve an authored method into the complete JSON the engine reads.
     *
     * The bridge runs this on every method it is given (CreateFLASHIda) and exposes it as ResolveMethodConfig, so a
     * method resolves the same way whoever calls the bridge: the C# host, which sends only the values that differ
     * from the defaults, or a Python caller, which sends the file as authored.
     *
     * The result is exactly what the C# host's MethodParameters.ToCppJson wrote for the same method before the
     * defaults moved here: the defaults and types of MethodSchema.h, the C# loader's refusals (unknown keys, the
     * retired-key migration messages, an object where a list belongs) and its leniencies (strings for numbers and
     * booleans, half-to-even rounding into integers, a non-object section read as its default, the legacy array
     * form of a scan read as a zero-filled scan, an authored null keeping the default), and the emit rules
     * (source-region inheritance from ms_settings.ms1, lower-cased enumerations, the placeholder exploration block,
     * false or null for an absent optional block). MethodResolverParityTests (C#) pins that equality over every
     * committed method.
     *
     * Idempotent: resolving a resolved method returns it unchanged. runtime.log_dir passes through as authored
     * (resolving it into a run folder is the host's job; "" means no logs).
     *
     * @param authored the method as JSON text
     * @return the resolved method as JSON text
     * @throws std::invalid_argument with the reason, on every method the C# loader refuses
     */
    OPENMS_DLLAPI std::string resolveMethodJson(const std::string& authored);
  } // namespace FLASHIdaMethod
} // namespace OpenMS
