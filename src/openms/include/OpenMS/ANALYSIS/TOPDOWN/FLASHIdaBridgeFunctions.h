// --------------------------------------------------------------------------
//                   OpenMS -- Open-Source Mass Spectrometry
// --------------------------------------------------------------------------
// Copyright The OpenMS Team -- Eberhard Karls University Tuebingen,
// ETH Zurich, and Freie Universitaet Berlin 2002-2022.
//
// This software is released under a three-clause BSD license:
//  * Redistributions of source code must retain the above copyright
//    notice, this list of conditions and the following disclaimer.
//  * Redistributions in binary form must reproduce the above copyright
//    notice, this list of conditions and the following disclaimer in the
//    documentation and/or other materials provided with the distribution.
//  * Neither the name of any author or any participating institution
//    may be used to endorse or promote products derived from this software
//    without specific prior written permission.
// For a full list of authors, refer to the file AUTHORS.
// --------------------------------------------------------------------------
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL ANY OF THE AUTHORS OR THE CONTRIBUTING
// INSTITUTIONS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
// EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
// PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
// OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
// WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
// OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF
// ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHelperClasses.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda.h>

/**
  * @brief FLASHIda C++ to C# (or vice versa) bridge functions
  * The functions here are called in C# to invoke functions in FLASHIda class
  * @see FLASHIda
  */

namespace OpenMS
{
  /// create FLASHIda class in C# FLASHIda side. Invoke FLASHIda constructor
  extern "C" OPENMS_DLLAPI FLASHIda *CreateFLASHIda(char *arg);

  /// delete FLASHIda class in C# FLASHIda side. Invoke FLASHIda destructor
  extern "C" OPENMS_DLLAPI void DisposeFLASHIda(FLASHIda *object);

  /// Process an incoming scan: deconvolve (MS1) or resolve tracking (MS2), enqueue commands.
  ///
  /// @param rt_min the instrument's retention time in MINUTES, as the host receives it. The export
  ///        converts it to the seconds FLASHIda::processScan takes -- the one conversion (ADR-0051).
  /// @param instrument_scan_number the number the INSTRUMENT assigned this scan; <= 0 = not supplied.
  ///
  /// It is APPENDED, never inserted, and that ordering is load-bearing. On x64 Windows arguments 5
  /// and beyond are passed on the stack, so a stale 8-parameter OpenMS.dll simply ignores argument 9
  /// and degrades to the old tracking-id logging. Inserting it before faims_cv would instead make
  /// that DLL read an int as a double and command the wrong FAIMS CV on every scan, silently.
  /// A signature change is not a count change.
  extern "C" OPENMS_DLLAPI int ProcessScan(FLASHIda *obj, double *mzs, double *ints,
      int length, double rt_min, int ms_level, const char *scan_description,
      double faims_cv, int instrument_scan_number);

  /// Dequeue the next scan command by priority. Returns 1 if command filled.
  extern "C" OPENMS_DLLAPI int GetNextScanCommand(FLASHIda *obj, ScanCommand *output);

  /// Get the next monotonically increasing tracking ID (thread-safe)
  extern "C" OPENMS_DLLAPI int GetNextTrackingId(FLASHIda *obj);

  /// Block until the search pool is idle and return the commands its applies pushed since the previous call
  /// (ADR-0062 d.7); -1 for a null object. The SIXTH export, and the only one production never calls: harnesses
  /// call it after every ProcessScan so a drive sees exactly the order a synchronous ProcessScan produced.
  extern "C" OPENMS_DLLAPI int WaitForSearchIdle(FLASHIda *obj);

  /// Resolve an authored method into the complete method JSON the engine runs (FLASHIdaMethod::resolveMethodJson,
  /// which CreateFLASHIda also applies). Static: no engine is created. Both texts are UTF-8 JSON.
  ///
  /// @param authored the method, NUL-terminated
  /// @param buffer receives the resolved method, NUL-terminated
  /// @param capacity the size of @p buffer in bytes
  /// @return the length of the resolved method (without the NUL); -(the capacity it needs) when @p capacity is too
  ///         small, nothing written; -1 when the method is refused, with the reason in @p buffer (cut to fit)
  extern "C" OPENMS_DLLAPI int ResolveMethodConfig(const char* authored, char* buffer, int capacity);

  /// keeps the precalculated averagine to calculate average masses from monoisotopic masses
  static FLASHHelperClasses::PrecalculatedAveragine avg;
}
