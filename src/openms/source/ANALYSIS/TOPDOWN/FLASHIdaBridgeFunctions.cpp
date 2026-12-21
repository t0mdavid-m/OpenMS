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
// $Maintainer: Kyowon Jeong$
// $Authors: Kyowon Jeong$
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIdaBridgeFunctions.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MethodResolver.h>

#include <algorithm>
#include <cstring>
#include <string>

namespace OpenMS
{
  FLASHIda *CreateFLASHIda(char *arg)
  {
    EventLog::say(OperatorKind::Info, "FLASHIda engine starting");
    try
    {
      // Every caller's method is resolved here, so the engine reads the same complete method whoever calls it.
      std::string resolved = FLASHIdaMethod::resolveMethodJson(arg == nullptr ? std::string() : std::string(arg));
      return new FLASHIda(resolved.data());
    }
    catch (const std::exception& e)
    {
      EventLine(EventLevel::Error) << "[CREATE-ERROR] " << e.what();
      return nullptr;
    }
  }

  int ResolveMethodConfig(const char* authored, char* buffer, int capacity)
  {
    auto put = [buffer, capacity](const std::string& text) {
      if (buffer == nullptr || capacity <= 0) return;
      const std::size_t n = std::min(text.size(), static_cast<std::size_t>(capacity) - 1);
      std::memcpy(buffer, text.data(), n);
      buffer[n] = '\0';
    };
    try
    {
      const std::string resolved = FLASHIdaMethod::resolveMethodJson(authored == nullptr ? std::string() : std::string(authored));
      if (resolved.size() + 1 > static_cast<std::size_t>(capacity < 0 ? 0 : capacity)) return -static_cast<int>(resolved.size() + 1);
      put(resolved);
      return static_cast<int>(resolved.size());
    }
    catch (const std::exception& e)
    {
      put(e.what());
      return -1;
    }
  }

  void DisposeFLASHIda(FLASHIda *pObject)
  {
    if (pObject != nullptr)
    {
      delete pObject;
      pObject = nullptr;
    }
  }

  int ProcessScan(FLASHIda *pObject, double *mzs, double *ints,
                  int length, double rt_min, int ms_level, const char *scan_description,
                  double faims_cv, int instrument_scan_number)
  {
    if (pObject != nullptr)
    {
      // The host passes the instrument's retention time in MINUTES (Thermo StartTime). The engine
      // decides in SECONDS -- the unit of rt_window and of every file it loads. This export is the only
      // production caller of processScan, so this is the one conversion (ADR-0051).
      return pObject->processScan(mzs, ints, length, rt_min * 60.0, ms_level, scan_description, faims_cv,
                                  instrument_scan_number);
    }
    return -1;
  }

  int GetNextScanCommand(FLASHIda *pObject, ScanCommand *output)
  {
    if (pObject != nullptr && output != nullptr)
    {
      return pObject->getNextScanCommand(*output);
    }
    return 0;
  }

  int GetNextTrackingId(FLASHIda *pObject)
  {
    if (pObject != nullptr)
    {
      return pObject->getNextTrackingId();
    }
    return -1;
  }

  int WaitForSearchIdle(FLASHIda *pObject)
  {
    if (pObject != nullptr)
    {
      return pObject->waitForSearchIdle();
    }
    return -1;
  }

}
