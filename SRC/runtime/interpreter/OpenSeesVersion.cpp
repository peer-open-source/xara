//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#include <tcl.h>
#include <stdlib.h>
#include <string.h>
#include <Logging.h>
#include "OpenSeesVersion.h"
#include "Interpreter.h"

namespace Xara {

OpenSeesVersion 
GetCompatibilityVersion(Tcl_Interp *interp)
{
  OpenSeesVersion version = OpenSeesVersion::XaraLatest;

  const char *version_str = nullptr;
  if (getenv("XARA_COMPATIBILITY_VERSION") != nullptr) {
    version_str = getenv("XARA_COMPATIBILITY_VERSION");
    if (strcmp(version_str, "O3") == 0)
      version = OpenSeesVersion::O3;
    else {
      opserr << "WARNING: unknown compatibility version '" << version_str << "'.\n";
    }
    return version;
  }

  // 
  return version;
}

}