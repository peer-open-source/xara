//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, Claudio M. Perez
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#include <vendor/nlohmann/json.hpp>
#include <ModelRegistry.h>
#include "PrintModelJson.h"
#include "ReadModelJson.h"
#include <StringStream.h>

namespace Xara {

int
ReadModelJson(ModelRegistry& registry, Json& obj) noexcept
{
  try {
    StringStream s;
    if (PrintModelJson(s, registry, OPS_PRINT_PRINTMODEL_JSON) != 0)
      return -1;

    Json parsed = Json::parse(s.string(), nullptr, false);
    if (parsed.is_discarded())
      return -1;

    obj.swap(parsed);
    return 0;
  }
  catch (...) {
    return -1;
  }
}

} // namespace
