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
  StringStream s;
  PrintModelJson(s, registry, OPS_PRINT_PRINTMODEL_JSON);

  obj = Json::parse(s.string().data());

  return 0; // success
}

}