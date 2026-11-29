//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#pragma once
#include <Parsing.h>

#include <string>
#include <algorithm>

namespace Xara::Parse {

namespace Internal {

std::string toLower(const std::string & s);

bool equalsIgnoreCase(const std::string & lhs, const std::string & rhs );

} // namespace Internal

} // namespace Xara::Parse

#include <cstddef>
#include <cstdint>
#include <string_view>

namespace Xara::Parse {

struct CaseInsensitive {
  using is_transparent = void;

  static constexpr unsigned char fold(unsigned char c) noexcept
  {
    return c >= 'A' && c <= 'Z' ? c + ('a' - 'A') : c;
  }

  std::size_t operator()(std::string_view s) const noexcept
  {
    // FNV-1a hash, see https://w.wiki/36pci
    std::uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : s) {
      hash ^= fold(c);
      hash *= 1099511628211ULL;
    }
    return static_cast<std::size_t>(hash);
  }

  bool operator()(std::string_view a, std::string_view b) const noexcept
  {
    if (a.size() != b.size())
      return false;

    for (std::size_t i = 0; i < a.size(); ++i) {
      if (fold(static_cast<unsigned char>(a[i])) != fold(static_cast<unsigned char>(b[i])))
        return false;
    }
    return true;
  }
};

}
