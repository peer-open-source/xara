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
#include <cstring>

#include <Domain.h>
#include <Logging.h>
#include <ModelRegistry.h>
#include <Parsing.h>
#include <TimeSeries.h>

#include "ASDAbsorbingBoundary2D.h"
#include "ASDAbsorbingBoundary3D.h"

namespace {

// These values match the boundary flags used by both element implementations.
constexpr int Bottom = 1 << 1;
constexpr int Left   = 1 << 2;
constexpr int Right  = 1 << 3;
constexpr int Front  = 1 << 4;
constexpr int Back   = 1 << 5;

}

int
XaraElemCmd_addASDAbsorbingBoundary(ClientData clientData, Tcl_Interp *interp,
                                    ArgSize argc, TCL_Char ** const argv)
{
  if (clientData == nullptr || argc < 2)
    return TCL_ERROR;

  const bool is2d = std::strcmp(argv[1], "ASDAbsorbingBoundary2D") == 0;
  const bool is3d = std::strcmp(argv[1], "ASDAbsorbingBoundary3D") == 0;
  if (!is2d && !is3d) {
    opserr << OpenSees::PromptValueError
           << "unknown absorbing boundary element " << argv[1]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  const int numNodes = is2d ? 4 : 8;
  const int required = is2d ? 12 : 15;
  if (argc < required) {
    opserr << OpenSees::PromptValueError
           << "insufficient arguments for element " << argv[1]
           << ": expected tag, " << numNodes
           << " node tags, G, nu, rho, "
           << (is2d ? "thickness, and boundary type" : "and boundary type")
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  int arg = 2;
  int tag;
  if (Tcl_GetInt(interp, argv[arg], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError
           << "invalid element tag " << argv[arg]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }
  ++arg;

  int nodes[8]{};
  for (int i=0; i<numNodes; i++, arg++) {
    if (Tcl_GetInt(interp, argv[arg], &nodes[i]) != TCL_OK) {
      opserr << OpenSees::PromptValueError
             << "invalid node " << i+1 << " tag " << argv[arg]
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
  }

  double shearModulus;
  if (ReadFloat(interp, argv[arg], &shearModulus) != TCL_OK) {
    opserr << OpenSees::PromptValueError
           << "invalid shear modulus G " << argv[arg]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }
  ++arg;

  double poissonRatio;
  if (ReadFloat(interp, argv[arg], &poissonRatio) != TCL_OK) {
    opserr << OpenSees::PromptValueError
           << "invalid Poisson ratio nu " << argv[arg]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }
  ++arg;

  double density;
  if (ReadFloat(interp, argv[arg], &density) != TCL_OK) {
    opserr << OpenSees::PromptValueError
           << "invalid density rho " << argv[arg]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }
  ++arg;

  double thickness = 0.0;
  if (is2d) {
    if (ReadFloat(interp, argv[arg], &thickness) != TCL_OK) {
      opserr << OpenSees::PromptValueError
             << "invalid thickness " << argv[arg]
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    ++arg;
  }

  const char *boundary = argv[arg++];
  int flags = 0;
  if (std::strchr(boundary, 'B'))
    flags |= Bottom;
  if (std::strchr(boundary, 'L'))
    flags |= Left;
  if (std::strchr(boundary, 'R'))
    flags |= Right;
  if (is3d && std::strchr(boundary, 'F'))
    flags |= Front;
  if (is3d && std::strchr(boundary, 'K'))
    flags |= Back;
  if (flags == 0) {
    opserr << OpenSees::PromptValueError
           << "invalid boundary type " << boundary
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  auto *builder = static_cast<ModelRegistry*>(clientData);
  TimeSeries *series[3]{};
  while (arg < argc) {
    const char *option = argv[arg++];
    int axis = -1;
    if (std::strcmp(option, "-fx") == 0)
      axis = 0;
    else if (std::strcmp(option, "-fy") == 0)
      axis = 1;
    else if (is3d && std::strcmp(option, "-fz") == 0)
      axis = 2;

    if (axis < 0 || !(flags & Bottom)) {
      opserr << OpenSees::PromptValueError
             << "invalid option " << option << " for element " << argv[1]
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    if (series[axis] != nullptr) {
      opserr << OpenSees::PromptValueError
             << "duplicate option " << option
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    int seriesTag;
    if (arg >= argc) {
      opserr << OpenSees::PromptValueError
             << "missing time series tag for " << option
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    if (Tcl_GetInt(interp, argv[arg++], &seriesTag) != TCL_OK) {
      opserr << OpenSees::PromptValueError
             << "invalid time series tag for " << option
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    series[axis] = builder->getTypedObject<TimeSeries>(seriesTag);
    if (series[axis] == nullptr) {
      opserr << OpenSees::PromptValueError
             << "time series " << seriesTag << " for " << option << " not found"
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
  }

  // The constructors copy these borrowed series; the registry retains ownership.
  Element *element;
  if (is2d)
    element = new ASDAbsorbingBoundary2D(tag, nodes[0], nodes[1], nodes[2], nodes[3],
                                         shearModulus, poissonRatio, density, thickness,
                                         flags, series[0], series[1]);
  else
    element = new ASDAbsorbingBoundary3D(tag, nodes[0], nodes[1], nodes[2], nodes[3],
                                         nodes[4], nodes[5], nodes[6], nodes[7],
                                         shearModulus, poissonRatio, density, flags,
                                         series[0], series[1], series[2]);

  if (!builder->getDomain()->addElement(element)) {
    opserr << OpenSees::PromptValueError
           << "failed to add element " << tag
           << OpenSees::SignalMessageEnd;
    delete element;
    return TCL_ERROR;
  }
  return TCL_OK;
}
