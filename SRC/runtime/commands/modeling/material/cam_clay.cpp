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
// Cam-Clay plasticity material command.
//
//===----------------------------------------------------------------------===//
#include <cstring>

#include <Logging.h>
#include <Parsing.h>
#include <ModelRegistry.h>
#include "isotropy.h"
#include <CamClayPlastic.h>

int
XaraMatCmd_CamClayPlastic(ClientData clientData,
                          Tcl_Interp *interp,
                          ArgSize argc,
                          TCL_Char ** const argv)
{

  if (clientData == nullptr || argc < 3) {
    opserr << OpenSees::PromptParseError
           << "usage: nDMaterial CamClayPlastic tag "
              "-E|-G|-K|-nu|-lambda value -clamda value -ckappa value "
              "-c value -M value -e0 value -pi0 value "
              "?-YFtol value? ?-maxIter value? ?-density value?"
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  int tag;
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "Invalid tag " << argv[2]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  IsotropicConstants elastic{};
  IsotropicParse iso{elastic, 2};
  if (XaraCmd_setIsotropicParameters((ClientData)&iso, interp, argc, argv) != TCL_OK)
    return TCL_ERROR;

  double lambda = 0.0, kappa = 0.0, cohesion = 0.0, M = 0.0;
  double e0 = 0.0, pi0 = 0.0, density = 0.0, yfTol = 1e-16;
  int maxIter = 15;
  bool hasLambda = false, hasKappa = false, hasCohesion = false;
  bool hasM = false, hasE0 = false, hasPi0 = false;

  for (int i = 3; i < argc; ++i) {
    if (iso.positions.find(i) != iso.positions.end())
      continue;

    const char *option = argv[i];
    if (strcmp(option, "-clamda") == 0 || strcmp(option, "-ckappa") == 0 ||
        strcmp(option, "-c") == 0  || strcmp(option, "-M") == 0 ||
        strcmp(option, "-e0") == 0 || strcmp(option, "-pi0") == 0 ||
        strcmp(option, "-YFtol") == 0 || strcmp(option, "-maxIter") == 0 ||
        strcmp(option, "-density") == 0 || strcmp(option, "-rho") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError << "Missing value for option "
               << option << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (strcmp(option, "-maxIter") == 0) {
        if (Tcl_GetInt(interp, argv[i], &maxIter) != TCL_OK || maxIter <= 0) {
          opserr << OpenSees::PromptValueError << "Invalid maxIter " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        continue;
      }

      double *value = nullptr;
      if (strcmp(option, "-clamda") == 0) { value = &lambda; hasLambda = true; }
      else if (strcmp(option, "-ckappa") == 0) { value = &kappa; hasKappa = true; }
      else if (strcmp(option, "-c") == 0) { value = &cohesion; hasCohesion = true; }
      else if (strcmp(option, "-M") == 0) { value = &M; hasM = true; }
      else if (strcmp(option, "-e0") == 0) { value = &e0; hasE0 = true; }
      else if (strcmp(option, "-pi0") == 0) { value = &pi0; hasPi0 = true; }
      else if (strcmp(option, "-YFtol") == 0) value = &yfTol;
      else value = &density;

      if (Tcl_GetDouble(interp, argv[i], value) != TCL_OK) {
        opserr << OpenSees::PromptValueError << "Invalid value for option "
               << option << ": " << argv[i] << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      continue;
    }

    opserr << OpenSees::PromptParseError << "Unexpected argument " << option
           << "; only the material tag may be positional"
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (!hasLambda || !hasKappa || !hasCohesion || !hasM || !hasE0 || !hasPi0) {
    opserr << OpenSees::PromptParseError
           << "CamClayPlastic requires -clamda, -ckappa, -c, -M, -e0, and -pi0"
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  ModelRegistry *builder = static_cast<ModelRegistry*>(clientData);
  NDMaterial *material = new CamClayPlastic(tag, elastic.E, elastic.nu, lambda, kappa,
                                            cohesion, M, e0, pi0, density,
                                            yfTol, maxIter);
  if (builder->addTaggedObject<NDMaterial>(*material) != TCL_OK) {
    delete material;
    return TCL_ERROR;
  }

  return TCL_OK;
}
