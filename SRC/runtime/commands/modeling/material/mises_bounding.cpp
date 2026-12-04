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
// Written: cmp
// September 2026
//
#include <set>
#include <string.h>

#if defined(_MSC_VER) && !defined(strcasecmp)
#  include <string.h>
#  define strcasecmp _stricmp
#else
#  include <strings.h>
#endif
#include <cmath>
#include <limits>
#include <algorithm>


#include <Logging.h>
#include <Parsing.h>
#include <ArgumentTracker.h>
#include <ModelRegistry.h>
#include "isotropy.h"

#include <J2CyclicBoundingSurface3D.h>

int
TclCommand_newMisesBounding(ClientData clientData, 
                            Tcl_Interp *interp,
                            ArgSize argc, 
                            TCL_Char ** const argv)
{

  assert(clientData != nullptr);
  enum class Position {
      Tag, 
      ShearModulus, BulkModulus,
      Fy, Density,
      h, m, h0,
    EndRequired,
      chi, beta,
      YoungModulus, PoissonRatio, LameModulus,
    End
  };
  ArgumentTracker<Position> tracker;
  std::set<int> positional;


  // 
  // Values to be parsed
  //
  int tag;
  struct {
    double Fy;
    double density;
    double h, m, h0;
    double chi, beta;
  } MatData;

  // Isotropy
  IsotropicConstants consts {};
  
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError
           << "Invalid tag " << argv[2]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  //
  // 1. Keyword arguments
  //

  // Parse any 2 elastic-isotropic constants of E, G, K, nu, lambda
  IsotropicParse iso {consts, 2};
  if (XaraCmd_setIsotropicParameters((ClientData)&iso, interp, argc, argv) == TCL_OK) {
    // Parse was successful; mark all possible isotropic parameters as consumed
    tracker.consume(Position::YoungModulus);
    tracker.consume(Position::ShearModulus);
    tracker.consume(Position::PoissonRatio);
    tracker.consume(Position::BulkModulus);
    tracker.consume(Position::LameModulus);
  }

  // Other arguments
  for (int i=2; i<argc; i++) {
    // Check if this argument was already handled by the isotropic parser
    if (iso.positions.find(i) != iso.positions.end()) {
      continue;
    }

    else if (strcmp(argv[i], "-rho") == 0 || strcmp(argv[i], "-density") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
                << "Missing value for option " << argv[i-1] 
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &MatData.density) != TCL_OK) {
        opserr << OpenSees::PromptValueError
                << "Invalid density " << argv[i] 
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    // Yielding
    else if (strcmp(argv[i], "-Fy") == 0 || 
             strcmp(argv[i], "-Su") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &MatData.Fy) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Fy);
    }
    else {
      positional.insert(i);
    }
  }

  for (int i: positional) {

    if (tracker.current() == Position::EndRequired)
      tracker.increment();

    switch (tracker.current()) {
      case Position::Tag:
        if (Tcl_GetInt(interp, argv[i], &tag) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid tag " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::ShearModulus:
        if (ReadFloat(interp, argv[i], &consts.G) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid shear modulus " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::BulkModulus:
        if (ReadFloat(interp, argv[i], &consts.K) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid bulk modulus " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Fy:
        if (ReadFloat(interp, argv[i], &MatData.Fy) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid yield stress " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Density:
        if (ReadFloat(interp, argv[i], &MatData.density) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid density " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;

      default:
        opserr << OpenSees::PromptValueError
                << "Unknown argument " << argv[i]
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
    }
  }

  //
  // 3. Check for required arguments
  //
  if (tracker.current() < Position::EndRequired) {
    opserr << OpenSees::PromptParseError
            << "missing required arguments: ";
    while (tracker.current() != Position::EndRequired) {
      switch (tracker.current()) {
        case Position::ShearModulus:
          opserr << "G ";
          break;
        case Position::BulkModulus:
          opserr << "K ";
          break;
        // Yielding
        case Position::Fy:
          opserr << "Fy ";
          break;
        case Position::Density:
          opserr << "density ";
          break;

        case Position::EndRequired:
        case Position::End:
        default:
          break;
      }

      if (tracker.current() == Position::EndRequired)
        break;

      tracker.consume(tracker.current());
    }

    opserr << OpenSees::SignalMessageEnd;

    return TCL_ERROR;
  }

  //
  // Validate and normalize parameters
  //


  //
  // Create the material
  //
  ModelRegistry *builder = static_cast<ModelRegistry*>(clientData);

  NDMaterial* theMaterial = nullptr;
  if (strcasecmp(argv[1], "J2CyclicBoundingSurface3D") == 0) {
    theMaterial = new J2CyclicBoundingSurface3D(tag,
                                                consts.G,
                                                consts.K, 
                                                MatData.Fy,
                                                MatData.density,
                                                MatData.h,
                                                MatData.m,
                                                MatData.h0,
                                                MatData.chi,
                                                MatData.beta);
  }
  else {
    // TODO
    return TCL_ERROR;
  }

  if (builder->addTaggedObject<NDMaterial>(*theMaterial) != TCL_OK ) {
    // Failed to add; likely due to user passing a tag that already exists. 
    delete theMaterial;
    return TCL_ERROR;
  }
  return TCL_OK;
}
