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
#include <algorithm>


#include <Logging.h>
#include <Parsing.h>
#include <ArgumentTracker.h>
#include <ModelRegistry.h>
#include "isotropy.h"

#include <damage/LeeFenvesConcrete.h>

int
XaraMatCmd_LeeFenves(ClientData clientData, 
                               Tcl_Interp *interp,
                               ArgSize argc, 
                               TCL_Char ** const argv)
{

  assert(clientData != nullptr);

  // Setup argument tracker
  enum class Position {
      E, Nu,
      PeakTension, PeakCompression, 
      Gc, Gt, Lc,
    EndRequired,
      Lt, Density,
      G, K, LameLambda,
    End,
  };
  ArgumentTracker<Position> tracker;
  std::set<int> positional;


  // 
  // Values to be parsed
  //
  int tag;
  struct {
    // double fc0, ft0;
    // double Gc,  Gt;
    double Lc,  Lt;
    double alpha = 0.1;
    double YFtol = 1e-12;
    double RWtol = 1e-16;
    int    MaxIter = 10;
    double alphap = 0.2;
    double epsil  = 0.0;
    double dTobT = 1.05;
    double Dt = 0.5;
    double aC = 7.87;
    double Dc = 0.4;
    double density = 0.0;

    LeeFenvesConcrete::YieldType Ftype = LeeFenvesConcrete::YieldType::BarcaJL;
    LeeFenvesConcrete::PotentialType potential = LeeFenvesConcrete::PotentialType::DruckerPrager;
  } MatData;

  // Isotropy
  IsotropicConstants consts {};
  // Plasticity
  double Fc, Ft=0;
  // Damage
  double Gc, Gt;
  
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
    tracker.consume(Position::E);
    tracker.consume(Position::G);
    tracker.consume(Position::Nu);
    tracker.consume(Position::K);
    tracker.consume(Position::LameLambda);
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
      if (Tcl_GetDouble(interp, argv[i], &MatData.density) != TCL_OK) {
        opserr << OpenSees::PromptValueError
                << "Invalid density " << argv[i] 
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    // Compression
    else if (strcmp(argv[i], "-Fc") == 0 || 
             strcmp(argv[i], "-fc") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &Fc) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::PeakCompression);
    }
    // Tension
    else if ((strcmp(argv[i], "-Ft") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &Ft) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Position::PeakTension);
    }
    //
    //
    //
    else if (strcmp(argv[i], "-Gc") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &Gc) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Gc);
    }
    else if (strcmp(argv[i], "-Gt") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &Gt) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Gt);
    }
    else if (strcmp(argv[i], "-Lc") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &MatData.Lc) != TCL_OK) {
        opserr << OpenSees::PromptValueError
                << "Invalid value for option " << argv[i-1] 
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (!tracker.received(Position::Lt)) {
        MatData.Lt = MatData.Lc;
      }
      tracker.consume(Position::Lc);
    }
    else if (strcmp(argv[i], "-Lt") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &MatData.Lt) != TCL_OK) {
        opserr << OpenSees::PromptValueError
                << "Invalid value for option " << argv[i-1] 
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Lt);
    }
    else if (strcmp(argv[i], "-alpha") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &MatData.alpha) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else if ((strcmp(argv[i], "-alphap") == 0) || (strcmp(argv[i], "-dilatancy") == 0)) {
      // dilatancy parameter
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &MatData.alphap) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else if (strcmp(argv[i], "-Dc") == 0) {
      // compression damage parameter
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &MatData.Dc) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }

    else if (strcmp(argv[i], "-Ftype") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (strcmp(argv[i], "DP") == 0)
        MatData.Ftype = LeeFenvesConcrete::YieldType::DruckerPrager;
      else if (strcmp(argv[i], "BarcaOne") == 0)
        MatData.Ftype = LeeFenvesConcrete::YieldType::BarcaOne;
      else if (strcmp(argv[i], "BarcaJL") == 0)
        MatData.Ftype = LeeFenvesConcrete::YieldType::BarcaJL;
      else {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else if (strcmp(argv[i], "-potential") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if ((strcmp(argv[i], "DP") == 0) || strcmp(argv[i], "DruckerPrager") == 0)
        MatData.potential = LeeFenvesConcrete::PotentialType::DruckerPrager;
      else if ((strcmp(argv[i], "HDP") == 0) || strcmp(argv[i], "Hyperbolic") == 0)
        MatData.potential = LeeFenvesConcrete::PotentialType::HyperbolicDruckerPrager;
      else {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }

    else if (strcmp(argv[i], "-aC") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &MatData.aC) != TCL_OK) {
        opserr << OpenSees::PromptValueError
                << "Invalid value for option " << argv[i-1] 
                << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else {
      positional.insert(i);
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
        case Position::E:
          opserr << "E ";
          break;
        case Position::G:
          opserr << "G ";
          break;
        case Position::K:
          opserr << "K ";
          break;
        case Position::Nu:
          opserr << "nu ";
          break;
        // Yielding
        case Position::PeakCompression:
          opserr << "Fc ";
          break;
        case Position::PeakTension:
          opserr << "Ft ";
          break;
        case Position::Gc:
          opserr << "Gc ";
          break;
        case Position::Gt:
          opserr << "Gt ";
          break;
        case Position::Lc:
          opserr << "Lc ";
          break;

        case Position::Lt:
        case Position::LameLambda:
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
  Fc = -std::abs(Fc);
  Ft =  std::abs(Ft);


  //
  // Create the material
  //
  ModelRegistry *builder = static_cast<ModelRegistry*>(clientData);

  NDMaterial* theMaterial = new LeeFenvesConcrete(tag,
                                                  consts.E,
                                                  consts.nu, 
                                                  Fc, Ft, 
                                                  Gc, Gt,
                                                  MatData.Lc,
                                                  MatData.Lt,
                                                  MatData.alpha,
                                                  MatData.YFtol,
                                                  MatData.RWtol,
                                                  MatData.MaxIter,
                                                  MatData.Ftype,
                                                  MatData.potential,
                                                  MatData.alphap,
                                                  MatData.epsil,
                                                  MatData.dTobT,
                                                  MatData.Dt,
                                                  MatData.aC,
                                                  MatData.Dc,
                                                  MatData.density);

  if (builder->addTaggedObject<NDMaterial>(*theMaterial) != TCL_OK ) {
    // Failed to add; likely due to user passing a tag that already exists. 
    // Free memory and return an error.
    delete theMaterial;
    return TCL_ERROR;
  }
  return TCL_OK;
}
