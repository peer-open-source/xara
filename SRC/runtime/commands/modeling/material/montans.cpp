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
#include <cstring>
#include <set>

#include <Logging.h>
#include <Parsing.h>
#include <ArgumentTracker.h>
#include <ModelRegistry.h>

#include <switching/MisesBoundingSurface.h>
#include "isotropy.h"

int
XaraMatCmd_MisesBoundingSurface(ClientData clientData,
                            Tcl_Interp *interp,
                            ArgSize argc,
                            TCL_Char ** const argv)
{
  if (clientData == nullptr || argc < 3) {
    opserr << OpenSees::PromptParseError
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  int tag;
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "Invalid tag " << argv[2]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  enum class Position {
      G, K,
      Fy,
      Hy, h, m, H0,
    EndRequired,
      Fs, Density,
      Tol, 
    End
  };

  ArgumentTracker<Position> tracker;
  double density = 0.0;

  struct MatData {
    double Fy;
    double Fs;
    double Hy;
    double h;
    double m = 1.0;
    double H0;
    double tol = 1e-10;
    MisesBoundingSurface::CurveType curve = MisesBoundingSurface::CurveType::Exponential;
  } m_data;

  //
  // 1. Keyword arguments
  //

  // Parse any two independent elastic-isotropic constants.
  IsotropicConstants elastic{};
  IsotropicParse iso{elastic, 2};
  if (XaraCmd_setIsotropicParameters((ClientData)&iso, interp, argc, argv) == TCL_OK) {
    tracker.consume(Position::G);
    tracker.consume(Position::K);
  }

  std::set<int> positional;
  for (int i = 3; i < argc; ++i) {
    // Check if this argument was already handled by the isotropic parser
    if (iso.positions.find(i) != iso.positions.end()) {
      continue;
    }
    else if (std::strcmp(argv[i], "-density") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &density) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Density);
    }
    else if (std::strcmp(argv[i], "-Fy") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.Fy) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Fy);

      if (!tracker.received(Position::Fs)) {
        m_data.Fs = m_data.Fy;
      }
    }
    else if (std::strcmp(argv[i], "-Fs") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.Fs) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Fs);
    }
    else if (std::strcmp(argv[i], "-Hy") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.Hy) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Hy);
    }
    else if (std::strcmp(argv[i], "-h") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.h) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::h);
    }
    else if (std::strcmp(argv[i], "-m") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.m) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::m);
    }
    else if (std::strcmp(argv[i], "-H0") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.H0) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::H0);
    }
    else if (std::strcmp(argv[i], "-tol") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &m_data.tol) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Tol);
    }
    else if (std::strcmp(argv[i], "-E") == 0 ||
             std::strcmp(argv[i], "-youngs-modulus") == 0 ||
             std::strcmp(argv[i], "-G") == 0 ||
             std::strcmp(argv[i], "-shear-modulus") == 0 ||
             std::strcmp(argv[i], "-mu") == 0 ||
             std::strcmp(argv[i], "-K") == 0 ||
             std::strcmp(argv[i], "-bulk-modulus") == 0 ||
             std::strcmp(argv[i], "-nu") == 0 ||
             std::strcmp(argv[i], "-poissons-ratio") == 0 ||
             std::strcmp(argv[i], "-lambda") == 0 ||
             std::strcmp(argv[i], "-lame-lambda") == 0) {
      // Elastic options reach here only when the isotropic parse failed.
      opserr << OpenSees::PromptParseError
             << "Expected two independent elastic parameters"
             << OpenSees::SignalMessageEnd;
      return TCL_ERROR;
    }
    else {
      positional.insert(i);
    }
  }


  //
  // 3. Check for required arguments
  //
  if (!tracker.received(Position::G) || !tracker.received(Position::K)) {
    opserr << OpenSees::PromptParseError
           << "Missing elastic parameters: specify positional G K or two elastic keywords"
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }
  if (tracker.current() < Position::EndRequired) {
    opserr << OpenSees::PromptParseError
           << "Missing required arguments: ";
    while (tracker.current() != Position::EndRequired) {
      switch (tracker.current()) {
        case Position::Fy:
          opserr << "Fy ";
          break;
        case Position::Hy:
          opserr << "Hy ";
          break;
        case Position::h:
          opserr << "h ";
          break;
        case Position::m:
          opserr << "m ";
          break;
        case Position::H0:
          opserr << "H0 ";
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

  NDMaterial *material = nullptr;
  
  if (std::strcmp(argv[1], "MisesBoundingSurface") == 0) {
    material = new MisesBoundingSurface(tag,
                                        elastic.E, elastic.nu,
                                        std::sqrt(2./3.)*m_data.Fs,
                                        std::sqrt(2./3.)*m_data.Fy,
                                        m_data.Hy,
                                        m_data.curve,
                                        m_data.h, m_data.m,
                                        m_data.H0,
                                        density, 
                                        m_data.tol
    );
  }


  ModelRegistry *builder = static_cast<ModelRegistry*>(clientData);
  if (builder->addTaggedObject<NDMaterial>(*material) != TCL_OK) {
    delete material;
    return TCL_ERROR;
  }
  return TCL_OK;
}
