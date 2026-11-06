//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
#include <cstring>
#include <set>

#include <Logging.h>
#include <Parsing.h>
#include <ArgumentTracker.h>
#include <ModelRegistry.h>
#include <CapPlasticity.h>
#include <DruckerPlasticity02.h>
#include "isotropy.h"

int
XaraMatCmd_DruckerPrager02(ClientData clientData,
                            Tcl_Interp *interp,
                            ArgSize argc,
                            TCL_Char ** const argv)
{
  // Positional compatibility:
  //   type tag ndm rho G K <X D W R gamma theta beta alpha T tol>
  // Keyword elasticity accepts any two independent isotropic constants;
  // -lambda is Lame's parameter, while -gamma is the cap envelope parameter.
  if (clientData == nullptr || argc < 3) {
    opserr << OpenSees::PromptParseError
           << "usage: nDMaterial "
           << (argc > 1 ? argv[1] : "CapPlasticity|DruckerPlasticity02")
           << " tag ndm rho G K <X D W R gamma theta beta alpha T tol> "
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  const bool legacy = std::strcmp(argv[1], "CapPlasticity") == 0;
  if (!legacy && std::strcmp(argv[1], "DruckerPlasticity02") != 0) {
    opserr << OpenSees::PromptValueError << "Unknown material type " << argv[1]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  int tag, ndm = 3;
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "Invalid tag " << argv[2]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  enum class Position {
    Ndm, Density, G, K, X, D, W, R, Gamma, Theta, Beta, Alpha, T, Tol, End
  };
  ArgumentTracker<Position> tracker;
  double density = 0.0;
  double G;
  double K;
  // Optional cap parameters retain the original CapPlasticity defaults.
  double X = 1.1032e8, D = 4.6412e-10, W = 0.42, R = 4.43;
  double gamma = 7.9979e6, theta = 0.11, beta = 6.3816e-8;
  double alpha = 2.6614e7, T = -2.0684e6, tol = 1.0e-10;
  DruckerPlasticity02::CapType cap_type = DruckerPlasticity02::CapType::Modified;
  DruckerPlasticity02::HardeningType hard_type = DruckerPlasticity02::HardeningType::Associative;
  bool restrict_kappa = false;

  //
  // 1. Keyword arguments
  //

  // Parse any two independent elastic-isotropic constants.
  IsotropicConstants elastic{};
  IsotropicParse iso{elastic, 2};
  if (XaraCmd_setIsotropicParameters((ClientData)&iso, interp, argc, argv) == TCL_OK) {
    G = elastic.G;
    K = elastic.K;
    tracker.consume(Position::G);
    tracker.consume(Position::K);
  }

  std::set<int> positional;
  for (int i = 3; i < argc; ++i) {
    if (iso.positions.find(i) != iso.positions.end()) {
      continue;
    }
    else if (std::strcmp(argv[i], "-ndm") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetInt(interp, argv[i], &ndm) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Ndm);
    }
    else if (std::strcmp(argv[i], "-rho") == 0 || std::strcmp(argv[i], "-density") == 0) {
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
    else if (std::strcmp(argv[i], "-Xo") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &X) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::X);
    }
    else if (std::strcmp(argv[i], "-D") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &D) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::D);
    }
    else if (std::strcmp(argv[i], "-W") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &W) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::W);
    }
    else if (std::strcmp(argv[i], "-R") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &R) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::R);
    }
    else if (std::strcmp(argv[i], "-gamma") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &gamma) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Gamma);
    }
    else if ((std::strcmp(argv[i], "-theta") == 0) || (std::strcmp(argv[i], "-alpha0") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &theta) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Theta);
    }
    else if (std::strcmp(argv[i], "-beta") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &beta) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Beta);
    }
    else if (std::strcmp(argv[i], "-alpha") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &alpha) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::Alpha);
    }
    else if (std::strcmp(argv[i], "-T") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &T) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid " << &argv[i-1][1] << " value " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Position::T);
    }
    else if (std::strcmp(argv[i], "-tol") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[i], &tol) != TCL_OK) {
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
  if (!legacy) {
    // allow fallback to defaults
    if (!tracker.received(Position::Ndm))
      tracker.consume(Position::Ndm);
    if (!tracker.received(Position::Density))
      tracker.consume(Position::Density);
    if (!tracker.received(Position::Tol))
      tracker.consume(Position::Tol);
  }

  //
  // 2. Positional arguments
  //
  for (int i : positional) {
    switch (tracker.current()) {
      case Position::Ndm:
        if (Tcl_GetInt(interp, argv[i], &ndm) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid ndm value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Density:
        if (Tcl_GetDouble(interp, argv[i], &density) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid density value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::G:
        if (Tcl_GetDouble(interp, argv[i], &G) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid G value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::K:
        if (Tcl_GetDouble(interp, argv[i], &K) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid K value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::X:
        if (Tcl_GetDouble(interp, argv[i], &X) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid X value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::D:
        if (Tcl_GetDouble(interp, argv[i], &D) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid D value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::W:
        if (Tcl_GetDouble(interp, argv[i], &W) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid W value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::R:
        if (Tcl_GetDouble(interp, argv[i], &R) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid R value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Gamma:
        if (Tcl_GetDouble(interp, argv[i], &gamma) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid gamma value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Theta:
        if (Tcl_GetDouble(interp, argv[i], &theta) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid theta value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Beta:
        if (Tcl_GetDouble(interp, argv[i], &beta) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid beta value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Alpha:
        if (Tcl_GetDouble(interp, argv[i], &alpha) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid alpha value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::T:
        if (Tcl_GetDouble(interp, argv[i], &T) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid T value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::Tol:
        if (Tcl_GetDouble(interp, argv[i], &tol) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid tol value " << argv[i]
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        break;
      case Position::End:
        opserr << OpenSees::PromptParseError << "Unexpected argument " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
    }
    tracker.consume(tracker.current());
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
  if (ndm != 2 && ndm != 3) {
    opserr << OpenSees::PromptValueError << "ndm must be 2 or 3"
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  NDMaterial *material = nullptr;
  if (legacy)
    material = new CapPlasticity(tag, G, K, density, X, D, W, R, gamma,
                                theta, beta, alpha, T, ndm, tol);
  else {
    material = new DruckerPlasticity02(tag, G, K, density, X, D, W, R, gamma,
                                      theta, beta, alpha, T, 
                                      restrict_kappa,
                                      hard_type,
                                      cap_type, tol);
  }

  ModelRegistry *builder = static_cast<ModelRegistry*>(clientData);
  if (builder->addTaggedObject<NDMaterial>(*material) != TCL_OK) {
    delete material;
    return TCL_ERROR;
  }
  return TCL_OK;
}
