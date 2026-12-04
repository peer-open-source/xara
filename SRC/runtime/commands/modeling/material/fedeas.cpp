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
//
#include <tcl.h>
#include <Logging.h>
#include <Parsing.h>
#include <ModelRegistry.h>
#include <ArgumentTracker.h>
#include <string.h>

#if defined(_MSC_VER) && !defined(strcasecmp)
#  define strcasecmp _stricmp
#else
#  include <strings.h>
#endif

#include <Steel01.h>
#include <Steel01Thermal.h>
#include <Steel2.h>
#include <Steel02.h>
#include <SteelGPF.h>
#include <Steel02Thermal.h>

#include <Concrete01.h>
#include <Concrete02.h>
#include <Concrete04.h>

using namespace Xara;


template <typename Positions>
static int
FedeasConcrParse(ClientData clientData, Tcl_Interp *interp,
                  ArgSize argc, TCL_Char ** const argv)
{

  ModelRegistry *builder = static_cast<ModelRegistry *>(clientData);

  ArgumentTracker<Positions> tracker;
  std::set<int> positional;


  int tag;
  // Piecewise, Todeschini
  double fpc, epsc0, fpcu=0.0, epscu=0.0;
  // Popovics/Mander (Concrete04)
  double Ec = 0.0;
  //
  double rat=0.1, ft=0, Ets=0;
  double density = 0.0;
  // Concrete04
  double beta = 0.1;
  double epstu = 0.0;

  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << "WARNING invalid uniaxialMaterial tag\n";
    return TCL_ERROR;
  }

  for (int i=2; i<argc; i++) {
    if ((strcasecmp(argv[i], "-fpc") == 0) || 
        (strcasecmp(argv[i], "-Fc") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &fpc) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (tracker.contains(Positions::ft))
        ft = 0.1*fpc;
      tracker.consume(Positions::fpc);
    }
    else if ((strcmp(argv[i], "-epsc0") == 0) || 
             (strcmp(argv[i], "-ec0") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &epsc0) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::epsc0);
    }
    else if (strcasecmp(argv[i], "-fpcu") == 0 || strcasecmp(argv[i], "-Fcu") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &fpcu) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::fpcu);
    }
    else if (strcmp(argv[i], "-epscu") == 0 || strcmp(argv[i], "-ecu") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &epscu) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::epscu);
    }
    else if (strcasecmp(argv[i], "-Ft") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &ft) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::ft);
    }
    else if ((strcmp(argv[i], "-Ec") == 0) || (strcmp(argv[i], "-E") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &Ec) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::Ec);
    }
    else if (strcmp(argv[i], "-Ets") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &Ets) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::Ets);
    }
    else if (strcmp(argv[i], "-rat") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &rat) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::rat);
    }
    else if ((strcmp(argv[i], "-density") == 0) || (strcmp(argv[i], "-rho") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &density) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else if (strcmp(argv[i], "-beta") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &beta) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::beta);
    }
    else if (strcmp(argv[i], "-epstu") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &epstu) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::epstu);
    }
    else 
      positional.insert(i);
  }


  for (int i: positional) {
    if (tracker.current() == Positions::EndRequired)
      tracker.increment();

    switch (tracker.current()) {
      case Positions::Tag :
        if (Tcl_GetInt(interp, argv[i], &tag) != TCL_OK) {
          opserr << "Invalid tag " << argv[i] << "\n";
          return TCL_ERROR;
        }
        tracker.consume(Positions::Tag);
        break;
      
      case Positions::fpc:
        if (ReadFloat(interp, argv[i], &fpc) != TCL_OK) {
          opserr << "Invalid value for Fc " << argv[i] << "\n";
          return TCL_ERROR;
        }
        tracker.consume(Positions::fpc);
        break;
      case Positions::epsc0:
        if (ReadFloat(interp, argv[i], &epsc0) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for ec0 " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::epsc0);
        break;
      case Positions::fpcu:
        if (ReadFloat(interp, argv[i], &fpcu) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for Fcu " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::fpcu);
        break;
      case Positions::epscu:
        if (ReadFloat(interp, argv[i], &epscu) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for ecu " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::epscu);
        break;
      case Positions::rat:
        if (ReadFloat(interp, argv[i], &rat) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for option " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::rat);
        break;
      case Positions::ft:
        if (ReadFloat(interp, argv[i], &ft) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for option " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::ft);
        break;
      case Positions::Ets:
        if (ReadFloat(interp, argv[i], &Ets) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for option " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::Ets);
        break;
      
      case Positions::Ec:
        if (ReadFloat(interp, argv[i], &Ec) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for option " << argv[i] << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::Ec);
        break;

      // Concrete04
      case Positions::beta:
        if (ReadFloat(interp, argv[i], &beta) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for beta " 
                 << argv[i] 
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::beta);
        break;

      case Positions::epstu:
        if (ReadFloat(interp, argv[i], &epstu) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "Invalid value for epstu " 
                 << argv[i] 
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        tracker.consume(Positions::epstu);
        break;

      case Positions::EndRequired:
        // This will not be reached
        break;

      case Positions::End:
        opserr << "Invalid value for option " << argv[i] << "\n";
        return TCL_ERROR;
    }
  }

  if (tracker.current() < Positions::EndRequired) {
    opserr << "Missing required arguments: ";
    while (tracker.current() != Positions::End) {
      switch (tracker.current()) {
        case Positions::fpc:
          opserr << "Fc ";
          break;
        case Positions::epsc0:
          opserr << "epsc0 ";
          break;
        case Positions::fpcu:
          opserr << "Fcu ";
          break;
        case Positions::epscu:
          opserr << "epscu ";
          break;
        case Positions::rat:
          opserr << "rat ";
          break;
        case Positions::ft:
          opserr << "ft ";
          break;
        case Positions::Ets:
          opserr << "Ets ";
          break;
        case Positions::EndRequired:
        case Positions::End:
        default:
          break;
      }
    
      if (tracker.current() == Positions::End)
        break;

      tracker.consume(tracker.current());
    }
    opserr << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  //
  //
  //
  if (fpcu > 0.0) {
    fpcu *= -1;
    // opswrn << OpenSees::SignalWarning <<  "Fcu should be negative\n";
  }

  //
  //
  //
  UniaxialMaterial *theMaterial = nullptr;
  if (strcasecmp(argv[1], "Concrete1") == 0 ||
      strcasecmp(argv[1], "Concrete01") == 0) {

    theMaterial = new Concrete01(tag, fpc, epsc0, fpcu, epscu, density);
  }

  else if ((strcmp(argv[1], "concr2") == 0) ||
           (strcasecmp(argv[1], "Concrete02") == 0)) {
    theMaterial = new Concrete02(tag, fpc, epsc0, fpcu, epscu, rat, ft, Ets, density);
  }
  else if ((strcasecmp(argv[1], "Concrete04") == 0)) {
    theMaterial = new Concrete04(tag, fpc, epsc0, epscu, Ec, fpcu, ft, epstu, beta, density);
  }

  if (theMaterial == nullptr)
    return TCL_ERROR;

  return builder->addTaggedObject<UniaxialMaterial>(*theMaterial);
}


template <typename Positions>
static int
FedeasSteelParse(ClientData clientData, Tcl_Interp *interp,
                  ArgSize argc, TCL_Char ** const argv)
{
  ModelRegistry *builder = static_cast<ModelRegistry *>(clientData);

  ArgumentTracker<Positions> tracker;
  std::set<int> positional;

  UniaxialMaterial *theMaterial = nullptr;

  int tag;
  double fy, E, b;

  double   a1 = 0.0,
           a2 = 1.0,
           a3 = 0.0,
           a4 = 1.0;
  double   R0 = 15.0,
          cR1 = 0.925,
          cR2 = 0.15;
  
  if (strstr(argv[1], "Steel01") != nullptr) {
    a2 = 55.0;
    a4 = 55.0;
  }

  SteelGPF::Hardening HM = SteelGPF::Hardening::Filippou83;
  
  double sigini = 0.0, density = 0.0;

  for (int i=2; i<argc; i++) {
    if ((strcasecmp(argv[i], "-fy") == 0) ||
        strcasecmp(argv[i], "-Fy") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &fy) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::fy);
    }
    else if (strcmp(argv[i], "-E") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &E) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::E);
    }
    else if (strcmp(argv[i], "-b") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &b) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::b);
    }
    else if (strcmp(argv[i], "-R0") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &R0) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::R0);
    }
    else if (strcmp(argv[i], "-cR1") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &cR1) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::cR1);
    }
    else if (strcmp(argv[i], "-cR2") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &cR2) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::cR2);
    }
    else if (strcmp(argv[i], "-a1") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &a1) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::a1);
    }
    else if (strcmp(argv[i], "-a2") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &a2) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::a2);
    }
    else if (strcmp(argv[i], "-a3") == 0) {
      if (++i >= argc) {
        opserr << "Missing value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &a3) != TCL_OK) {
        opserr << "Invalid value for option " << argv[i-1] << "\n";
        return TCL_ERROR;
      }
      tracker.consume(Positions::a3);
    }
    else if (strcmp(argv[i], "-a4") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &a4) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::a4);
    }
    else if (strcmp(argv[i], "-sig0") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &sigini) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      tracker.consume(Positions::sig0);
    }
    else if ((strcmp(argv[i], "-density") == 0) || (strcmp(argv[i], "-rho") == 0)) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i], &density) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else if (strcmp(argv[i], "-hardening") == 0) {
      if (++i >= argc) {
        opserr << OpenSees::PromptValueError
               << "Missing value for option " << argv[i-1] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (strcmp(argv[i], "Filippou83") == 0) {
        HM = SteelGPF::Hardening::Filippou83;
      } else if (strcmp(argv[i], "PowerRange") == 0) {
        HM = SteelGPF::Hardening::PowerRange;
      } else {
        opserr << OpenSees::PromptValueError
               << "Invalid value for option " << argv[i-1] 
               << ": " << argv[i]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }
    else
      positional.insert(i);
  }

  //
  // Positional arguments
  //
  for (int i : positional) {

    if (tracker.current() == Positions::EndRequired)
      tracker.increment();

    switch (tracker.current()) {
      case Positions::Tag:
        if (Tcl_GetInt(interp, argv[i], &tag) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid tag.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::fy :
        if (ReadFloat(interp, argv[i], &fy) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid Fy.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::E:
        if (ReadFloat(interp, argv[i], &E) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid E.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::b:
        if (ReadFloat(interp, argv[i], &b) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid b.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::R0:
        if (ReadFloat(interp, argv[i], &R0) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid R0.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::cR1:
        if (ReadFloat(interp, argv[i], &cR1) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid cR1.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::cR2:
        if (ReadFloat(interp, argv[i], &cR2) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid cR2.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::a1:
        if (ReadFloat(interp, argv[i], &a1) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid a1.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::a2:
        if (ReadFloat(interp, argv[i], &a2) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid a2.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::a3:
        if (ReadFloat(interp, argv[i], &a3) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid a3.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::a4:
        if (ReadFloat(interp, argv[i], &a4) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid a4.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;
      case Positions::sig0:
        if (ReadFloat(interp, argv[i], &sigini) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid sig0.\n";
          return TCL_ERROR;
        }
        tracker.increment();
        break;

      case Positions::EndRequired:
        // This will not be reached
        break;

      case Positions::End:
        opserr << OpenSees::PromptValueError 
               << "unexpected argument " << argv[i] 
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
    }
  }

  // Check all required arguments are present
  if (tracker.current() < Positions::EndRequired) {
    opserr << OpenSees::PromptValueError << "missing required arguments: ";
    while (tracker.current() != Positions::EndRequired) {
      switch (tracker.current()) {
        case Positions::Tag :
          opserr << "tag ";
          break;
        case Positions::fy:
          opserr << "Fy ";
          break;
        case Positions::E:
          opserr << "E ";
          break;
        case Positions::b:
          opserr << "b ";
          break;
        case Positions::R0:
          opserr << "R0 ";
          break;
        case Positions::cR1:
          opserr << "cR1 ";
          break;
        case Positions::cR2:
          opserr << "cR2 ";
          break;
        case Positions::a1:
          opserr << "a1 ";
          break;
        case Positions::a2:
          opserr << "a2 ";
          break;
        case Positions::a3:
          opserr << "a3 ";
          break;
        case Positions::a4:
          opserr << "a4 ";
          break;
        case Positions::sig0:
          opserr << "sig0 ";
          break;

        case Positions::EndRequired:
        case Positions::End:
        default:
          break;
      }

      if (tracker.current() == Positions::EndRequired)
        break;

      tracker.consume(tracker.current());
    }

    opserr << OpenSees::SignalMessageEnd;

    return TCL_ERROR;
  }


  if (strcmp(argv[1], "Steel1") == 0 || 
      strcasecmp(argv[1], "Steel01") == 0) {
    theMaterial = new Steel01(tag, fy, E, b, a1, a2, a3, a4, density);
  }

  else if (strcmp(argv[1], "Steel01Thermal") == 0) {
    theMaterial = new Steel01Thermal(tag, fy, E, b, a1, a2, a3, a4);
  }

  else if ((strcmp(argv[1], "Steel2") == 0)) {
    theMaterial = new Steel2(tag, fy, E, b, R0, cR1, cR2, a1, a2, a3, a4);
  }

  else if ((strcasecmp(argv[1], "Steel02") == 0) || (strcmp(argv[1], "Steel03") == 0)) {
    theMaterial = new Steel02(tag, 
                              fy, E, b, 
                              R0, cR1, cR2,
                              a1, a2, a3, a4, 
                              sigini, density);
  }
  else if ((strcasecmp(argv[1], "SteelGPF") == 0)) {
    theMaterial = new SteelGPF(tag, fy, E, b, R0, cR1, cR2, a1, a2, a3, a4, HM, sigini, density);
  }

  else if ((strcasecmp(argv[1], "Steel02Thermal") == 0)) {
    theMaterial = new Steel02Thermal(tag, fy, E, b, R0, cR1, cR2);
  }

  if (theMaterial == nullptr)
    return TCL_ERROR;

  return builder->addTaggedObject<UniaxialMaterial>(*theMaterial);
}


int
XaraMatCmd_newFedeasSteel(ClientData clientData, Tcl_Interp *interp,
                          ArgSize argc, TCL_Char ** const argv)
{
  // 
  // uniaxialMaterial Steel03  tag? Fy? E0? b? r? cR1 cR2?  <a1? a2? a3? a4?>
  // uniaxialMaterial SteelMPF tag? sigyieldp? sigyieldn? E0? bp? bn? R0? cR1? cR2? <a1? a2? a3? a4?>
  // uniaxialMaterial SteelMP tag? fy? E0? b? <coeffR1?  coeffR2? a1? a2?>

  if (strcmp(argv[1], "Steel01") == 0 ||
      strcmp(argv[1], "Steel01Thermal") == 0 ||
      strcmp(argv[1], "Steel1") == 0) {

    // uniaxialMaterial Steel01 tag? fy? E? b? <a1? a2? a3? a4?>
    enum class Positions: int {
      Tag,
      fy, E, b,       EndRequired, 
      a1, a2, a3, a4, End,
      R0, cR1, cR2, sig0
    };

    return FedeasSteelParse<Positions>(clientData, interp, argc, argv);
  }

  else if ((strcasecmp(argv[1], "Steel02") == 0) || 
           (strcmp(argv[1],    "Steel2") == 0) || 
           (strcmp(argv[1],    "Steel03") == 0) || 
           (strcmp(argv[1],    "Steel02Thermal") == 0) || 
           (strcmp(argv[1],    "SteelMP") == 0) ||
           (strcmp(argv[1],    "SteelGPF") == 0)
  ) {
    
    // uniaxialMaterial Steel02 $tag $Fy $E $b $R0 $cR1 $cR2 <$a1 $a2 $a3 $a4 $sigInit>
    enum class Positions: int {
      Tag,
        fy, E, b,
      EndRequired, 
        R0, cR1, cR2, a1, a2, a3, a4, sig0,
      End
    };
    return FedeasSteelParse<Positions>(clientData, interp, argc, argv);
  }

  return TCL_ERROR;
}


int
TclCommand_newFedeasConcrete(ClientData clientData, Tcl_Interp *interp,
                             ArgSize argc, TCL_Char ** const argv)
{

  if (strcasecmp(argv[1], "Concrete01") == 0 ||
      strcmp(argv[1], "Concrete1") == 0) {

    // uniaxialMaterial Concrete01 tag? fpc? epsc0? fpcu? epscu?
    enum class Positions: int {
      Tag,
        fpc, epsc0, fpcu, epscu,  
      EndRequired, 
      End,
        rat, ft, Ets, Ec, beta, epstu
    };

    return FedeasConcrParse<Positions>(clientData, interp, argc, argv);
  }

  else if ((strcasecmp(argv[1], "Concrete02") == 0) || 
           (strcmp(argv[1], "Concrete2") == 0) || 
           (strcmp(argv[1], "Concrete02Thermal") == 0)
  ) {
    
    // uniaxialMaterial Concrete02 tag? fpc? epsc0? fpcu? epscu? rat? ft? Ets?
    enum class Positions: int {
      Tag,
        fpc, epsc0, fpcu, epscu, 
      EndRequired,
        rat, ft, Ets, 
      End,
        Ec, beta, epstu
    };
    return FedeasConcrParse<Positions>(clientData, interp, argc, argv);
  }

  else if ((strcasecmp(argv[1], "Concrete04") == 0) ) {

    // uniaxialMaterial Concrete04 tag? fpc? epsc0? epscu? Ec0? <ft? etu? <beta?> >
    enum class Positions: int {
      Tag,
        fpc, epsc0, epscu, Ec,
      EndRequired,
        ft, epstu, beta,
      End,
        fpcu, rat, Ets
    };
    return FedeasConcrParse<Positions>(clientData, interp, argc, argv);
  }
  return TCL_ERROR;
}

