/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
//
// PY Springs: RWBoulanger and BJeremic
//
#include <Logging.h>
#include <Parsing.h>
#include <Domain.h> // RWB for PyLiq1
#include <PySimple1.h> // RWB
#include <TzSimple1.h> // RWB
#include <QzSimple1.h> // RWB
#include <PySimple2.h>
#include <TzSimple2.h>
#include <QzSimple2.h>
#include <PyLiq1.h> // RWB
#include <TzLiq1.h> // RWB
#include <QzLiq1.h>
#include <PySimple1Gen.h>
#include <TzSimple1Gen.h>
#include <TimeSeries.h>

#include <ModelRegistry.h>

#include <Vector.h>
#include <string.h>

#if defined(_MSC_VER) && !defined(strcasecmp)
#  include <string.h>
#  define strcasecmp _stricmp
#else
#  include <strings.h>
#endif

int seriesTag;

UniaxialMaterial *
TclBasicBuilder_addPyTzQzMaterial(ClientData clientData, Tcl_Interp *interp,
                                  ArgSize argc,
                                  TCL_Char ** const argv, Domain *theDomain)
{
  TimeSeries *theSeries = nullptr;
  ModelRegistry* builder = static_cast<ModelRegistry*>(clientData);

  if (argc < 3) {
    opserr << "WARNING insufficient number of arguments\n";
    return 0;
  }

  int tag;
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << "WARNING invalid uniaxialMaterial tag\n";
    return 0;
  }

  UniaxialMaterial *theMaterial = nullptr;

  //  INSERTING THE EXTRA LINES FOR PySimple1 //////////////////////////

  //////////////////////////////////////////////////////////////////////////////////////////////////
  if ((strcasecmp(argv[1], "PySimple1") == 0) ||
      (strcasecmp(argv[1], "PySimple2") == 0)) {
    if (argc < 7) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: uniaxialMaterial PySimple1 tag? soilType? pult? y50? "
                "drag? dashpot? "
             << OpenSees::SignalMessageEnd;
      return 0;
    }

    int tag, soilType;
    double pult, y50, drag, dashpot;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid uniaxialMaterial PySimple1 tag" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetInt(interp, argv[3], &soilType) != TCL_OK) {
      opserr << "WARNING invalid soilType\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[4], &pult) != TCL_OK) {
      opserr << "WARNING invalid pult\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[5], &y50) != TCL_OK) {
      opserr << "WARNING invalid y50\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[6], &drag) != TCL_OK) {
      opserr << "WARNING invalid drag\n";
      return 0;
    }

    if (argc == 7)
      dashpot = 0.0;

    if (argc > 7) {
      if (Tcl_GetDouble(interp, argv[7], &dashpot) != TCL_OK) {
        opserr << "WARNING invalid dashpot" << OpenSees::SignalMessageEnd;
        return 0;
      }
    }

    // Parsing was successful, allocate the material
    if (strcmp(argv[1], "PySimple1") == 0)
      theMaterial = new PySimple1(tag, MAT_TAG_PySimple1, soilType, pult, y50,
                                  drag, dashpot);
    else
      theMaterial = new PySimple2(tag, MAT_TAG_PySimple1, soilType, pult, y50,
                                  drag, dashpot);

  }

  //  INSERTING THE EXTRA LINES FOR PyLiq1 //////////////////////////

  //////////////////////////////////////////////////////////////////////////////////////////////////
  else if (strcasecmp(argv[1], "PyLiq1") == 0) {
    if (argc < 11) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: uniaxialMaterial PyLiq1 tag? soilType? pult? y50? drag? "
                "dashpot? pRes? solidElem1? solidElem2?"
             << OpenSees::SignalMessageEnd;
      opserr << "or: uniaxialMaterial PyLiq1 tag? soilType? pult? y50? drag? "
                "dashpot? pRes? -timeSeries seriesTag?"
             << OpenSees::SignalMessageEnd;
      return 0;
    }

    int tag, soilType, solidElem1, solidElem2, seriesTag;
    double pult, y50, drag, dashpot, pRes;
    solidElem1 = 0;
    solidElem2 = 0;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid uniaxialMaterial PyLiq1 tag" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetInt(interp, argv[3], &soilType) != TCL_OK) {
      opserr << "WARNING invalid soilType" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[4], &pult) != TCL_OK) {
      opserr << "WARNING invalid pult" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[5], &y50) != TCL_OK) {
      opserr << "WARNING invalid y50\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[6], &drag) != TCL_OK) {
      opserr << "WARNING invalid drag\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[7], &dashpot) != TCL_OK) {
      opserr << "WARNING invalid dashpot\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[8], &pRes) != TCL_OK) {
      opserr << "WARNING invalid pRes\n";
      return 0;
    }
    if (strcmp(argv[9], "-timeSeries") != 0) {
      if (Tcl_GetInt(interp, argv[9], &solidElem1) != TCL_OK) {
        opserr << "WARNING invalid timeSeries\n";
        return 0;
      }

      if (Tcl_GetInt(interp, argv[10], &solidElem2) != TCL_OK) {
        opserr << "WARNING invalid solidElem\n";
        return 0;
      }

      // Parsing was successful, allocate the material
      theMaterial =
          new PyLiq1(tag, MAT_TAG_PyLiq1, soilType, pult, y50, drag, dashpot,
                     pRes, solidElem1, solidElem2, theDomain);
    } else {
      if (Tcl_GetInt(interp, argv[10], &seriesTag) != TCL_OK) {
        opserr << "WARNING time Series\n";
        return 0;
      }

      theSeries = builder->getTypedObject<TimeSeries>(seriesTag);

      // Parsing was successful, allocate the material
      theMaterial = new PyLiq1(tag, MAT_TAG_PyLiq1, soilType, pult, y50, drag,
                               dashpot, pRes, theDomain, theSeries);
    }
  }

  //  INSERTING THE EXTRA LINES FOR QzSimple1   //

  else if ((strcasecmp(argv[1], "QzSimple1") == 0) ||
           (strcasecmp(argv[1], "QzSimple2") == 0)) {

    if (argc < 6) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: uniaxialMaterial QzSimple1 tag? QzType? Qult? z50? "
                "suction? dashpot? "
             << OpenSees::SignalMessageEnd;
      return 0;
    }

    int tag, QzType;
    double Qult, z50, suction, dashpot;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid uniaxialMaterial QzSimple1 tag" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetInt(interp, argv[3], &QzType) != TCL_OK) {
      opserr << "WARNING invalid QzType\n";
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[4], &Qult) != TCL_OK) {
      opserr << "WARNING invalid Qult" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[5], &z50) != TCL_OK) {
      opserr << "WARNING invalid z50" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (argc == 6) {
      suction = 0.0;
      dashpot = 0.0;
    }

    if (argc > 6) {
      if (Tcl_GetDouble(interp, argv[6], &suction) != TCL_OK) {
        opserr << "WARNING invalid suction" << OpenSees::SignalMessageEnd;
        return 0;
      }
      if (Tcl_GetDouble(interp, argv[7], &dashpot) != TCL_OK) {
        opserr << "WARNING invalid dashpot" << OpenSees::SignalMessageEnd;
        return 0;
      }
    }

    // Parsing was successful, allocate the material
    if (strcmp(argv[1], "QzSimple1") == 0)
      theMaterial = new QzSimple1(tag, QzType, Qult, z50, suction, dashpot);
    else
      theMaterial = new QzSimple2(tag, QzType, Qult, z50, suction, dashpot);
  }

  //  INSERTING THE EXTRA LINES FOR QzLiq1 //////////////////////////

  //////////////////////////////////////////////////////////////////////////////////////////////////
  else if (strcasecmp(argv[1], "QzLiq1") == 0) {
    if (argc < 11) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: uniaxialMaterial QzLiq1 tag? qzType? qult? z50? "
                "suction? dashpot? alpha solidElem1? solidElem2?"
             << OpenSees::SignalMessageEnd;
      opserr << "or: uniaxialMaterial QzLiq1 tag? qzType? qult? z50? suction? "
                "dashpot? alpha -timeSeries seriesTag?"
             << OpenSees::SignalMessageEnd;
      return 0;
    }

    int tag, qzType, solidElem1, solidElem2, seriesTag;
    double qult, z50, suction, dashpot, alpha;
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid uniaxialMaterial QzLiq1 tag" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetInt(interp, argv[3], &qzType) != TCL_OK) {
      opserr << "WARNING invalid qzType" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[4], &qult) != TCL_OK) {
      opserr << "WARNING invalid qult" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[5], &z50) != TCL_OK) {
      opserr << "WARNING invalid z50" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[6], &suction) != TCL_OK) {
      opserr << "WARNING invalid suction" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[7], &dashpot) != TCL_OK) {
      opserr << "WARNING invalid dashpot" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[8], &alpha) != TCL_OK) {
      opserr << "WARNING invalid alpha" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (strcmp(argv[9], "-timeSeries") != 0) {
      if (Tcl_GetInt(interp, argv[9], &solidElem1) != TCL_OK) {
        opserr << "WARNING invalid solidElem" << OpenSees::SignalMessageEnd;
        return 0;
      }

      if (Tcl_GetInt(interp, argv[10], &solidElem2) != TCL_OK) {
        opserr << "WARNING invalid solidElem" << OpenSees::SignalMessageEnd;
        return 0;
      }

      // Parsing was successful, allocate the material
      theMaterial = new QzLiq1(tag, qzType, qult, z50, suction, dashpot, alpha,
                               solidElem1, solidElem2, theDomain);
    }
    else {
      if (Tcl_GetInt(interp, argv[10], &seriesTag) != TCL_OK) {
        opserr << "WARNING time Series" << OpenSees::SignalMessageEnd;
        return 0;
      }
      theSeries = builder->getTypedObject<TimeSeries>(seriesTag);
      if (theSeries == nullptr) {
        return 0;
      }

      // Parsing was successful, allocate the material
      theMaterial = new QzLiq1(tag, qzType, qult, z50, suction, dashpot, alpha,
                               theDomain, theSeries);
    }
  }

  //  INSERTING THE EXTRA LINES FOR TzSimple1 //////////////////////////

  //////////////////////////////////////////////////////////////////////////////////////////////////
  else if ((strcasecmp(argv[1], "TzSimple1") == 0) ||
           (strcasecmp(argv[1], "TzSimple2") == 0)) {
    if (argc < 6) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: uniaxialMaterial TzSimple1 tag? tzType? tult? z50? "
                "dashpot? "
             << OpenSees::SignalMessageEnd;
      return 0;
    }

    int tag, tzType;
    double tult, z50, dashpot;
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid uniaxialMaterial TzSimple1 tag" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetInt(interp, argv[3], &tzType) != TCL_OK) {
      opserr << "WARNING invalid tzType" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[4], &tult) != TCL_OK) {
      opserr << "WARNING invalid tult" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[5], &z50) != TCL_OK) {
      opserr << "WARNING invalid z50" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (argc == 6)
      dashpot = 0.0;

    if (argc > 6) {
      if (Tcl_GetDouble(interp, argv[6], &dashpot) != TCL_OK) {
        opserr << "WARNING invalid dashpot" << OpenSees::SignalMessageEnd;
        return 0;
      }
    }

    // Parsing was successful, allocate the material
    if (strcmp(argv[1], "TzSimple1") == 0)
      theMaterial =
          new TzSimple1(tag, MAT_TAG_TzSimple1, tzType, tult, z50, dashpot);
    else
      theMaterial =
          new TzSimple2(tag, MAT_TAG_TzSimple1, tzType, tult, z50, dashpot);
  }

  //  INSERTING THE EXTRA LINES FOR TzLiq1 //////////////////////////

  //////////////////////////////////////////////////////////////////////////////////////////////////
  else if (strcasecmp(argv[1], "TzLiq1") == 0) {
    if (argc < 9) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: uniaxialMaterial TzLiq1 tag? tzType? tult? z50? "
                "dashpot? solidElem1? solidElem2?"
             << OpenSees::SignalMessageEnd;
      opserr << "or: uniaxialMaterial TzLiq1 tag? tzType? tult? z50? dashpot? "
                "-timeSeries seriesTag?"
             << OpenSees::SignalMessageEnd;
      return 0;
    }

    int tag, tzType, solidElem1, solidElem2, seriesTag;
    double tult, z50, dashpot;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid uniaxialMaterial TzLiq1 tag" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetInt(interp, argv[3], &tzType) != TCL_OK) {
      opserr << "WARNING invalid tzType" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[4], &tult) != TCL_OK) {
      opserr << "WARNING invalid tult" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[5], &z50) != TCL_OK) {
      opserr << "WARNING invalid z50" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (Tcl_GetDouble(interp, argv[6], &dashpot) != TCL_OK) {
      opserr << "WARNING invalid dashpot" << OpenSees::SignalMessageEnd;
      return 0;
    }

    if (strcmp(argv[7], "-timeSeries") != 0) {
      if (Tcl_GetInt(interp, argv[7], &solidElem1) != TCL_OK) {
        opserr << "WARNING invalid solidElem" << OpenSees::SignalMessageEnd;
        return 0;
      }

      if (Tcl_GetInt(interp, argv[8], &solidElem2) != TCL_OK) {
        opserr << "WARNING invalid solidElem2" << OpenSees::SignalMessageEnd;
        return 0;
      }

      // Parsing was successful, allocate the material
      theMaterial = new TzLiq1(tag, MAT_TAG_TzLiq1, tzType, tult, z50, dashpot,
                               solidElem1, solidElem2, theDomain);
    } else {
      if (Tcl_GetInt(interp, argv[8], &seriesTag) != TCL_OK) {
        opserr << "WARNING invalid time Series tag" << OpenSees::SignalMessageEnd;
        return 0;
      }
      theSeries = builder->getTypedObject<TimeSeries>(seriesTag);

      // Parsing was successful, allocate the material
      theMaterial = new TzLiq1(tag, MAT_TAG_TzLiq1, tzType, tult, z50, dashpot,
                               theDomain, theSeries);
    }
  }

  return theMaterial;
}
