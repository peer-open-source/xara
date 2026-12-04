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
#include <Parsing.h>
#include <Logging.h>
#include <ModelRegistry.h>
#include <Concrete06.h>              // LMS
#include <Concrete07.h>              // JDW


int
TclCommand_newUniaxialConcrete06(ClientData cd, Tcl_Interp* interp, ArgSize argc, TCL_Char ** const argv)
{
  UniaxialMaterial *theMaterial = nullptr;
  if (argc < 12) {
    opserr << "WARNING insufficient arguments\n";
    opserr
        << "Want: uniaxialMaterial Concrete06 tag? fc? eo? r? k? alphaC? "
            "fcr? ecr? b? alphaT?"
        << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  int tag;

  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << "WARNING invalid uniaxialMaterial Concrete06 tag" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  // Read required material parameters
  double fc, eo, r, k, fcr, ecr, b, alphaC, alphaT;

  if (Tcl_GetDouble(interp, argv[3], &fc) != TCL_OK) {
    opserr << "WARNING invalid fc" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[4], &eo) != TCL_OK) {
    opserr << "WARNING invalid eo" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[5], &r) != TCL_OK) {
    opserr << "WARNING invalid r" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[6], &k) != TCL_OK) {
    opserr << "WARNING invalid k" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[7], &alphaC) != TCL_OK) {
    opserr << "WARNING invalid alphaC" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[8], &fcr) != TCL_OK) {
    opserr << "WARNING invalid fcr" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[9], &ecr) != TCL_OK) {
    opserr << "WARNING invalid ecr" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[10], &b) != TCL_OK) {
    opserr << "WARNING invalid b" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[11], &alphaT) != TCL_OK) {
    opserr << "WARNING invalid alphaT" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  // Parsing was successful, allocate the material
  theMaterial = new Concrete06(tag, fc, eo, r, k, alphaC, fcr, ecr, b, alphaT);

  return ((ModelRegistry*)cd)->addTaggedObject<UniaxialMaterial>(*theMaterial);
}


int
TclCommand_newUniaxialConcrete07(ClientData cd, Tcl_Interp* interp, ArgSize argc, TCL_Char ** const argv)
{
  UniaxialMaterial *theMaterial = 0;
  // Check to see if there are enough arquements
  if (argc < 11) {
    opserr << "WARNING: Insufficient arguments\n";
    opserr << "Want: uniaxialMaterial Concrete07 tag? fpc? epsc0? Ec? fpt? "
              "epst0? xcrp? xcrn? r?\n";
    return TCL_ERROR;
  }

  int tag;

  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << "WARNING: Invalid uniaxial Concrete07 tag\n";
    return TCL_ERROR;
  }

  // Read in the faluves required for the model
  double fpc, epsc0, Ec, fpt, epst0, xcrp, xcrn, r;

  if (Tcl_GetDouble(interp, argv[3], &fpc) != TCL_OK) {
    opserr << "WARNING: Invalid peak compression stress" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[4], &epsc0) != TCL_OK) {
    opserr << "WARNING: Invalid peak compression strain" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[5], &Ec) != TCL_OK) {
    opserr << "WARNING: Invalid Young's Modulus" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[6], &fpt) != TCL_OK) {
    opserr << "WARNING: Invalid peak tension stress" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[7], &epst0) != TCL_OK) {
    opserr << "WARNING: Invalid peak tension strain" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[8], &xcrp) != TCL_OK) {
    opserr
        << "WARNING: Invalid critical nondimensional strain in tension" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[9], &xcrn) != TCL_OK) {
    opserr << "WARNING: Invalid critical nondimensional strain in "
              "compression" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[10], &r) != TCL_OK) {
    opserr << "WARNING: Invalid value for r" << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  // Parsing was successful, allocate the material
  theMaterial = new Concrete07(tag, fpc, epsc0, Ec, fpt, epst0, xcrp, xcrn, r);

  return ((ModelRegistry*)cd)->addTaggedObject<UniaxialMaterial>(*theMaterial);
}   
