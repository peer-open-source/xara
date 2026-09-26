//===----------------------------------------------------------------------===//
//
//                                   xara
//
//===----------------------------------------------------------------------===//
//                              https://xara.so
//===----------------------------------------------------------------------===//
//
// Description: This file contains the function invoked when the user 
// invokes the nDMaterial command in the interpreter.
//
// Developed by:
//   Frank McKenna (fmckenna@ce.berkeley.edu)
//   Gregory L. Fenves (fenves@ce.berkeley.edu)
//   Filip C. Filippou (filippou@ce.berkeley.edu)
//
// With extensive contributions from
//   Boris Jeremic    (jeremic@ucdavis.edu)
//   Zaohui Yang      (zhyang@ucdavis.edu)
//   Zhao Cheng       (zcheng@ucdavis.edu)
//
//===----------------------------------------------------------------------===//
#include "material.hpp"
#include <ModelRegistry.h>
#include <elementAPI.h>
#include <tcl.h>
#include <packages.h>
#include <string.h>

#include <MultiaxialCyclicPlasticity.h> // Gang Wang


// start Yuli Huang & Xinzheng Lu
#include <PlateFromPlaneStressMaterial.h>
#include <ConcreteS.h>
#include <PlaneStressUserMaterial.h>
// end Yuli Huang & Xinzheng Lu

#include <PlateFromPlaneStressMaterialThermal.h>
#include <CapPlasticity.h>           // Quan Gu & ZhiJian Qiu  2013

#include <BeamFiberMaterial.h>
#include <ConcreteMcftNonLinear5.h>
#include <ConcreteMcftNonLinear7.h>


#if defined(OPSDEF_Material_FEAP)
NDMaterial *TclBasicBuilder_addFeapMaterial(ClientData clientData,
                                            Tcl_Interp *interp, int argc,
                                            TCL_Char ** const argv);
#endif // _OPS_Material_FEAP


typedef struct ndMaterialPackageCommand {
  char *funcName;
  void *(*funcPtr)();
  struct ndMaterialPackageCommand *next;
} NDMaterialPackageCommand;

static NDMaterialPackageCommand *theNDMaterialPackageCommands = nullptr;



int
XaraCmd_nDMaterial(ClientData clientData, Tcl_Interp *interp,
                    ArgSize argc, TCL_Char ** const argv)
{
  using OpenSees::Library::MaterialLibrary;

  ModelRegistry *builder = static_cast<ModelRegistry*>(clientData);

  if (argc < 2) {
    opserr << OpenSees::PromptValueError
           << "missing material type"
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }


  {
    auto tcl_cmd = MaterialLibrary.find(std::string(argv[1]));
    if (tcl_cmd != MaterialLibrary.end()) {
      return (*tcl_cmd->second)(clientData, interp, argc, &argv[0]);
    }
  }

  G3_Runtime *rt = G3_getRuntime(interp);
  OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, 0);

  // Pointer to an ND material that will be added to the model builder
  NDMaterial *theMaterial = nullptr;

  if (argc < 3) {
    opserr << OpenSees::PromptValueError
           << "missing argument tag"
           << "\n";
    return TCL_ERROR;
  }
  auto tcl_cmd = OpenSees::OldMaterialCommands.find(std::string(argv[1]));
  if (tcl_cmd != OpenSees::OldMaterialCommands.end()) {
    void* theMat = (*tcl_cmd->second)(rt, argc, &argv[0]);
    if (theMat != nullptr)
      theMaterial = (NDMaterial *)theMat;
    else
      return TCL_ERROR;
  }

  //
  //  MultiAxialCyclicPlasticity Model   by Gang Wang
  //
  //  nDMaterial MultiaxialCyclicPlasticity $tag, $rho, $K, $G,
  //      $Su , $Ho , $h, $m, $beta, $KCoeff
  // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  else if ((strcmp(argv[1], "MultiaxialCyclicPlasticity") == 0) ||
           (strcmp(argv[1], "MCP") == 0)) {
    if (argc < 12) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: nDMaterial MultiaxialCyclicPlasticity tag? rho? K? G? "
                "Su? Ho? h? m? beta? KCoeff? <eta?>"
             << "\n";
      return TCL_ERROR;
    }

    int tag;
    double K, G, rho, Su, Ho, h, m, beta, Kcoeff;
    double eta = 0.0;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid MultiaxialCyclicPlasticity tag" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[3], &rho) != TCL_OK) {
      opserr << "WARNING invalid rho\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[4], &K) != TCL_OK) {
      opserr << "WARNING invalid K\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[5], &G) != TCL_OK) {
      opserr << "WARNING invalid G\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[6], &Su) != TCL_OK) {
      opserr << "WARNING invalid alpha1\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[7], &Ho) != TCL_OK) {
      opserr << "WARNING invalid Ho\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[8], &h) != TCL_OK) {
      opserr << "WARNING invalid h\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[9], &m) != TCL_OK) {
      opserr << "WARNING invalid m\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[10], &beta) != TCL_OK) {
      opserr << "WARNING invalid beta\n";
      return TCL_ERROR;
    }
    if (Tcl_GetDouble(interp, argv[11], &Kcoeff) != TCL_OK) {
      opserr << "WARNING invalid Kcoeff\n";
      return TCL_ERROR;
    }

    if (argc > 12 && Tcl_GetDouble(interp, argv[12], &eta) != TCL_OK) {
      opserr << "WARNING invalid eta\n";
      return TCL_ERROR;
    }

    theMaterial = new MultiaxialCyclicPlasticity(tag, 0, rho, K, G, Su, Ho, h,
                                                 m, beta, Kcoeff, eta);
  }


  // ----- Cap plasticity model ------    // Quan Gu & ZhiJian Qiu  2013

  // format nDmaterial CapPlasticity $tag $ndm $rho $G $K $X $D $W $R $lambda
  // $theta $beta $alpha $T $tol
  else if (strcmp(argv[1], "CapPlasticity") == 0) {

    int tag;
    int ndm = 3;
    double rho = 0.0;
    double G = 1.0e10;
    double K = 1.1e10;
    double X = 1.1032e8;
    double D = 4.6412e-10;
    double W = 0.42;
    double R = 4.43;
    double lambda = 7.9979e6;
    double theta = 0.11;
    double beta = 6.3816e-8;
    double alpha = 2.6614e7;
    double T = -2.0684e6;
    double tol = 1.0e-10;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid CapPlasticity tag" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[3], &ndm) != TCL_OK) {
      opserr << "WARNING invalid CapPlasticity nd" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[4], &rho) != TCL_OK) {
      opserr << "WARNING invalid CapPlasticity rho" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[5], &G) != TCL_OK) {
      opserr << "WARNING invalid CapPlasticity G" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[6], &K) != TCL_OK) {
      opserr << "WARNING invalid CapPlasticity K" << "\n";
      return TCL_ERROR;
    }

    if (argc > 7) {

      if (Tcl_GetDouble(interp, argv[7], &X) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity X" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[8], &D) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity D" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[9], &W) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity W" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[10], &R) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity R" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[11], &lambda) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity lambda" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[12], &theta) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity theta" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[13], &beta) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity beta" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[14], &alpha) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity alpha" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[15], &T) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity T" << "\n";
        return TCL_ERROR;
      }

      if (Tcl_GetDouble(interp, argv[16], &tol) != TCL_OK) {
        opserr << "WARNING invalid CapPlasticity tol" << "\n";
        return TCL_ERROR;
      }
    }

    theMaterial = new CapPlasticity(tag, G, K, rho, X, D, W, R, lambda, theta,
                                    beta, alpha, T, ndm, tol);

  }

  // start Yuli Huang & Xinzheng Lu PlateFromPlaneStressMaterial
  else if (strcmp(argv[1], "PlateFromPlaneStressMaterial") == 0 ||
           strcmp(argv[1], "PlateFromPlaneStress") == 0) {
    if (argc < 5) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: nDMaterial PlateFromPlaneStress tag? matTag? gmod?"
             << "\n";
      return TCL_ERROR;
    }

    int tag, matTag;
    double gmod;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid nDMaterial PlateFromPlaneStress tag" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[3], &matTag) != TCL_OK) {
      opserr << "WARNING invalid matTag" << "\n";
      opserr << "PlateFromPlaneStress: " << tag << "\n";
      return TCL_ERROR;
    }

    NDMaterial *theMat = builder->getTypedObject<NDMaterial>(matTag);
    if (theMat == nullptr)
      return TCL_ERROR;

    if (Tcl_GetDouble(interp, argv[4], &gmod) != TCL_OK) {
      opserr << "WARNING invalid gmod" << "\n";
      opserr << "PlateFromPlaneStress: " << tag << "\n";
      return TCL_ERROR;
    }

    theMaterial = new PlateFromPlaneStressMaterial(tag, *theMat, gmod);
  }

  // start Yuli Huang & Xinzheng Lu ConcreteS
  else if (strcmp(argv[1], "ConcreteS") == 0) {
    if (argc < 8) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: nDMaterial ConcreteS tag? E? nu? fc? ft? Es?" << "\n";
      return TCL_ERROR;
    }

    int tag;
    double E, nu, fc, ft, Es;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid nDMaterial ConcreteS tag" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[3], &E) != TCL_OK) {
      opserr << "WARNING invalid E" << "\n";
      opserr << "ConcreteS: " << tag << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[4], &nu) != TCL_OK) {
      opserr << "WARNING invalid nu" << "\n";
      opserr << "ConcreteS: " << tag << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[5], &fc) != TCL_OK) {
      opserr << "WARNING invalid fc" << "\n";
      opserr << "ConcreteS: " << tag << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[6], &ft) != TCL_OK) {
      opserr << "WARNING invalid ft" << "\n";
      opserr << "ConcreteS: " << tag << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[7], &Es) != TCL_OK) {
      opserr << "WARNING invalid Es" << "\n";
      opserr << "ConcreteS: " << tag << "\n";
      return TCL_ERROR;
    }

    theMaterial = new ConcreteS(tag, E, nu, fc, ft, Es);
  }
  // end Yuli Huang & Xinzheng Lu ConcreteS

  // start Yuli Huang & Xinzheng Lu PlaneStressUserMaterial
  else if (strcmp(argv[1], "PlaneStressUserMaterial") == 0) {
    {
      opserr << "PSUMAT - NOT DEFINED IN THIS VERSION, SOURCE CODE RESTRICTED\n";
      return TCL_ERROR;
    }
    if (argc < 6) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: nDMaterial PlaneStressUserMaterial tag? nstatevs? "
                "nprops? prop1? ... propn?"
             << "\n";
      return TCL_ERROR;
    }

    int tag, nstatevs, nprops;
    double *props, p;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid nDMaterial PlaneStressUserMaterial tag"
             << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[3], &nstatevs) != TCL_OK) {
      opserr << "WARNING invalid nDMaterial PlaneStressUserMaterial nstatevs"
             << "\n";
      return TCL_ERROR;
    }

    if (nstatevs < 1)
      nstatevs = 1;

    if (Tcl_GetInt(interp, argv[4], &nprops) != TCL_OK) {
      opserr << "WARNING invalid nDMaterial PlaneStressUserMaterial nprops"
             << "\n";
      return TCL_ERROR;
    }

    if (nprops < 1)
      nprops = 1;

    props = new double[nprops];
    for (int i = 0; i < nprops; ++i) {
      if (Tcl_GetDouble(interp, argv[5 + i], &p) != TCL_OK) {
        opserr << "WARNING invalid prop" << "\n";
        opserr << "PlaneStressUserMaterial: " << tag << "\n";
        return TCL_ERROR;
      }
      props[i] = p;
    }

    theMaterial = new PlaneStressUserMaterial(tag, nstatevs, nprops, props);

    if (props != nullptr)
      delete [] props;
  }
  // end Yuli Huang & Xinzheng Lu PlaneStressUserMaterial

  else if (strcmp(argv[1], "ConcreteMcftNonLinear7") == 0 ||
           strcmp(argv[1], "ConcreteMcftNonLinear5") == 0) {
    if (argc < 11) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: nDMaterial ConcreteMcftNonlinear7 tag? fcu? ecu? Ec? "
                "fcr? Esv? fyv? alphaV? RoV?"
             << "\n";
      return TCL_ERROR;
    }

    int tag = 0;
    double fcu = 0.0;
    double ecu = 0.0;
    double Ec = 0.0;
    double fcr = 0.0;
    double Esv = 0.0;
    double fyv = 0.0;
    double alphaV = 0.0;
    double RoV = 0.0;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid ConcreteMcftNonlinear7: tag" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[3], &fcu) != TCL_OK) {
      opserr << "WARNING invalid fcu\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[4], &ecu) != TCL_OK) {
      opserr << "WARNING invalid ecu\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[5], &Ec) != TCL_OK) {
      opserr << "WARNING invalid Ec\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[6], &fcr) != TCL_OK) {
      opserr << "WARNING invalid fcr\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[7], &Esv) != TCL_OK) {
      opserr << "WARNING invalid Esv\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[8], &fyv) != TCL_OK) {
      opserr << "WARNING invalid fyv\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[9], &alphaV) != TCL_OK) {
      opserr << "WARNING invalid alphaV\n";
      return TCL_ERROR;
    }

    if (Tcl_GetDouble(interp, argv[10], &RoV) != TCL_OK) {
      opserr << "WARNING invalid RoV\n";
      return TCL_ERROR;
    }

    if (strcmp(argv[1], "ConcreteMcftNonLinear7") == 0)
      theMaterial = new ConcreteMcftNonLinear7(tag, fcu, ecu, Ec, fcr, Esv, fyv,
                                               alphaV, RoV);
    else
      theMaterial = new ConcreteMcftNonLinear5(tag, fcu, ecu, Ec, fcr, Esv, fyv,
                                               alphaV, RoV);
  }

  else if (strcmp(argv[1], "Bidirectional") == 0) {
    opserr << "nDMaterial Bidirectional is now a section model, please "
           << "change to \'section Bidirectional\'" << "\n";
    return TCL_ERROR;
  }

  //-------------------------------------------------------------
  else if (strcmp(argv[1], "PlateFromPlaneStressThermal") == 0) {
    if (argc < 5) {
      opserr << "WARNING insufficient arguments\n";
      opserr << "Want: nDMaterial PlateFromPlaneStress tag? matTag? gmod?"
             << "\n";
      return TCL_ERROR;
    }

    int tag, matTag;
    double gmod;

    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING invalid nDMaterial PlateFromPlaneStress tag" << "\n";
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[3], &matTag) != TCL_OK) {
      opserr << "WARNING invalid matTag" << "\n";
      opserr << "PlateFromPlaneStress: " << tag << "\n";
      return TCL_ERROR;
    }

    NDMaterial *theMat = builder->getTypedObject<NDMaterial>(matTag);
    if (theMat == nullptr)
      return TCL_ERROR;

    if (Tcl_GetDouble(interp, argv[4], &gmod) != TCL_OK) {
      opserr << "WARNING invalid gmod" << "\n";
      return TCL_ERROR;
    }

    theMaterial = new PlateFromPlaneStressMaterialThermal(tag, *theMat, gmod);
  }


#if defined(OPSDEF_Material_FEAP)
  else {
    theMaterial = TclBasicBuilder_addFeapMaterial(clientData, interp, argc, argv);
  }
#endif // _OPS_Material_FEAP

  if (theMaterial == 0) {
    //
    // maybe element in a class package already loaded
    //  loop through linked list of loaded functions comparing names & if find
    //  call it
    //

    NDMaterialPackageCommand *matCommands = theNDMaterialPackageCommands;
    bool found = false;
    while (matCommands != NULL && found == false) {
      if (strcmp(argv[1], matCommands->funcName) == 0) {
        theMaterial = (NDMaterial *)(*(matCommands->funcPtr))();
        found = true;
        ;
      } else
        matCommands = matCommands->next;
    }
  }

  //
  // check to see if element is a procedure
  //   the proc may already have been loaded from a package or may exist in a
  //   package yet to be loaded
  //
  if (theMaterial == nullptr) {
#if 0
    // maybe material in a routine
    //

    char *matType = new char[strlen(argv[1]) + 1];
    strcpy(matType, argv[1]);
    matObj *matObject = OPS_GetMaterialType(matType, strlen(matType));

    delete[] matType;

    if (matObject != 0) {

      theMaterial = Tcl_addWrapperNDMaterial(matObject, clientData, interp,
                                             argc, argv);

      if (theMaterial == 0)
        delete matObject;
    }
#endif
  }

  //
  // maybe material class exists in a package yet to be loaded
  //

  if (theMaterial == 0) {

    void *libHandle;
    void *(*funcPtr)();

    int matNameLength = strlen(argv[1]);
    char *tclFuncName = new char[matNameLength + 12];
    strcpy(tclFuncName, "OPS_");
    strcpy(&tclFuncName[4], argv[1]);
    int res =
        getLibraryFunction(argv[1], tclFuncName, &libHandle, (void **)&funcPtr);

    delete[] tclFuncName;

    if (res == 0) {
      //
      // add loaded function to list of functions
      //
      char *matName = new char[matNameLength + 1];
      strcpy(matName, argv[1]);
      NDMaterialPackageCommand *theMatCommand = new NDMaterialPackageCommand;
      theMatCommand->funcPtr = funcPtr;
      theMatCommand->funcName = matName;
      theMatCommand->next = theNDMaterialPackageCommands;
      theNDMaterialPackageCommands = theMatCommand;

      theMaterial = (NDMaterial *)(*funcPtr)();
    }
  }

  if (theMaterial == nullptr) {
    opserr << OpenSees::PromptValueError 
           << "could not create nDMaterial " << argv[1]
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  // Now add the material to the modelBuilder
  if (builder->addTaggedObject<NDMaterial>(*theMaterial) != TCL_OK ) {
    opserr << OpenSees::PromptValueError << "could not add material to the domain\n";
    opserr << *theMaterial << "\n";
    delete theMaterial;
    return TCL_ERROR;
  }

  return TCL_OK;
}
