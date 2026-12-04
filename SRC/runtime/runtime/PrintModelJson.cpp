//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, Claudio M. Perez
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#include <ModelRegistry.h>
#include <DummyStream.h>

#include <ID.h>
#include <Domain.h>
#include <LoadPattern.h>
#include <Parameter.h>
#include <SP_Constraint.h>
#include <SP_ConstraintIter.h>
#include <MP_Constraint.h>
#include <MP_ConstraintIter.h>

#include <Parameter.h>
#include <ParameterIter.h>

#include <UniaxialMaterial.h>
#include <NDMaterial.h>
#include <SectionForceDeformation.h>
#include <FrameSection.h>

#include <Pressure_Constraint.h>
#include <Element.h>
#ifdef OPS_USE_DAMPING
#include <damping/Damping.h>
#endif
#include <ElementIter.h>

#include <Node.h>
#include <NodeIter.h>

#include <LoadPattern.h>

#include <CrdTransf.h>

namespace Xara {

int
PrintModelJson(OPS_Stream &s, ModelRegistry& registry, int flag) 
{

  Domain* theDomain = registry.getDomain();

  const char* tab = "  ";
  // TODO: maybe add a method called countRegistry<>
  // to ModelRegistry

  s << "{\n";
  s << "\"StructuralAnalysisModel\": {\n";

  s << tab << "\"properties\": {\n";
  //
  {
    s << tab << tab << "\"sections\": [\n";        
    int n = registry.printRegistry<SectionForceDeformation>(s, flag);

    DummyStream dummy;
    if (registry.printRegistry<FrameSection>(dummy, flag) > 0) {
      if (n > 0)
        s << ",\n";
      registry.printRegistry<FrameSection>(s, flag);
    }
    s << "\n" << tab << tab << "]";
  }
  // //
  // s << ",\n";
  // //
  // {
  //   s << tab << tab << "\"materials\": {\n";
  //   s << tab << tab << tab << "\"Solid\": [],\n";
  //   // TODO: for each NDMaterial, do getCopy("ThreeDimensional") and print their getClassType
  //   s << tab << tab << tab << "\"PlaneStress\": [],\n";
  //   s << tab << tab << tab << "\"PlaneStrain\": [],\n";
  //   s << tab << tab << tab << "\"Axisymmetric\": [],\n";
  //   s << tab << tab << tab << "\"Frame\": [],\n";
  //   s << "\n" << tab << tab << "}";
  // }
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"nDMaterials\": [\n";
    registry.printRegistry<NDMaterial>(s, flag);
    s << "\n" << tab << tab << "]";
  }
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"uniaxialMaterials\": [\n";
    registry.printRegistry<UniaxialMaterial>(s, flag);
    s << "\n" << tab << tab << "]";
  }
  s << ",\n";
  //
  s << tab << tab << "\"crdTransformations\": [\n";
  {
    int n = registry.printRegistry<CrdTransf>(s, flag);

    DummyStream dummy;
    if (registry.printRegistry<CrdTransf>(dummy, flag) > 0) {
      if (n > 0)
        s << ",\n";
      registry.printRegistry<CrdTransf>(s, flag);
    }
    s << "\n" << tab << tab << "]";
  }
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"patterns\": [\n";
    LoadPatternIter &patterns = theDomain->getLoadPatterns();
    LoadPattern *p;
    bool first_mp = true;
    while ((p = patterns()) != nullptr) {
      if (!first_mp)
        s << ",\n";

      p->Print(s, flag);
      first_mp = false;
    }
    s << "\n" << tab << tab << "]";
  }
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"damping\": {\n";
    const Vector* modal_damping = theDomain->getModalDampingFactors();
    if (modal_damping != nullptr) {
      s << tab << tab << tab << "\"modal\": {\n";
      bool first = true;
      for (int i = 0; i < modal_damping->Size(); i++) {
        if (!first)
          s << ",\n";

        first = false;
      }
      s << "}";
    }
    s << "\n" << tab << tab << "}";
  }
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"parameters\": [\n";
    ParameterIter &params = theDomain->getParameters();
    Parameter *param;
    bool first_mp = true;
    while ((param = params()) != nullptr) {
      if (!first_mp)
        s << ",\n";

      param->Print(s, flag);
      first_mp = false;
    }
    s << "\n" << tab << tab << "]\n";
  }
  //
  s << "\n";
  //
  //
  s << tab << "},\n";
  //
  //
  s << tab << "\"geometry\": {\n";
  int numPrinted = 0;
  int numToPrint = theDomain->getNumNodes();
  NodeIter &theNodess = theDomain->getNodes();
  Node *theNode;
  s << tab << tab << "\"nodes\": [\n";
  while ((theNode = theNodess()) != nullptr) {
    theNode->Print(s, flag);
    numPrinted += 1;
    if (numPrinted < numToPrint)
      s << ",\n";
  }
  s << "\n" << tab << tab << "]";
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"elements\": [\n";
    Element *theEle;
    ElementIter &theElementss = theDomain->getElements();
    numToPrint = theDomain->getNumElements();
    numPrinted = 0;
    while ((theEle = theElementss()) != nullptr) {
      theEle->Print(s, flag);

      // s << OPS_PRINT_JSON_ELEM_INDENT << "{";
      // s << "\"name\": " << theEle->getTag() << ", ";
      // s << "\"type\": \"" << theEle->getClassType() << "\" ";
      // s << "}";

      numPrinted += 1;
      if (numPrinted < numToPrint)
        s << ",\n";
    }
    s << "\n" << tab << tab << "]";
  }
  //
  s << ",\n";
  //
  {
    s << tab << tab << "\"constraints\": [\n";
    MP_ConstraintIter &theMPs = theDomain->getMPs();
    MP_Constraint *theMP;
    bool first_mp = true;
    while ((theMP = theMPs()) != nullptr) {
      if (!first_mp)
        s << ",\n";
      theMP->Print(s, flag);
      first_mp = false;
    }

    SP_ConstraintIter &theSPs = theDomain->getSPs();
    SP_Constraint *theSP;
    bool first_sp = true;
    while ((theSP = theSPs()) != nullptr) {
      if (!first_sp || !first_mp)
        s << ",\n";
      theSP->Print(s, flag);
      first_sp = false;
    }
    s << "\n" << tab << tab << "]";
  }

  // END
  s << "\n";

  s << tab << "}\n";
  s << "}\n";
  s << "}\n";

  return 0;
}

} // namespace Xara 
