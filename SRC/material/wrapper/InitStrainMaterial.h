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
// Written: fmk
// Created: Sep 2010
//
// Description: This file contains the class definition for 
// InitStrainMaterial.  InitStrainMaterial wraps a UniaxialMaterial
// and imposes an initial strain
//
#pragma once
#include <UniaxialMaterial.h>

class InitStrainMaterial : public UniaxialMaterial
{
  public:
    InitStrainMaterial(int tag, UniaxialMaterial &material, double epsInit); 
    InitStrainMaterial();
    ~InitStrainMaterial();
    
    const char *getClassType() const {return "InitStrainMaterial";}

    int setTrialStrain(double strain, double strainRate = 0.0); 
    double getStrain();          
    double getStrainRate();
    double getStress();
    double getTangent();
    double getDampTangent();
    double getInitialTangent() {return theMaterial->getInitialTangent();}

    int commitState();
    int revertToLastCommit();
    int revertToStart();

    UniaxialMaterial *getCopy();
    
    int sendSelf(int commitTag, Channel &);  
    int recvSelf(int commitTag, Channel &, FEM_ObjectBroker &);    
    
    void Print(OPS_Stream &, int flag) final;
    
    int setParameter(const char **argv, int argc, Parameter &);
    int updateParameter(int parameterID, Information &);

    // AddingSensitivity:BEGIN //////////////////////////////////////////
    double getStressSensitivity(int gradIndex, bool conditional);
    double getInitialTangentSensitivity(int gradIndex);
    int commitSensitivity(double strainGradient, int gradIndex, int numGrads);
    // AddingSensitivity:END ///////////////////////////////////////////

  private:
    UniaxialMaterial *theMaterial;
    double epsInit;
    double localStrain;
};

