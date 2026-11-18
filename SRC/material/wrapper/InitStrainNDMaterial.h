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
// Written: Massimo Petracca - ASDEA Software, Italy
// Created: 03/2024
//
// Description: This file contains the class definition for 
// InitStrainNDMaterial.  InitStrainNDMaterial wraps an NDMaterial
// and imposes an initial strain

#pragma once
#include <NDMaterial.h>
#include <Vector.h>

class InitStrainNDMaterial : public NDMaterial
{
  public:
    InitStrainNDMaterial(int tag, NDMaterial &material, const Vector &eps0);
    InitStrainNDMaterial(int tag, NDMaterial &material, double eps0);
    InitStrainNDMaterial();
    ~InitStrainNDMaterial();
    
    const char *getClassType() const { return "InitStrainNDMaterial"; }

    int setTrialStrain(const Vector &strain); 
    int setTrialStrain(const Vector &strain, const Vector &rate); 
    int setTrialStrainIncr(const Vector &strain); 
    int setTrialStrainIncr(const Vector &strain, const Vector &rate); 

    const Vector &getStress() override;
    const Vector &getStrain() override;          

    const Matrix &getTangent() override;
    const Matrix &getInitialTangent();

    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;

    double getRho() override;

    NDMaterial *getCopy();
    NDMaterial *getCopy(const char *type);
    const char *getType() const override;
    int getOrder() const override;

    void Print(OPS_Stream &, int flag) final;
    
    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int parameterID, Information& info);

    Response* setResponse(const char** argv, int argc, OPS_Stream& output);

    // AddingSensitivity
    const Vector &getStressSensitivity(int gradIndex, bool conditional);
    int commitSensitivity(const Vector &depsdh, int gradIndex, int numGrads);

  private:
    NDMaterial *theMaterial;
    Vector epsInit;
};
