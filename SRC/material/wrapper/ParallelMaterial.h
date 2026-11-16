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
                                                                        
// $Revision: 1.7 $
// $Date: 2007-02-02 01:19:30 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/ParallelMaterial.h,v $
//
// Written: fmk 
// Created: 07/98
// Revision: A
//
// Description: This file contains the class definition for 
// ParallelMaterial. ParallelMaterial is an aggregation
// of UniaxialMaterial objects all considered acting in parallel.
#pragma once
#include <UniaxialMaterial.h>

class ParallelMaterial : public UniaxialMaterial
{
  public:
    ParallelMaterial(int tag, 
          int numMaterial, 
          UniaxialMaterial **theMaterials,
          Vector *theFactors = nullptr);
    ParallelMaterial();
    ~ParallelMaterial();

    const char *getClassType() const override {return "ParallelMaterial";}

    int setTrialStrain(double strain, double strainRate = 0.0); 
    double getStrain();          
    double getStrainRate();
    double getStress() override;
    double getTangent() override;
    double getDampTangent();
    double getInitialTangent();

    int commitState() override;
    int revertToLastCommit() override;   
    int revertToStart() override;        

    UniaxialMaterial *getCopy();
    
    void Print(OPS_Stream &, int flag) final;

    Response *setResponse(const char **argv, int argc, OPS_Stream &theOutputStream);
    int getResponse(int responseID, Information &matInformation);

  private:
    double trialStrain;
    double trialStrainRate;
    int numMaterials;   // the number of UniaxialMaterials in the aggregation
    UniaxialMaterial **theModels; // an array of pointers to the UniaxialMaterials
    Vector *theFactors;  // vector with material factors
};
