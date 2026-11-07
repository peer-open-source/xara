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
// Written: MHS
// Created: Sept 2000
//
// Description: This file contains the class definition for 
// SeriesMaterial. SeriesMaterial is an aggregation
// of UniaxialMaterial objects all considered acting in Series.
//
#pragma once
#include <UniaxialMaterial.h>

class SeriesMaterial : public UniaxialMaterial
{
  public:
    SeriesMaterial(int tag, 
			  int numMaterial, 
			  UniaxialMaterial **theMaterials,
			  int maxIter = 1, double tol = 1.0e-10);
    SeriesMaterial();
    ~SeriesMaterial();

    const char *getClassType() const override {return "SeriesMaterial";}

    int setTrialStrain(double strain, double strainRate = 0.0); 
    double getStrain();          
    double getStress();
    double getTangent();
    double getInitialTangent();

    int commitState();
    int revertToLastCommit();    
    int revertToStart();        

    UniaxialMaterial *getCopy();

    void Print(OPS_Stream &, int flag) final;

    Response *setResponse(const char **argv, int argc, OPS_Stream &);
			  
    int getResponse(int responseID, Information &);
    
  private:
    double Tstrain;
    double Cstrain;
    double Tstress;
    double Cstress;
    double Ttangent;
    double Ctangent;
    
    int maxIterations;
    double tolerance;
    
    double *stress;
    double *flex;
    double *strain;
    
    bool initialFlag;

    int numMaterials;   // the number of UniaxialMaterials in the aggregation
    UniaxialMaterial **theModels; // an array of pointers to the UniaxialMaterials
};
