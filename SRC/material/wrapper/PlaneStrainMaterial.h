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
// Antonios Vytiniotis
//
// Generic Plane Strain Material
//
#pragma once

#include <Vector.h>
#include <Matrix.h>
#include <ID.h> 
#include <NDMaterial.h>



class PlaneStrainMaterial: public NDMaterial {
  public : 
    PlaneStrainMaterial();
    PlaneStrainMaterial(int tag, NDMaterial &);

    virtual ~PlaneStrainMaterial();

    NDMaterial *getCopy() override;
    NDMaterial *getCopy(const char *type) override;

    int getOrder() const override;

    const char *getType() const override;

    // swap history variables
    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;

    // get the strain
    int setTrialStrain(const Vector &strainFromElement ) override;

    const Vector& getStrain();
    const Vector& getStress();
    const Matrix& getTangent();
    const Matrix& getInitialTangent();  // AV Not Sure if it works

    // density
    double getRho() override;

    void Print(OPS_Stream &s, int flag) override;

    int setParameter(const char **argv, int argc, Parameter &param);
    Response* setResponse(const char** argv, int argc, OPS_Stream& s);

private :
    NDMaterial *theMaterial;  // pointer to three dimensional material

    Vector strain ;
    static Vector stress;
    static Matrix tangent;
} ;

