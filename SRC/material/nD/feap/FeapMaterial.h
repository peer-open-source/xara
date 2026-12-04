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
                                                                        
// $Revision: 1.3 $
// $Date: 2006-08-04 18:18:37 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/FeapMaterial.h,v $
                                                                      
// Written: MHS
// Created: June 2001
//
// Description: This file contains the class definition for 
// FeapMaterial. FeapMaterial wraps a Feap material subroutine.

#ifndef FeapMaterial_h
#define FeapMaterial_h

#include <NDMaterial.h>

class FeapMaterial : public NDMaterial
{
 public:
  FeapMaterial(int tag, int classTag, int numHV, int numData,
	       double rho = 0.0);
  FeapMaterial(int classTag);
  virtual ~FeapMaterial();

  const char *getClassType() const override {return "FeapMaterial";}
  
  virtual int setTrialStrain(const Vector &strain);
  virtual const Vector &getStrain();
  virtual const Vector &getStress();
  virtual const Matrix &getTangent();
  virtual double getRho();
  
  virtual int commitState();
  virtual int revertToLastCommit();    
  virtual int revertToStart();        
  
  virtual NDMaterial *getCopy();
  virtual NDMaterial *getCopy(const char *type);
  virtual const char *getType() const;
  virtual int getOrder() const;
  
  virtual int sendSelf(int commitTag, Channel &);  
  virtual int recvSelf(int commitTag, Channel &, FEM_ObjectBroker &);    
  
  virtual void Print(OPS_Stream &s, int flag);
  
 protected:
  // Invokes the Feap subroutine
  virtual int invokeSubroutine(int isw);
  virtual int fillDArray();
  
  double *ud;	// Material parameters array
  double *hstv;	// History array: first half is committed, second half is trial
  
  static double d[];    // Feap material parameter array
  
  double rho;           // Material mass density
  
 private:
  int numHV;		// Number of history variables
  int numData;		// Number of material parameters
  
  double eps[6];        // Strain vector
  static double sig[6]; // Stress vector
  static double dd[36]; // Tangent matrix
  
  static Vector strain3;
  static Vector strain4;
  static Vector strain6;
  
  static Vector sigma3;
  static Vector sigma4;
  static Vector sigma6;
  
  static Matrix tangent3;
  static Matrix tangent4;
  static Matrix tangent6;
  
  enum Formulation{Unknown, ThreeDimensional, PlaneStrain, AxiSymmetric};
  int myFormulation;
  void setType(Formulation form);
};

#endif
