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
** ****************************************************************** */
//
// Written: K.Petek, U.Washington

//
// DruckerPrager3D isotropic hardening material class
// 
#pragma once
#include <NDMaterial.h>
#include <Vector.h>
#include <Matrix.h>

#include "DruckerPrager.h"

class DruckerPrager3D : public DruckerPrager {

//-------------------Declarations-------------------------------

  public : 

  //null constructor
  DruckerPrager3D( ) ;

  //full constructor
  DruckerPrager3D(int tag, double bulk, double shear,
		  double s_y, double r, double r_bar, double Kinfinity, double Kinit, 
		  double d1, double d2, double H, double t, double massDen, double atm);


  //destructor
  ~DruckerPrager3D( ) ;

  NDMaterial* getCopy( ) ;
  const char* getType( ) const ;
  int getOrder( ) const ;

  int setTrialStrain(const Vector &strain_from_element);

  // Unused trialStrain functions
  int setTrialStrain(const Vector &v, const Vector &r);
    
  const Vector& getStrain( ) ;

  const Vector& getStress( ) ;

  const Matrix& getTangent( ) ;
  const Matrix& getInitialTangent( ) ;

private:
};
