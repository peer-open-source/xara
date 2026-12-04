// $Revision: 1.7 $
// $Date: 2003-02-14 23:01:30 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/MultiYieldSurface.h,v $
                                                                        
// Written: ZHY
// Created: August 2000
//
// MultiYieldSurface.h
// -------------------
//
#pragma once
#include <T2Vector.h>
#include <Vector.h>
#include <VectorND.h>

#define LOCK_VALUE  1.0e+30

namespace OpenSees {

// global function to find the roots of a second order equation
double secondOrderEqn(double A, double B, double C, int i);

// define yield surface in stress space
class MultiYieldSurface
{
 
public:
  // constructors
  MultiYieldSurface();
  MultiYieldSurface(const VectorND<6> & center_init,
                    double size_init, 
                    double plas_modul);
  // obsolete
  MultiYieldSurface(const Vector & center_init,
                    double size_init, 
                    double plas_modul);
  ~MultiYieldSurface();
	void setData(const Vector & center_init, double size_init,  double plas_modul);
	void setData(const VectorND<6> & center_init, double size_init,  double plas_modul); 
  
  const Vector & center() const {
    return center_wrapper;
  }

  double size() const {return theSize; }
  double modulus() const {return plastShearModulus; }
  void  setCenter(const Vector & newCenter); 

private:
  double theSize;
  VectorND<6> theCenter;
  Vector center_wrapper;
  double plastShearModulus;
};

} // namespace OpenSees

