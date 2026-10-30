//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Description: This file contains the implementation of the BorjaAmies3D class.
//                         
// Written: UW Computational Geomechanics Group
//          Pedro Arduino (*), ALborz Ghofrani(*)
//            (*)  University of Washington
//          March 2020
//
//
#include "BorjaAmies3D.h"
#include <stdio.h> 
#include <stdlib.h> 
#include <math.h>
#include <MaterialResponse.h>

#define ND_TAG_BorjaAmies3D 1000000


BorjaAmies3D::BorjaAmies3D(
  int tag, 
  double G, 
  double K, 
  double su,
  double rho,
  double h,
  double m,
  double chi,
  double beta)
: BorjaAmies(tag, ND_TAG_BorjaAmies3D, G, K, su, rho, h, m, chi, beta)
{

}


BorjaAmies3D::~BorjaAmies3D()
{

} 

// make a copy of this material
NDMaterial* 
BorjaAmies3D::getCopy()
{
  auto* m = new BorjaAmies3D(this->getTag(), 
                          m_shear, m_bulk, 
                          m_su, 
                          m_data.density, 
                          m_data.curve_power.H, 
                          m_data.curve_power.m,
                          m_chi,
                          m_data.beta);
  m->setDomain(*this);
  return m;
}


const char* 
BorjaAmies3D::getType() const
{
  return "ThreeDimensional";
}


// get the strain and integrate plasticity equations
int 
BorjaAmies3D::setTrialStrain(const Vector &strain_from_element)
{
  for (int i = 0; i < 6; ++i)
      m_strain_np1(i) = strain_from_element(i);

  return this->integrate();
}

// unused trial strain functions
int 
BorjaAmies3D::setTrialStrain(const Vector &v, const Vector &r)
{
  m_strainRate_n1 = r;
  m_strain_np1 = v;
  return this->integrate();
}


const Vector& 
BorjaAmies3D::getStrain()
{
  return_vector.setData(m_strain_np1);
  return return_vector;
} 


const Vector& 
BorjaAmies3D::getStress()
{
  return_vector.setData(m_stress_t_n1);
  return return_vector;
}


const Matrix& 
BorjaAmies3D::getTangent()
{
  return calcTangent();
} 


const Matrix& 
BorjaAmies3D::getInitialTangent()
{
  return m_Ce;
}


Response*
BorjaAmies3D::setResponse(const char **argv, int argc, OPS_Stream &theOutput)
{
  if (strcmp(argv[0],"voigt_stress") == 0)
    return new MaterialResponse(this, 40, this->getStress());

  else
    return this->NDMaterial::setResponse(argv, argc, theOutput);
}

int
BorjaAmies3D::getResponse(int responseID, Information &info)
{
  switch (responseID) {
  case 40:
    return info.setVector(this->getStress());
  default:
    return this->NDMaterial::getResponse(responseID, info);
  }
}
