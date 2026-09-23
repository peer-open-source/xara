//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, Gustavo A. Araújo R.
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 3-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-3-Clause
//
//===----------------------------------------------------------------------===//
//
// Written: Gustavo A. Araújo R.
//          Claudio M. Perez
//          Barbara Simpson
//          Stanford University
//
// Created: 06/2026
//

// Logging.h provides opserr, and ovoids the noise of OPS_Globals.h
#include <Logging.h>
#include <DOF_Group.h>
#include "ModalDamping.h"
#include <TransientIntegrator.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <Matrix.h>
#include <Vector.h>
#include <cmath>
#include <assert.h>
#include <WoodburyUpdate.h>

ModalDamping::ModalDamping(AnalysisModel& theModel, 
                           const Vector& modalDampingValues,
                           int ndf)
 : dampingForces(new Vector(ndf))
 , theAnalysisModel(&theModel)
 , woodbury(nullptr)
 , numDOF(ndf)
 , numModes(modalDampingValues.Size())
 , eigenVectors(new double[ndf*modalDampingValues.Size()])
 , Q(eigenVectors, ndf, modalDampingValues.Size())
 , V(modalDampingValues.Size())
 , X(ndf)
 , pass_solve(false)
{
  this->setupModal(modalDampingValues);

  woodbury = new WoodburyUpdate(V.Size(), ndf);
}


ModalDamping::~ModalDamping()
{
  if (eigenVectors != 0)
    delete [] eigenVectors;
  if (dampingForces != 0)
    delete dampingForces;
  if (woodbury != nullptr)
    delete woodbury;
}


int
ModalDamping::update(TransientIntegrator &integrator, LinearSOE &theLinSOE)
{
  assert(theLinSOE.getNumEqn() == numDOF);
  pass_solve = true;
  theLinSOE.setForwardUpdate(nullptr);
  int status = woodbury->rebuild(V, Q, integrator.getCFactor(), theLinSOE);
  theLinSOE.setForwardUpdate(this);
  pass_solve = false;
  return status;
}



int 
ModalDamping::setupModal(const Vector &modalDampingValues)
{
  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();

  if (true) {

    // Store modal damping factors
    const int n_damp = numModes;

    Q.Zero();

    V.resize(n_damp);
    for (int i=0; i<n_damp; i++)
      V(i) = std::sqrt(eigenvalues(i))*2.0*modalDampingValues(i);

    //
    // Store mass-weighted eigenvectors
    //

    double *eigenVectors2 = new double[numDOF*numModes];

    // Store eigenvectors
    DOF_GrpIter &theDOFs2 = theAnalysisModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs2()) != nullptr) { 
      const Matrix &dofEigenvectors = dofPtr->getEigenvectors();
      const ID &dofID = dofPtr->getID();
      for (int j=0; j<numModes; j++) {
        for (int i=0; i<dofID.Size(); i++) {
          int id = dofID(i);
          if (id >= 0) 
            eigenVectors2[j*numDOF + id] = dofEigenvectors(i,j);
        }
      }
    }


    // Now mass weight the eigenvectors

    for (int i=0; i<numModes; i++) {
      double *eigenVectorI = &eigenVectors2[numDOF*i];    
      double *mEigenVectorI = &eigenVectors[numDOF*i];    
      Vector v1(eigenVectorI,numDOF);
      Vector v2(mEigenVectorI,numDOF);
      theAnalysisModel->applyInertia(v1, v2, 1.0);
    }

    delete [] eigenVectors2;

  }
  return 0;
}


int 
ModalDamping::solve(const Vector& b, Vector& dX)
{
  if (!pass_solve)
    return woodbury->applyWoodburyCorrection(Q, dX);
  return 0;
}


int 
ModalDamping::applyTangent(Vector& dX)
{
  return woodbury->applyWoodburyCorrection(Q, dX);
}



int 
ModalDamping::apply(const Vector &vel, Vector &res)
{
  const Vector *modalDampingValues = theAnalysisModel->getModalDampingFactors();
  
  if (modalDampingValues == nullptr)
    return 0;

  int numModes = V.Size();

  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();
  int numEigen = eigenvalues.Size();

  if (numEigen < numModes) {
    numModes = numEigen;
    return -1;
  }


  for (int i=0; i<numModes; i++) {

    if (V[i] > 0) {
      // double wn = sqrt(eigenvalue);
      
      // getCFactor?
      double *eigenVectorI = &eigenVectors[numDOF*i];
      double beta = 0.0;
      
      for (int j=0; j<numDOF; j++) {
        double eij = eigenVectorI[j];
        if (eij != 0) {
          beta += eij * vel(j);
        }
      }

      beta = -V[i] * beta;

      for (int j=0; j<numDOF; j++) {
        double eij = eigenVectorI[j];
        if (eij != 0)
          res(j) += beta * eij;
      }
    }
  }
  return 0;
}
