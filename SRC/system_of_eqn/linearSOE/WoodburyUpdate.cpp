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
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
//
// applied in solve (Woodbury) and formAp.
//
//   A_s in inner matrix;
//   A_modal = Q*diag(dbar)*Q^T
//
// modalDampingW: A x = b with  A = A_s + Q D Q^T
//
//   Q = M Phi   (mass-weighted mode shapes; columns with xi_i = 0 omitted)
//   D = diag(dbar),   dbar_i = c_2 * 2*xi_i*omega_i,   omega_i = sqrt(lambda_i)
//
//   x_s = A_s^{-1} b
//   Z = A_s^{-1} Q
//   G = D^{-1} + Q^T Z  
//   x = x_s - Z * G^{-1} * Q^T * x_s
//
// Z = A_s^{-1} * Q
// G = Q^T * Z + diag(1/dbar)
//
// formAp: A*p = A_s*p + Q*D*Q^T*p.  Z,G rebuilt when A_s changes (zeroA/addA).
//
// Written: Gustavo A. Araújo R.
// Created: 06/2026
//
#include <Logging.h>
#include <WoodburyUpdate.h>
#include <Domain.h>
#include <Matrix.h>
#include <Vector.h>
#include <LinearSOE.h>

#include <assert.h>
#include <cstring>

#include <OPS_Stream.h>

WoodburyUpdate::WoodburyUpdate(int n_damp, int n_dof)
  : numDOF(n_dof),
    numModes(n_damp),
    Z(n_dof, n_damp),
    G(n_damp, n_damp),
    workV1(new Vector(n_damp)),
    workV2(new Vector(n_damp))
{

}


WoodburyUpdate::~WoodburyUpdate()
{
  if (workV1 != nullptr)
    delete workV1;

  if (workV2 != nullptr)
    delete workV2;
}



int
WoodburyUpdate::rebuild(const Vector& V,
                        Matrix& Qmat,
                        double cFactor,
                        LinearSOE& theSOE)
{
  //
  // Build Z = A_s^{-1}*Q and G = Q^T*Z + diag(1/dbar) for current A_s.
  //
  assert(numDOF == theSOE.getNumEqn());
  assert(Qmat.noRows() == numDOF);
  assert(Qmat.noCols() == numModes);

  const int n_damp = V.Size();

  if (numDOF <= 0 || n_damp <= 0)
    return -1;

  // No modal tangent contribution this assembly.
  if (cFactor == 0.0)
    return 0;

  // Q stored column-wise in eigenVectors; Z is (numDOF x numModes).
  double *eigenVectors = &Qmat(0,0);

  int activeCol = 0;
  for (int i = 0; i < n_damp; ++i) {
    if (V[i] <= 0.0)
      continue;

    const Vector qcol(&eigenVectors[activeCol * numDOF], numDOF);
    // Z(:,activeCol) = A_s^{-1} * q_col
    if (theSOE.setB(qcol) < 0) {
      return -2;
    }
    if (theSOE.solve() < 0)
      return -3;

    Vector &xcol = const_cast<Vector &>(theSOE.getX());
    std::memcpy(&Z(0, activeCol), &xcol(0),
                static_cast<size_t>(numDOF) * sizeof(double));

    ++activeCol;
  }

  if (activeCol <= 0)
    return 0;


  assert(numModes == activeCol);

  // G = Q^T * Z + diag(1/dbar)
  G.Zero();
  if (G.addMatrixTransposeProduct(0.0, Qmat, Z, 1.0) < 0)
    return -4;

  for (int i = 0; i < numModes; ++i)
    G(i, i) += 1.0 / (V[i]*cFactor);

  return 0;
}


int
WoodburyUpdate::applyWoodburyCorrection(const Matrix& Qmat,
                                        Vector& ddX)
{

  // Given inner x_s = A_s^{-1} b , 
  // set vectX = A_eff^{-1} b:
  //   r = Q^T * x_s,   y = G^{-1} * r,   x = x_s - Z * y
  //
  // x = x_s - Z * G^{-1} * Q^T * x_s  (inner must hold x_s = A_s^{-1} b)
  //
  assert(numDOF == ddX.Size());
  assert(Qmat.noRows() == numDOF);
  assert(Qmat.noCols() == numModes);

//
//
//
  // No positive eigenmodes: solve A_s x = b only
  if (numModes <= 0)
    return 0;

  // workV1 = Q^T * x_s
  if (workV1->addMatrixTransposeVector(0.0, Qmat, ddX, 1.0) < 0)
    return -1;

  // workV2 = G^{-1} * workV1 = G^{-1} * Q^T * x_s
  if (G.Solve(*workV1, *workV2) < 0)
    return -1;

  // x = x_s - Z * workV2 = x_s - Z * G^{-1} * Q^T * x_s
  if (ddX.addMatrixVector(1.0, Z, *workV2, -1.0) < 0)
    return -1;

  return 0;
}
