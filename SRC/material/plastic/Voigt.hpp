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
#pragma once
#include <MatrixND.h>
#include <Matrix3D.h>
#include <VectorND.h>
#include <cmath>

namespace Voigt {

enum class Basis {
  Stress, Strain //, Mixed
};

using namespace OpenSees;

typedef VectorND<6> CauchyVector; // stress
typedef VectorND<6> StrainVector; //

static inline double 
Trace(const VectorND<6> &v)
{
  return v(0) + v(1) + v(2);
}


  // // 6x9 Voigt mapping used like: (P^vec6) -> 9x1   and   (P*vec9) -> 6x1
  // static constexpr MatrixND<6,9> P {
  //   // NOTE: this appears transposed because MatrixND is column-major
  //   1.0000,        0,        0,        0,        0,        0,
  //        0,   1.0000,        0,        0,        0,        0,
  //        0,        0,   1.0000,        0,        0,        0,
  //        0,        0,        0,   0.5000,        0,        0,
  //        0,        0,        0,   0.5000,        0,        0,
  //        0,        0,        0,        0,   0.5000,        0,
  //        0,        0,        0,        0,   0.5000,        0,
  //        0,        0,        0,        0,        0,   0.5000,
  //        0,        0,        0,        0,        0,   0.5000};

static inline VectorND<9>
ExpandVector(const VectorND<6> &v)
{
  // return P^v
  return VectorND<9> {
      v(0), v(1), v(2), 
      0.5*v(3), 0.5*v(3), 
      0.5*v(4), 0.5*v(4),
      0.5*v(5), 0.5*v(5)
  };
}

static inline Matrix3D
ExpandTensor(const VectorND<6> &v)
{
  return Matrix3D {{
          v(0), 0.5*v(3), 0.5*v(5),
      0.5*v(3),     v(1), 0.5*v(4),
      0.5*v(5), 0.5*v(4),     v(2)
    }};
}

static inline VectorND<6>
ReduceVector(const VectorND<9> &v)
{
  // return P*v
  return VectorND<6> {
      v(0), v(1), v(2),
      0.5*(v(3) + v(4)), 
      0.5*(v(5) + v(6)),
      0.5*(v(7) + v(8))
  };
}


static inline VectorND<6>
Dev(const VectorND<6> &v)
{
  // Return a Voigt 6-vector representing
  // the deviatoric part of the tensor v
  // represented as a Voigt 6-vector
  VectorND<6> dev = v;
  double mean = (v(0) + v(1) + v(2)) / 3.0;
  dev(0) -= mean;
  dev(1) -= mean;
  dev(2) -= mean;
  return dev;
}


// static inline double 
// Dot(const VectorND<6> &a, const VectorND<6> &b, int type=1)
// {
//   switch (type) {
//   case 3: // stress : strain
//     return a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
//           + 0.5*(a(3)*b(3) + a(4)*b(4) + a(5)*b(5));

//   case 2: // strain : strain
//     return a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
//           + 2.0*(a(3)*b(3) + a(4)*b(4) + a(5)*b(5));

//   case 1: // stress : stress
//   default:
//     return       a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
//           + 2.0*(a(3)*b(3) + a(4)*b(4) + a(5)*b(5));
//   }
// }

static inline double
Dot(const VectorND<6>& a, const VectorND<6>& b, int type = 1)
{
  switch (type) {
  case 1: // stress : stress
      return a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
            + 2.0 * (a(3)*b(3) + a(4)*b(4) + a(5)*b(5));

  case 2: // strain : strain
      return a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
            + 0.5 * (a(3)*b(3) + a(4)*b(4) + a(5)*b(5));

  case 3: // stress : strain
      return a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
            +       (a(3)*b(3) + a(4)*b(4) + a(5)*b(5));

  default:
      return a(0)*b(0) + a(1)*b(1) + a(2)*b(2)
            +       (a(3)*b(3) + a(4)*b(4) + a(5)*b(5));
  }
}

// static inline VectorND<6>
// Mul(const MatrixND<6,6> &A, const VectorND<6> &v)
// {
//   VectorND<6> result{};
//   for (int i=0;i<6;i++)
//     for (int j=0;j<6;j++)
//       result(i) += A(i,j)*v(j);
//   return result;
// }

static inline double 
Oct(const VectorND<6> &v)
{
  return 0;
}

static inline void 
Bun(MatrixND<6,6>& P,
    const VectorND<3>& n1,
    const VectorND<3>& n2,
    const VectorND<3>& n3,
    const VectorND<3>& n4,
    const double scale)
{
  const VectorND<6> pi = {
      n1[0]*n2[0], n1[1]*n2[1], n1[2]*n2[2],
      n1[0]*n2[1], n1[1]*n2[2], n1[2]*n2[0]
  };
  const VectorND<6> pj = {
      n3[0]*n4[0], n3[1]*n4[1], n3[2]*n4[2],
      n3[0]*n4[1], n3[1]*n4[2], n3[2]*n4[0]
  };
  P.addTensorProduct(pi, pj, scale);
}


static inline void
AddVol(VectorND<6>& v, const double scale)
{
  v(0) += scale;
  v(1) += scale;
  v(2) += scale;
}

static inline void
AddVol(MatrixND<6,6>& A, double c)
{
  A(0,0) += c;
  A(0,1) += c;
  A(0,2) += c;
  A(1,0) += c;
  A(1,1) += c;
  A(1,2) += c;
  A(2,0) += c;
  A(2,1) += c;
  A(2,2) += c;
}

static inline void
AddDev(MatrixND<6,6>& A, double c)
{
  const double c13 = c/3.0;
  const double c23 = 2.0*c13;
  const double c12 = 0.5*c;
  A(0,0) += c23;
  A(0,1) -= c13;
  A(0,2) -= c13;
  A(1,0) -= c13;
  A(1,1) += c23;
  A(1,2) -= c13;
  A(2,0) -= c13;
  A(2,1) -= c13;
  A(2,2) += c23;
  A(3,3) += c12;
  A(4,4) += c12;
  A(5,5) += c12;
}

// void
// AddBun(MatrixND<6,6>& A, const VectorND<6>& u, const VectorND<6>& v, 
//        double scale, 
//        Basis eu,
//        Basis ev)
// {

// }

static inline double
J2(const VectorND<6> &v)
{
  // J2 = Dot(Dev(v), Dev(v))/2.0 == NormDev(v)/2
  return ( std::pow((v(0) - v(1)),2) 
        +  std::pow((v(0) - v(2)),2)
        +  std::pow((v(1) - v(2)),2))/6.0
        +  std::pow(v(3),2) + std::pow(v(4),2) + std::pow(v(5),2);
}


// 2nd order Identity Tensor
static constexpr MatrixND<3,3> I1 {{
  1.0, 0.0, 0.0 ,
  0.0, 1.0, 0.0 ,
  0.0, 0.0, 1.0 
}};

// 4th order mixed variant identity tensor (51b)
static constexpr MatrixND<6,6> IImix {{
    1, 0, 0,  0, 0, 0 ,
    0, 1, 0,  0, 0, 0 ,
    0, 0, 1,  0, 0, 0 ,
    0, 0, 0,  1, 0, 0 ,
    0, 0, 0,  0, 1, 0 ,
    0, 0, 0,  0, 0, 1 ,
}};

// 4th order covariant identity tensor (51a)
static constexpr MatrixND<6,6> IIco {{
      1, 0, 0,  0, 0, 0 ,
      0, 1, 0,  0, 0, 0 ,
      0, 0, 1,  0, 0, 0 ,
      0, 0, 0,  2, 0, 0 ,
      0, 0, 0,  0, 2, 0 ,
      0, 0, 0,  0, 0, 2 ,
}};

// 4th order contravariant identity tensor (51a)
static constexpr MatrixND<6,6> IIcon {{
      1, 0, 0,   0 ,  0 ,  0  ,
      0, 1, 0,   0 ,  0 ,  0  ,
      0, 0, 1,   0 ,  0 ,  0  ,
      0, 0, 0,  0.5,  0 ,  0  ,
      0, 0, 0,   0 , 0.5,  0  ,
      0, 0, 0,   0 ,  0 , 0.5 ,
}};

// 4th order Volumetric Tensor (57), or Ivp = ivol ⊗ ivol
// IIvol = I1 tensor I1
static constexpr MatrixND<6,6> IoI {{
      1, 1, 1,  0, 0, 0 ,
      1, 1, 1,  0, 0, 0 ,
      1, 1, 1,  0, 0, 0 ,
      0, 0, 0,  0, 0, 0 ,
      0, 0, 0,  0, 0, 0 ,
      0, 0, 0,  0, 0, 0 ,
}};
static constexpr MatrixND<6,6> IIvol {{
      1, 1, 1,  0, 0, 0 ,
      1, 1, 1,  0, 0, 0 ,
      1, 1, 1,  0, 0, 0 ,
      0, 0, 0,  0, 0, 0 ,
      0, 0, 0,  0, 0, 0 ,
      0, 0, 0,  0, 0, 0 ,
}};

static constexpr VectorND<6> ivol {{1, 1, 1, 0, 0, 0}};

// 4th order Deviatoric Tensor
//
// Note:  this is the contravariant form!
//        usable for s^a = 2G * IIdev^ab * epsilon_b
// (Need a different form for s^a = IIdev ^a_b * sigma^a)
static constexpr MatrixND<6,6> IIdev {{
       2./3.,  -1./3.,  -1./3.,   0 ,  0 ,  0  ,
      -1./3.,   2./3.,  -1./3.,   0 ,  0 ,  0  ,
      -1./3.,  -1./3.,   2./3.,   0 ,  0 ,  0  ,
          0.,      0.,      0.,  0.5,  0 ,  0  ,
          0.,      0.,      0.,   0 , 0.5,  0  ,
          0.,      0.,      0.,   0 ,  0 , 0.5 
}};

// 4th order contravariant deviatoric tensor (Id)
static constexpr MatrixND<6,6> IIdevCon = IIcon - 1./3.*IIvol;
//    0.6667   -0.3333   -0.3333         0         0         0
//   -0.3333    0.6667   -0.3333         0         0         0
//   -0.3333   -0.3333    0.6667         0         0         0
//         0         0         0    0.5000         0         0
//         0         0         0         0    0.5000         0
//         0         0         0         0         0    0.5000

// 4th order covariant deviatoric tensor
static constexpr MatrixND<6,6> IIdevCo  = IIco  - 1./3.*IIvol;

// 4th order mixed variant deviatoric tensor (Idp)
static constexpr MatrixND<6,6> IIdevMix = IImix - 1./3.*IIvol;
//     0.6667   -0.3333   -0.3333         0         0         0
//    -0.3333    0.6667   -0.3333         0         0         0
//    -0.3333   -0.3333    0.6667         0         0         0
//          0         0         0    1.0000         0         0
//          0         0         0         0    1.0000         0
//          0         0         0         0         0    1.0000

} // namespace Voigt

namespace Mises {
}