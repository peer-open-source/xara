//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, Claudio M. Perez
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// 3D prismatic frame element with:
// - Uniform warping from shear and torsion 
// - symmetric cross section,
//
// TODO:
// - FrameLoad stiffness
// - FrameLoad with hinges
//
// Written: cmp 2024
//
#include <Frame/Shape.h>
#include <Frame/BasicFrame3d.h>
#include "PrismFrame3d.h"
#include <Domain.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>

#include <Information.h>
#include <Parameter.h>
#include <ElementResponse.h>
#include <ElementalLoad.h>
#include <FrameSection.h>
#include <FrameTransform.h>
#include <ID.h>
#include <math.h>
#include <stdlib.h>
#include <Exponential.h>
#include <BasicFrameTransf.h>
#include "Force/ForceInterpolation.h"
#include <runtime/commands/modeling/transform/FrameTransformBuilder.hpp>


PrismFrame3d::PrismFrame3d(int tag,
                           const std::array<int, 2>& nodes,
                           double  A, double  E, double  G, 
                           double jx, double iy, double iz,
                           FrameTransformBuilder& tb,
                           double r, int cm,
                           int rz, int ry,
                           int geom,
                           int shear_flag)
  : FiniteElement<2, 3, 6> (tag, ELE_TAG_ElasticBeam3d, nodes, cm),
    BasicFrame3d(),
    basic_system(new BasicFrameTransf3d<6>(tb.template create<2,6>())),
    A(A), E(E), G(G), Jx(jx), 
    Iy(iy), Iz(iz), Iyz(0),
    mass_flag(cm), density(r),
    releasez(rz), releasey(ry),
    geom_flag(geom),
    section_tag(-1),
    shear_flag(shear_flag)
{
  q.zero();
  ke.zero();
  kg.zero();
  km.zero();
  if (!shear_flag) {
    Ay = Az = 0.0;
  }
  else {
    Ay = A;
    Az = A;
  }
}


PrismFrame3d::PrismFrame3d(int tag, 
                           const std::array<int,2>& nodes,
                           FrameSection &section,  
                           FrameTransformBuilder& tb,
                           double density, int cMass, bool use_mass, 
                           int rz, int ry,
                           int geom,
                           int shear_flag
                           )
  : FiniteElement<2, 3, 6>(tag, ELE_TAG_ElasticBeam3d, nodes, cMass),
    BasicFrame3d(),
    basic_system(new BasicFrameTransf3d<6>(tb.template create<2,6>())),
    mass_flag(cMass), density(density),
    releasez(rz), releasey(ry),
    geom_flag(geom),
    section_tag(section.getTag()),
    shear_flag(shear_flag)
{
  q.zero();
  ke.zero();
  kg.zero();
  km.zero();
#if 0
  // 1) Get Area properties
  section_tag = section.getTag();
  section.getIntegral(Field::Unit,   State::Init, A);
  section.getIntegral(Field::UnitZZ, State::Init, Iy);
  section.getIntegral(Field::UnitYY, State::Init, Iz);

  {
    // 2) Get Young and Shear Modulus
    const ID& layout = section.getType();
    const Matrix& Ks = section.getInitialTangent();
    for (int i=0; i<layout.Size(); i++) {
      if (layout(i) == FrameStress::N) {
        E = Ks(i,i)/A;
      }
      else if (layout(i) == FrameStress::Vy) {
        G = Ks(i,i)/A;
      }
      else if (layout(i) == FrameStress::T) {
        G = Ks(i,i)/(Iy + Iz);
      }
    }
  }

  // 3) Remaining Constants
  static constexpr FrameStressLayout scheme = {
    FrameStress::N,
    FrameStress::Vy,
    FrameStress::Vz,
    FrameStress::T,
    FrameStress::My,
    FrameStress::Mz,
  };

  MatrixND<6,6> Kc = section.getTangent<6,scheme>(State::Init);

  Jx = Kc(3,3)/G;
  Iyz = 0.0;

  if (!shear_flag) {
    Ay = Az = 0.0;
  } 
  else {
    Ay = Kc(1,1)/G;
    Az = Kc(2,2)/G;
  }
#else
  Frame::Shape shape_data(3,6);
  section.getShape(shape_data);
  A  =  shape_data.A;
  Iy = *shape_data.Iy;
  Iz = *shape_data.Iz;
  Jx = *shape_data.J;
  E  = *shape_data.E;
  G  = *shape_data.G;
  if (!shear_flag) {
    Ay = Az = 0.0;
  } 
  else {
    Ay = *shape_data.Ay;
    Az = *shape_data.Az;
  }
#endif

  Iyz = 0.0;
  // TODO
  if (!use_mass) {
    if (section.getIntegral(Field::Density, State::Init, density) == 0) {
      ;
    }
  }
}


PrismFrame3d::~PrismFrame3d() 
{
  if (basic_system != nullptr) {
    delete basic_system;
    basic_system = nullptr;
  }
}

int
PrismFrame3d::setNodes()
{
  if (basic_system->initialize(theNodes[0], theNodes[1]) != 0) {
    return -1;
  }
  int status = 0;

  L = basic_system->getInitialLength();
  this->BasicFrame3d::setLength(L);

  if (L == 0.0) {
    opserr << "PrismFrame3d::setDomain  tag: " << this->getTag() << " -- Element has zero length\n";
    total_mass = 0;
    twist_mass = 0;
    phiY = 0;
    phiZ = 0;

    formBasicStiffness(km);
    return -1;
  }

  if (Ay != 0)
    phiY = 12.0 * E * Iz / (L * L * G * Ay);
  else
    phiY = 0.0;
  if (Az != 0)
    phiZ = 12.0 * E * Iy / (L * L * G * Az);
  else
    phiZ = 0.0;
  //
  formBasicStiffness(km);

  total_mass = density*L; 
  twist_mass = (density/A)*Jx*L;

  return 0;
}


inline void
PrismFrame3d::formBasicStiffness(OpenSees::MatrixND<6,6>& kb) const
{    
    kb.zero();
    kb(0,0) = E*A/L;
    kb(5,5) = G*Jx/L;
    if (releasez == 0) {
//    kb(1,1) = kb(2,2) = 4.0*E*Iz/L;  // iz-iz and jz-jz
      kb(1,1) = kb(2,2) = E*Iz*(4+phiY)/(L*(1+phiY));
      kb(1,3) = kb(3,1) = 4.0*E*Iyz/L; // iz-iy and iy-iz
//    kb(1,2) = kb(2,1) = 2.0*E*Iz/L;  // iz-jz and jz-iz
      kb(2,1) = kb(1,2) = E*Iz*(2-phiY)/(L*(1+phiY));
      kb(1,4) = kb(4,1) = 2.0*E*Iyz/L; // iz-jy and jy-iz
    }

    if (releasez == 1)   // release I; TODO: shear correction
      kb(2,2) = 3.0*E*Iz/L;

    if (releasez == 2)   // release J; TODO: shear correction
      kb(1,1) = 3.0*E*Iz/L;

    if (releasey == 0) {
      // kb(3,3) = kb(4,4) = 4.0*E*Iy/L;
      // kb(4,3) = kb(3,4) = 2.0*E*Iy/L;
      kb(3,3) = kb(4,4) = E*Iy*(4.0 + phiZ)/(L*(1+phiZ));
      kb(4,3) = kb(3,4) = E*Iy*(2.0 - phiZ)/(L*(1+phiZ));
    }
    if (releasey == 1)   // release I
      kb(4,4) = 3.0*E*Iy/L;

    if (releasey == 2)   // release J
      kb(3,3) = 3.0*E*Iy/L;
}


int
PrismFrame3d::commitState()
{
  int retVal = 0;
  if ((retVal = this->Element::commitState()) != 0) {
    opserr << "PrismFrame3d::commitState () - failed in base class";
  }    
  retVal += basic_system->commitState();
  return retVal;
}


int
PrismFrame3d::revertToLastCommit()
{
  return basic_system->revertToLastCommit();
}


int
PrismFrame3d::revertToStart()
{
  q.zero();
  return basic_system->revertToStart();
}


int
PrismFrame3d::update()
{
  int ok = basic_system->update();

  const Vector &v = basic_system->getBasicTrialDisp();
  

  // Form the axial force
  double N = E*A/L*v[0];
  double T = G*Jx/L*v[5];

  if (std::fabs(N) < 1e-8)
    ke = km;

  else
    switch (geom_flag) {
      case 0:
        ke = km;
        break;

      case 1:
        kg.zero();
        kg(1,1) = kg(2,2) =  4.0*N*L/30.0;
        kg(1,2) = kg(2,1) = -1.0*N*L/30.0;
        ke = km + kg;
        break;

      case 2:
        {
          // Y is composed of 2x2 blocks:
          //
          // Y = [O  I     O    O 
          //      O  O     I    O
          //      O  O     O    I
          //      O  O  -ks\P   O];
          //
          MatrixND<8,8> Y;
          Y.zero();

          for (int i=0; i<6; i++)
            Y(i, i+2) = L;

          MatrixND<2,2> Km {{
                            E*Iy,  E*Iyz ,
                            E*Iyz, E*Iz  
                           }};

          MatrixND<2,2> Dx {{0,  -1 ,
                             1,   0 }};

          MatrixND<2,2> Phi{0};
          if (G*Ay != 0 && G*Az != 0) {

            Phi = {{ 1/(G*Ay),      0       ,
                           0 ,     1/(G*Az) }};
          } 

          MatrixND<2,2> Ak = Dx;
          Ak.addMatrix(Dx*Phi,  N);
          MatrixND<2,2> C  = Dx*Km*Ak;
          {
            MatrixND<2,2> Ci;
            C.invert(Ci);
            Y.assemble(Ci, 6, 4, -L*N);
            Y.assemble(Ci, 6, 6, -L*T);
          }

          const MatrixND<8,8> eY  = ExpGLn(Y);

          MatrixND<2,2> B3, B4;
          {
            MatrixND<2,2> E12 = eY.extract<0,2,  2,4>();
            MatrixND<2,2> E13 = eY.extract<0,2,  4,6>();
            MatrixND<2,2> E14 = eY.extract<0,2,  6,8>();
            // E12.invert();
            MatrixND<2,2> E12_Inv;
            E12.invert(E12_Inv);

            B3 = E12_Inv*E13,
            B4 = E12_Inv*E14;

            B3 *= -1;
            B4 *= -1;
          }

          MatrixND<4,4> Fci{};
          {
            MatrixND<2,2> O{};
            MatrixND<2,2> I{};
            I.addDiagonal(1.0);
            MatrixND<2,2> E22 = eY.extract<2,4,  2,4>();
            MatrixND<2,2> E23 = eY.extract<2,4,  4,6>();
            MatrixND<2,2> E24 = eY.extract<2,4,  6,8>();
            MatrixND<2,2> E42 = eY.extract<6,8,  2,4>();
            MatrixND<2,2> E43 = eY.extract<6,8,  4,6>();
            MatrixND<2,2> E44 = eY.extract<6,8,  6,8>();
            MatrixND<8,4> Fa{};
            Fa.assemble(B3,         0, 0, 1);
            Fa.assemble(B4,         0, 2, 1);
            Fa.assemble( O,         2, 0, 1);
            Fa.assemble( I,         2, 2, 1);
            Fa.assemble(E22*B3+E23, 4, 0, 1);
            Fa.assemble(E22*B4+E24, 4, 2, 1);
            Fa.assemble(E42*B3+E43, 6, 0, 1);
            Fa.assemble(E42*B4+E44, 6, 2, 1);
            MatrixND<4,8> Fb{};
            Fb.assemble(Dx,              0, 0, 1);
            Fb.assemble(Dx*Phi*Dx*Km*Ak, 0, 2,-1);
            Fb.assemble(Dx,              2, 4, 1);
            Fb.assemble(Dx*Phi*Dx*Km*Ak, 2, 6,-1);
            (Fb*Fa).invert(Fci);
          }

          MatrixND<4,4> Kc{};
          {

            MatrixND<2,2> E32 = eY.extract<4,6,  2,4>();
            MatrixND<2,2> E33 = eY.extract<4,6,  4,6>();
            MatrixND<2,2> E34 = eY.extract<4,6,  6,8>();

            MatrixND<2,2> DxC = Dx*C;
            DxC *= -1;

            Kc.assemble(DxC,              0, 0, 1);
            Kc.assemble(DxC*(E32*B3+E33), 2, 0, 1);
            Kc.assemble(DxC*(E32*B4+E34), 2, 2, 1);
          }

          MatrixND<4,4> Kb = Kc*Fci;

          ke = {{ E*A/L,      0  ,       0  ,        0   ,     0   ,     0   ,
                     0 , -Kb(1,1),  -Kb(1,3),    -Kb(1,0), -Kb(1,2),     0   ,  // i theta_z
                     0 ,  Kb(3,1),   Kb(3,3),     Kb(3,0),  Kb(3,2),     0   ,  // j
                     0 , -Kb(0,1),  -Kb(0,3),    -Kb(0,0), -Kb(0,2),     0   ,  // i theta_y
                     0 ,  Kb(2,1),   Kb(2,3),     Kb(2,0),  Kb(2,2),     0   ,
                     0,       0  ,       0  ,        0   ,     0   ,  G*Jx/L }};
        }
        break;
    }

  q  = ke*v;

  VectorND<6> v0{};
  if (shear_flag)
    formShearLoadDeformations(v0);
  else
    formEulerLoadDeformations(v0);

  q -= km * v0;

  q += this->BasicFrame3d::q0;

  return ok;
}


OpenSees::VectorND<6>&
PrismFrame3d::getBasicForce()
{
  return q;
}


const Matrix &
PrismFrame3d::getTangentStiff()
{
  Vector qw(&q[0], 6);

  Matrix kw(&ke(0,0),6,6);

  return basic_system->getGlobalStiffMatrix(kw, qw);
}


const Matrix &
PrismFrame3d::getInitialStiff()
{
  MatrixND<6,6> ki = this->getBasicTangent(State::Init, 0);

  return basic_system->getInitialGlobalStiffMatrix(Matrix(ki)); // TODO
}


const Vector &
PrismFrame3d::getResistingForce()
{
  double q1 = q[1];
  double q2 = q[2];
  double q3 = q[3];
  double q4 = q[4];
  double q5 = q[5];

  static VectorND<12> pl;
  pl.zero();
  pl[0]  = -q[0];           // Ni
#if 0
  pl[1]  =  (q1 + q2)/L;  // Viy
  pl[2]  = -(q3 + q4)/L;  // Viz
  pl[7]  = -pl[1];        // Vjy
  pl[8]  = -pl[2];        // Vjz
#endif
  pl[3]  = -q5;            // Ti
  pl[4]  =  q3;
  pl[5]  =  q1;
  pl[6]  =  q[0];          // Nj
  pl[9]  =  q5;            // Tj
  pl[10] =  q4;
  pl[11] =  q2;

  // 2. Element loads
  VectorND<12> pf{0.0};
  // 2.1 Legacy load classes
  double p0[5]{};
  if (eleLoads.size() > 0)
    this->computeReactions(p0);

  pf[0] = p0[0];
  pf[1] = p0[1];
  pf[7] = p0[2];
  pf[2] = p0[3];
  pf[8] = p0[4];

  // 2.2 Frame load classes
  for (auto load : frame_loads) {
    load->template addParticularBoundary<NDF>(pf, L, 
        basic_system->t.getInitialRotation(),
        basic_system->t.getRotation());
  }

  // 3. Push to global system
#if 0
  static VectorND<12> pg;
  static Vector wrapper(pg);

  pg  = basic_system->t.pushResponse(pl);
  pg += basic_system->linear.pushResponse(pf);
#else

  static Vector wrapper(pl);
  basic_system->t.push(pl, Transform::Total);
  if (pf.norm() > 0.0) [[unlikely]] {
    basic_system->linear.push(pf, Transform::Rotation);
    pl += pf;
  }
#endif
  // Subtract other external nodal loads ... P_res = P_int - P_ext
  // if (total_mass != 0.0)
  //   wrapper.addVector(1.0, p_iner, -1.0);

  return wrapper;
}

OpenSees::MatrixND<6,6>&
PrismFrame3d::getBasicTangent(State flag, int rate)
{
  return ke;
}


void
PrismFrame3d::formShearLoadDeformations(OpenSees::VectorND<6>& v) const
{
  double GAy = G * Ay;
  double GAz = G * Az;
  double Qy = 0;
  double Qz = 0;
  double GJ = G * Jx;
  constexpr static int nsr = 6;
  static constexpr FrameStressLayout scheme = {
    FrameStress::N,
    FrameStress::Vy,
    FrameStress::Vz,
    FrameStress::T,
    FrameStress::My,
    FrameStress::Mz,
  };

  const MatrixND<nsr,nsr> Ks {{
    //            N           |           M            |
         E*A,     0.,     0.,      0.,   E*Qy,  -E*Qz,  
          0.,    GAy,     0.,   -G*Qy,     0.,     0.,  
          0.,     0.,    GAz,    G*Qz,     0.,     0.,  
    //                        |                        |
          0.,  -G*Qy,   G*Qz,      GJ,     0.,     0.,  
        E*Qy,     0.,     0.,      0.,  E*Iy , -E*Iyz,
       -E*Qz,     0.,     0.,      0., -E*Iyz,  E*Iz ,
  }};

  ForceInterpolation<nsr,0,6,NDF,scheme> interp{};

  v.zero();
  double jsx = 1.0/L;
  for (FrameLoad* load : frame_loads) {
    for (auto [xp, wp] : load->particular_quadrature()) {
      VectorND<nsr> ep{}, sp{};

      load->template addParticularSolution<nsr, scheme>(sp, xp*L, L, 
          basic_system->t.getInitialRotation(), 
          basic_system->t.getRotation());
      Ks.rsolve(sp, ep);
      // v0 += B^(Fs sp) w
      interp.integrate(ep, xp, wp*L, jsx, v);
    }
  }
}


void
PrismFrame3d::formEulerLoadDeformations(OpenSees::VectorND<6>& v) const
{
  double Qy = 0;
  double Qz = 0;
  // double Ry = 0;
  // double Rz = 0;
  double GJ = G * Jx;
  constexpr static int nsr = 4;
  static constexpr FrameStressLayout scheme = {
    FrameStress::N,
    FrameStress::T,
    FrameStress::My,
    FrameStress::Mz,
  };

  const MatrixND<nsr,nsr> Ks {{
    //        |           M            |
         E*A,      0.,   E*Qy,  -E*Qz,  
    //        |                        |
          0.,      GJ,     0.,     0.,  
        E*Qy,      0.,  E*Iy , -E*Iyz,
       -E*Qz,      0., -E*Iyz,  E*Iz ,
  }};

  ForceInterpolation<nsr,0,6,NDF,scheme> interp{};

  v.zero();
  double jsx = 1.0/L;
  for (FrameLoad* load : frame_loads) {
    for (auto [xp, wp] : load->particular_quadrature()) {
      VectorND<nsr> ep{}, sp{};

      load->template addParticularSolution<nsr, scheme>(sp, xp*L, L, 
          basic_system->t.getInitialRotation(), 
          basic_system->t.getRotation());
      Ks.rsolve(sp, ep);
      // v0 += B^(Fs sp) w
      interp.integrate(ep, xp, wp*L, jsx, v);
    }
  }
}


const Matrix &
PrismFrame3d::getMass()
{
  if (total_mass == 0.0) {
    thread_local MatrixND<12,12> M;
    M.zero();
    thread_local Matrix Wrapper{M};
    return Wrapper;
  }
  else if (mass_flag == 0)  {
    // Lumped mass matrix

    thread_local MatrixND<12,12> M;
    M.zero();
    thread_local Matrix Wrapper{M};
    double m = 0.5*total_mass;
    M(0,0) = m;
    M(1,1) = m;
    M(2,2) = m;
    M(6,6) = m;
    M(7,7) = m;
    M(8,8) = m;
    return Wrapper;
  }
  else {

    // Consistent (cubic, prismatic) mass matrix

    if (!shear_flag) {
      double L  = basic_system->getInitialLength();
      double m  = total_mass/420.0;
      double mx = twist_mass;
      thread_local MatrixND<12,12> M{0};
      thread_local Matrix Wrapper{M};

      M(0,0) = M(6,6) = m*140.0;
      M(0,6) = M(6,0) = m*70.0;

      M(3,3) = M(9,9) = mx/3.0; // Twisting
      M(3,9) = M(9,3) = mx/6.0;

      M( 2, 2) = M( 8, 8) =  m*156.0;
      M( 2, 8) = M( 8, 2) =  m*54.0;
      M( 4, 4) = M(10,10) =  m*4.0*L*L;
      M( 4,10) = M(10, 4) = -m*3.0*L*L;
      M( 2, 4) = M( 4, 2) = -m*22.0*L;
      M( 8,10) = M(10, 8) = -M(2,4);
      M( 2,10) = M(10, 2) =  m*13.0*L;
      M( 4, 8) = M( 8, 4) = -M(2,10);

      M( 1, 1) = M( 7, 7) =  m*156.0;
      M( 1, 7) = M( 7, 1) =  m*54.0;
      M( 5, 5) = M(11,11) =  m*4.0*L*L;
      M( 5,11) = M(11, 5) = -m*3.0*L*L;
      M( 1, 5) = M( 5, 1) =  m*22.0*L;
      M( 7,11) = M(11, 7) = -M(1,5);
      M( 1,11) = M(11, 1) = -m*13.0*L;
      M( 5, 7) = M( 7, 5) = -M(1,11);

      // Transform local mass matrix to global system
      return basic_system->getGlobalMatrixFromLocal(Wrapper);
    }
    else {
      static Matrix mlTrn(12, 12), mlRot(12, 12), ml(12, 12);
      mlTrn.Zero();
      mlRot.Zero();
      ml.Zero();
      double c1x  = density * L / 210.0;
      mlTrn(0, 0) = mlTrn(6, 6) = c1x * 70.0;
      mlTrn(0, 6) = mlTrn(6, 0) = c1x * 35.0;
      double c2x                = density / A * Jx * L / 210.0;
      mlTrn( 3, 3) = mlTrn( 9, 9) = c2x * 70.0;
      mlTrn( 3, 9) = mlTrn( 9, 3) = c2x * 35.0;
      double c1y                = c1x / pow(1.0 + phiY, 2);
      mlTrn( 2, 2) = mlTrn( 8, 8) = c1y * (70.0 * phiY * phiY + 147.0 * phiY + 78.0);
      mlTrn( 2, 8) = mlTrn( 8, 2) = c1y * (35.0 * phiY * phiY + 63.0 * phiY + 27.0);
      mlTrn( 4, 4) = mlTrn(10, 10) = c1y * L * L / 4.0 * (7.0 * phiY * phiY + 14.0 * phiY + 8.0);
      mlTrn( 4,10) = mlTrn(10, 4) = -c1y * L * L / 4.0 * (7.0 * phiY * phiY + 14.0 * phiY + 6.0);
      mlTrn( 2, 4) = mlTrn(4, 2) = -c1y * L / 4.0 * (35.0 * phiY * phiY + 77.0 * phiY + 44.0);
      mlTrn( 8,10) = mlTrn(10, 8) = -mlTrn(2, 4);
      mlTrn( 2,10) = mlTrn(10, 2) = c1y * L / 4.0 * (35.0 * phiY * phiY + 63.0 * phiY + 26.0);
      mlTrn( 4, 8) = mlTrn(8, 4) = -mlTrn(2, 10);
      double c2y                = density / A * Iy / (30.0 * L * pow(1.0 + phiY, 2));
      mlRot(2, 2) = mlRot(8, 8) = c2y * 36.0;
      mlRot(2, 8) = mlRot(8, 2) = -mlRot(2, 2);
      mlRot(4, 4) = mlRot(10, 10) = c2y * L * L * (10.0 * phiY * phiY + 5.0 * phiY + 4.0);
      mlRot(4, 10) = mlRot(10, 4) = c2y * L * L * (5.0 * phiY * phiY - 5.0 * phiY - 1.0);
      mlRot(2, 4) = mlRot(4, 2) = mlRot(2, 10) = mlRot(10, 2) = c2y * L * (15.0 * phiY - 3.0);
      mlRot(4, 8) = mlRot(8, 4) = mlRot(8, 10) = mlRot(10, 8) = -mlRot(2, 4);
      double c1z                                              = c1x / pow(1.0 + phiZ, 2);
      mlTrn(1, 1) = mlTrn(7, 7) = c1z * (70.0 * phiZ * phiZ + 147.0 * phiZ + 78.0);
      mlTrn(1, 7) = mlTrn(7, 1) = c1z * (35.0 * phiZ * phiZ + 63.0 * phiZ + 27.0);
      mlTrn(5, 5) = mlTrn(11, 11) = c1z * L * L / 4.0 * (7.0 * phiZ * phiZ + 14.0 * phiZ + 8.0);
      mlTrn(5, 11) = mlTrn(11, 5) = -c1z * L * L / 4.0 * (7.0 * phiZ * phiZ + 14.0 * phiZ + 6.0);
      mlTrn(1, 5) = mlTrn(5, 1) = c1z * L / 4.0 * (35.0 * phiZ * phiZ + 77.0 * phiZ + 44.0);
      mlTrn(7, 11) = mlTrn(11, 7) = -mlTrn(1, 5);
      mlTrn(1, 11) = mlTrn(11, 1) = -c1z * L / 4.0 * (35.0 * phiZ * phiZ + 63.0 * phiZ + 26.0);
      mlTrn(5, 7) = mlTrn(7, 5) = -mlTrn(1, 11);
      double c2z                = density / A * Iz / (30.0 * L * pow(1.0 + phiZ, 2));
      mlRot(1, 1) = mlRot(7, 7) = c2z * 36.0;
      mlRot(1, 7) = mlRot(7, 1) = -mlRot(1, 1);
      mlRot(5, 5) = mlRot(11, 11) = c2z * L * L * (10.0 * phiZ * phiZ + 5.0 * phiZ + 4.0);
      mlRot(5, 11) = mlRot(11, 5) = c2z * L * L * (5.0 * phiZ * phiZ - 5.0 * phiZ - 1.0);
      mlRot(1, 5) = mlRot(5, 1) = mlRot(1, 11) = mlRot(11, 1) = -c2z * L * (15.0 * phiZ - 3.0);
      mlRot(5, 7) = mlRot(7, 5) = mlRot(7, 11) = mlRot(11, 7) = -mlRot(1, 5);
      // add translational and rotational parts
      ml = mlTrn + mlRot;

      // Transform local mass matrix to global system
      return basic_system->getGlobalMatrixFromLocal(ml);
    }
  }
}


void
PrismFrame3d::Print(OPS_Stream &s, int flag)
{
  const ID& node_tags = this->getExternalNodes();
  double L = basic_system->getInitialLength();

  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
      s << OPS_PRINT_JSON_ELEM_INDENT << "{";
      s << "\"name\": " << this->getTag();
      s << ", ";
      s << "\"type\": \"" << this->getClassType() << "\"";
      s << ", ";

      s << "\"nodes\": [" << node_tags(0) << ", " 
                          << node_tags(1) << "]";
      s << ", ";

      s << "\"massperlength\": " << total_mass/L;
      s << ", ";

      s << "\"releasez\": "<< releasez << ", ";
      s << "\"releasey\": "<< releasey << ", ";                
      s << "\"transform\": " << basic_system->getTag();
      s << ", ";
      s << "\"shear_flag\": " << shear_flag << ", ";

      // 
      if (section_tag > 0) {
        s << "\"section\": " << section_tag << ", ";
      }
      s << "\"E\": "  << E  << ", ";
      s << "\"G\": "  << G  << ", ";
      s << "\"A\": "  << A  << ", ";
      s << "\"Ay\": "  << Ay  << ", ";
      s << "\"Az\": "  << Az  << ", ";
      s << "\"Jx\": " << Jx << ", ";
      s << "\"Iy\": " << Iy << ", ";
      s << "\"Iz\": " << Iz;

      //
      s << "}";
      return;
  }

  this->getResistingForce(); 

  if (flag == -1) {
    int eleTag = this->getTag();
    s << "EL_BEAM\t" << eleTag << "\t";
    s << "\t" << node_tags(0) << "\t" << node_tags(1);
    s << "\t0\t0.0000000\n";
  }

  else if (flag == 2) {
    static Vector xAxis(3);
    static Vector yAxis(3);
    static Vector zAxis(3);

    basic_system->getLocalAxes(xAxis, yAxis, zAxis);

    s << "#PrismFrame3d\n";
    s << "#LocalAxis " << xAxis(0) << " " << xAxis(1) << " " << xAxis(2);
    s << " " << yAxis(0) << " " << yAxis(1) << " " << yAxis(2) << " ";
    s << zAxis(0) << " " << zAxis(1) << " " << zAxis(2) << "\n";

    const Vector &xi = theNodes[0]->getCrds();
    const Vector &node2Crd = theNodes[1]->getCrds();
    const Vector &node1Disp = theNodes[0]->getDisp();
    const Vector &node2Disp = theNodes[1]->getDisp();

    s << "#NODE " << xi(0) << " " << xi(1) << " " << xi(2)
            << " " << node1Disp(0) << " " << node1Disp(1) << " " << node1Disp(2)
            << " " << node1Disp(3) << " " << node1Disp(4) << " " << node1Disp(5) << "\n";

    s << "#NODE " << node2Crd(0) << " " << node2Crd(1) << " " << node2Crd(2)
            << " " << node2Disp(0) << " " << node2Disp(1) << " " << node2Disp(2)
            << " " << node2Disp(3) << " " << node2Disp(4) << " " << node2Disp(5) << "\n";
  }
  
  if (flag == OPS_PRINT_CURRENTSTATE) {
    s << "\n  PrismFrame3d: " << this->getTag() << "\n";
    s << "\tConnected Nodes: " << node_tags;
    s << "\tCoordTransf: " << basic_system->getTag() << "\n";
    s << "\tmass density:  " << total_mass/L << ", mass_type: " << mass_flag << "\n";
    s << "\trelease about z:  " << releasez << "\n";
    s << "\trelease about y:  " << releasey << "\n";
    return;
  }
}


Response*
PrismFrame3d::setResponse(const char **argv, int argc, OPS_Stream &output)
{

  Response *theResponse = nullptr;
  const ID& node_tags = this->getExternalNodes();

  output.tag("ElementOutput");
  output.attr("eleType", this->getClassType());
  output.attr("eleTag",  this->getTag());
  output.attr("node1",  node_tags(0));
  output.attr("node2",  node_tags(1));
  
  // Global forces
  if (strcmp(argv[0],"force") == 0 || 
      strcmp(argv[0],"forces") == 0 ||
      strcmp(argv[0],"globalForce") == 0 || 
      strcmp(argv[0],"globalForces") == 0) {


    output.tag("ResponseType","Px_1");
    output.tag("ResponseType","Py_1");
    output.tag("ResponseType","Pz_1");
    output.tag("ResponseType","Mx_1");
    output.tag("ResponseType","My_1");
    output.tag("ResponseType","Mz_1");
    output.tag("ResponseType","Px_2");
    output.tag("ResponseType","Py_2");
    output.tag("ResponseType","Pz_2");
    output.tag("ResponseType","Mx_2");
    output.tag("ResponseType","My_2");
    output.tag("ResponseType","Mz_2");

    theResponse =  new ElementResponse(this, 2, Vector(12));

  // local forces
  } else if (strcmp(argv[0],"localForce") == 0 || 
             strcmp(argv[0],"localForces") == 0) {

    output.tag("ResponseType","N_1");
    output.tag("ResponseType","Vy_1");
    output.tag("ResponseType","Vz_1");
    output.tag("ResponseType","T_1");
    output.tag("ResponseType","My_1");
    output.tag("ResponseType","Mz_1");
    output.tag("ResponseType","N_2");
    output.tag("ResponseType","Vy_2");
    output.tag("ResponseType","Vz_2");
    output.tag("ResponseType","T_2");
    output.tag("ResponseType","My_2");
    output.tag("ResponseType","Mz_2");

    theResponse =  new ElementResponse(this, 3, Vector(12));

  // basic forces
  } else if (strcmp(argv[0],"basicForce") == 0 || 
             strcmp(argv[0],"basicForces") == 0) {

    output.tag("ResponseType","N");
    output.tag("ResponseType","Mz_1");
    output.tag("ResponseType","Mz_2");
    output.tag("ResponseType","My_1");
    output.tag("ResponseType","My_2");
    output.tag("ResponseType","T");
    
    theResponse = new ElementResponse(this, 4, Vector(NBV));

  }  else if (strcmp(argv[0],"deformations") == 0 || 
              strcmp(argv[0],"basicDeformations") == 0) {
    
    output.tag("ResponseType","eps");
    output.tag("ResponseType","theta11");
    output.tag("ResponseType","theta12");
    output.tag("ResponseType","theta21");
    output.tag("ResponseType","theta22");
    output.tag("ResponseType","phi");
    theResponse = new ElementResponse(this, 5, Vector(NBV));
  }

  else if (strcmp(argv[0],"sectionX") == 0) {
    if (argc > 2) {
      double xL = atof(argv[1]);
      if (xL < 0.0)
        xL = 0.0;
      if (xL > 1.0)
        xL = 1.0;
      if (strcmp(argv[2],"forces") == 0) {
        theResponse = new ElementResponse(this,6,Vector(6));
        Information &info = theResponse->getInformation();
        info.theDouble = xL;
      }
    }   
  }

  // 110-111: sections
  else if ((strcmp(argv[0], "sectionTags") == 0) && section_tag > 0)
    theResponse = new ElementResponse(this, 110, ID(1));

  if (theResponse == nullptr)
    theResponse = basic_system->setResponse(argv, argc, output);

  output.endTag(); // ElementOutput

  return theResponse;
}

int
PrismFrame3d::getResponse(int responseID, Information &info)
{
  double L = basic_system->getInitialLength();
  double oneOverL = 1.0/L;
  static Vector Res(12);
  Res = this->getResistingForce();
  static Vector s(6);

  switch (responseID) {
  case 1: // stiffness
    return info.setMatrix(this->getTangentStiff());
    
  case 2: // global forces
    return info.setVector(Res);
    
  case 3: { // local forces
    static Vector P(12);
    P.Zero();
    double V, Mi, Mj, T;
    // Axial
    double N = q[0];
    P(6) =  N;
    P(0) = -N + p0[0];
    
    // Torsion
    T = q[5];
    P(9) =  T;
    P(3) = -T;
    
    // Moments about z and shear along y
    Mi    = q[1];
    Mj    = q[2];
    P(5)  = Mi;
    P(11) = Mj;
    V     = (Mi + Mj)*oneOverL;
    P(1)  =  V+p0[1];
    P(7)  = -V+p0[2];
    
    // Moments about y and shear along z
    Mi    = q[3];
    Mj    = q[4];
    P(4)  = Mi;
    P(10) = Mj;
    V     = (Mi + Mj)*oneOverL;
    P(2)  = -V + p0[3];
    P(8)  =  V + p0[4];

    return info.setVector(P);
  } 
  case 4: // basic forces
    return info.setVector(q);

  case 5:
    return info.setVector(basic_system->getBasicTrialDisp());

  case 6: {
    double xL = info.theDouble;
    double x = xL*L;
    
    s(0) = q[0] + wx*(L-x);
    s(1) = q[1]*(xL-1.0) + q[2]*xL + 0.5*wy*x*(x-L);
    s(2) = (q[1] + q[2])/L + wy*(x-0.5*L);
    s(3) = q[3]*(xL-1.0) + q[4]*xL - 0.5*wz*x*(x-L);
    s(4) = (q[3] + q[4])/L - wz*(x-0.5*L);
    s(5) = q[5];

    return info.setVector(s);
  }
  case 110: {
    static ID tags(1);
    tags(0) = section_tag;
    return info.setID(tags);
  }
  default:
    break;
  }
  return -1;
}


const Vector&
PrismFrame3d::getResistingForceSensitivity(int gradNumber)
{
  static Vector P(12);
  P.Zero();

  VectorND<NBV> dqdh = this->getBasicForceGrad(gradNumber);

  // Transform forces
  double dp0dh[6]{};
  this->addReactionGrad(dp0dh, gradNumber, basic_system->getLengthGrad());
  Vector dp0dhVec(dp0dh, 6);

  if (basic_system->isShapeSensitivity()) {
    //
    // dqdh += K dvdh|_ug
    //
    dqdh.addMatrixVector(1.0, this->getBasicTangent(State::Pres, 0), 
                         basic_system->getBasicDisplFixedGrad(), 1.0);

    // dAdh^T q
    P = basic_system->getGlobalResistingForceShapeSensitivity(this->getBasicForce(), 
                                                              dp0dhVec, gradNumber);
  }

  // A^T (dqdh + k dAdh u)
  P += basic_system->getGlobalResistingForce(dqdh, dp0dhVec);

  return P;
}

int
PrismFrame3d::getResponseSensitivity(int responseID, int gradNumber, Information& info)
{
  // Basic deformation sensitivity
  if (responseID == 3) {
    const Vector& dvdh = basic_system->getBasicDisplTotalGrad(gradNumber);
    return info.setVector(dvdh);
  }

  // Basic force sensitivity
  else if (responseID == 7) {
    static Vector dqdh(6);

    const Vector& dvdh = basic_system->getBasicDisplTotalGrad(gradNumber);
#if 0
    dqdh.addMatrixVector(0.0, K_pres, dvdh, 1.0);
#endif
    dqdh.addVector(1.0, this->getBasicForceGrad(gradNumber), 1.0);

    return info.setVector(dqdh);
  }

  else
    return -1;
}


int
PrismFrame3d::setParameter(const char **argv, int argc, Parameter &param)
{

  int status = this->FiniteElement<2,3,6>::setParameter(argv, argc, param);

  if (status != -1)
    return status;

  if (argc < 1)
    return -1;
  
  const char* name = argv[0];
  if (strcmp(name,"section") == 0) {
    if (argc < 3)
      return -1;
    else if (argc == 3) {
      name = argv[2];
    }
    else if (strcmp(argv[2], "material") == 0) {
      if (argc < 5)
        return -1;
      else
        name = argv[4];
    }
  }

  if (strcmp(name,"E") == 0) {
    param.setValue(E);
    return param.addObject(Param::E,  this);
  }

  if (strcmp(argv[0],"rho") == 0) {
    param.setValue(rho);
    return param.addObject(Param::Rho, this);
  }

  if (strcmp(name,"A") == 0) {
    param.setValue(A);
    return param.addObject(Param::A,  this);
  }

  if (strcmp(name,"Ay") == 0) {
    param.setValue(Ay);
    return param.addObject(Param::Ay,  this);
  }

  if (strcmp(name,"Az") == 0) {
    param.setValue(Az);
    return param.addObject(Param::Az,  this);
  }

  if (strcmp(name,"Iy") == 0) {
    param.setValue(Iy);
    return param.addObject(Param::Iy, this);
  }

  if (strcmp(name,"Iz") == 0) {
    param.setValue(Iz);
    return param.addObject(Param::Iz, this);
  }

  if (strcmp(argv[0],"G") == 0) {
    param.setValue(G);
    return param.addObject(Param::G, this);
  }

  if (strcmp(argv[0],"J") == 0) {
    param.setValue(Jx);
    return param.addObject(Param::J, this);
  }

  if (strcmp(argv[0],"releasez") == 0) {
    param.setValue(releasez);
    return param.addObject(Param::HingeZ, this);
  }

  if (strcmp(argv[0],"releasey") == 0) {
    param.setValue(releasey);
    return param.addObject(Param::HingeY, this);
  }
  return -1;
}

int
PrismFrame3d::updateParameter(int param, Information &info)
{
    int status = this->FiniteElement<2,3,6>::updateParameter(param, info);
    if (status != -1)
      return status;

    switch (param) {
      case -1:
        return -1;
      case Param::E:
        E = info.theDouble;
        return 0;
      case Param::G:
        G = info.theDouble;
        return 0;
      case Param::A:
        A = info.theDouble;
        return 0;
      case Param::Iz:
        Iz = info.theDouble;
        return 0;
      case Param::Iy:
        Iy = info.theDouble;
        return 0;
      case Param::J:
        Jx = info.theDouble;
        return 0;

      case Param::Rho:
        rho = info.theDouble;
        return 0;
      
      case Param::HingeZ:
        releasez = (int)info.theDouble;
        if (releasez < 0 || releasez > 3)
          releasez = 0;
        return 0;

      case Param::HingeY:
        releasey = (int)info.theDouble;
        if (releasey < 0 || releasey > 3)
          releasey = 0;
        return 0;

      default:
        return -1;
    }

    // Update the element state
    formBasicStiffness(km);
}


VectorND<6>
PrismFrame3d::getBasicForceGrad(int gradNumber)
{

  double L   = basic_system->getInitialLength();

  double
      dEIy = 0.0,
      dEIz = 0.0,
      dEA  = 0.0,
      dGAy = 0.0,
      dGAz = 0.0,
      dGJ  = 0.0;

  switch (parameterID) {
    case Param::E:
      dEIy = this->Iy;
      dEIz = this->Iz;
      dEA  = this->A;
      break;
    case Param::A:
      dEA  = this->E;
      break;
    case Param::Iy:
      dEIy = this->E;
      break;
    case Param::Iz:
      dEIz = this->E;
      break;
    default:
//    if (basic_system->isShapeSensitivity()) {
//      dEIy = E*Iy*dLi;
//      dEIz = E*Iz*dLi;
//      dEA  = E*A*dLi;
//    }
      break;
      ;
  }
 
  MatrixND<6,6> dK;
  dK.zero();
  dK(0,0) = dEA/L;
  dK(5,5) = dGJ/L;
  if (releasez == 0) {
    dK(1,1) = dK(2,2) = 4.0*dEIz/L;
    dK(2,1) = dK(1,2) = 2.0*dEIz/L;
  }
  if (releasez == 1)   // release I
    dK(2,2) = 3.0*dEIz/L;

  if (releasez == 2)   // release J
    dK(1,1) = 3.0*dEIz/L;


  if (releasey == 0) {
    dK(3,3) = dK(4,4) = 4.0*dEIy/L;
    dK(4,3) = dK(3,4) = 2.0*dEIy/L;
  }
  if (releasey == 1)   // release I
    dK(4,4) = 3.0*dEIy/L;

  if (releasey == 2)   // release J
    dK(3,3) = 3.0*dEIy/L;

  const Vector &v  = basic_system->getBasicTrialDisp();

  VectorND<NBV> dq = dK*v;

  double dL = basic_system->getLengthGrad();

  if (dL != 0.0)
    dq.addMatrixVector(1.0, this->getBasicTangent(State::Pres,0), v, -dL/L);

  return dq;
}

