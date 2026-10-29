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
//
//
// [1] Borja R.I, Amies, A.P. "Multiaxial Cyclic Plasticity Model for Clays",
//     ASCE J.Geotech.Eng.Vol 120, No 6, 1051 - 1070
//            
//
// Written: Diego Turello(*), Alborz Ghofrani and Pedro Arduino
//            Sep 2017, University of Washington
//          (*) Universidad Nacional de C�rdoba, FCEFyN. Depto Estructuras.
//              Universidad Tecnol�gica Nacional, GIMNI.
//              CONICET
//
#pragma once

#include <stdlib.h> 
#include <math.h> 

#include <Vector.h>
#include <Matrix.h>
#include <VectorND.h>
#include <MatrixND.h>
#include <NDMaterial.h>


namespace OpenSees {

class BorjaAmies : public NDMaterial {

public:
    // full constructor
    BorjaAmies(int tag, 
        int classTag,
        double G,
        double K,
        double su,
        double rho,
        double h,
        double m,
        double chi,
        double beta);

    // destructor
    virtual ~BorjaAmies();

    const char *getClassType() const override {return "BorjaAmies";}

    NDMaterial* getCopy(const char *type) override;
    NDMaterial *getCopy() override =0;

    // swap history variables
    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;

    double getRho() final {return m_density;}


    virtual int setParameter(const char **argv, int argc, Parameter &);
    virtual int updateParameter(int responseID, Information &);
    virtual int activateParameter(int paramID);

    virtual const Matrix& getDampTangent();

    // print out material data
    void Print(OPS_Stream &s, int flag) final;


private:
    static char unsigned m_ElastFlag;    // 1: enforce elastic response

protected:
    enum class HardenMean {
        Arithmetic,
        Harmonic
    } m_hardeningMean = HardenMean::Harmonic;

    enum class HardeningType {
        Exponential,
        Hyperbolic
    };

    struct {
        // material parameters
        HardeningType curve_type = HardeningType::Exponential;
        double K;           // bulk modulus
        double G;           // shear modulus
        double density;     // material density
        double Su;          // undrained shear strength
        double R;           // radius of the bounding surface

        struct {
            double H;       // exponential hardening parameter
            double m;       // exponential hardening parameter
        } curve_power;

        double chi;         // viscous parameter
        double beta;        // Integration scheme parameter beta = 0, explicit. beta = 1, implicit. beta = 0.5 mid point rule
    } m_data;

    // material parameters
    double m_bulk;        // bulk modulus
    double m_shear;       // shear modulus
    double m_density;     // material density
    double m_su;          // undrained shear strength
    double m_R;           // radius of the bounding surface
    double m_beta;        // Integration scheme parameter beta = 0, explicit. beta = 1, implicit. beta = 0.5 mid point rule


    // internal variables
    VectorND<6> m_sigma0_n;           // sigma0 time n
    VectorND<6> m_sigma0_np1;         // sigma0 time n+1
    double m_kappa_n;            // kappa  time n
    double m_kappa_np1;          // kappa  time n+1
    double m_psi_n;              // hardening variable time n
    double m_psi_np1;            // hardening variable time n+1
    double m_kappa_inf;          // kappa inf  

    // material response 
    VectorND<6> m_stress_n;           // stress vector time n
    VectorND<6> m_stress_np1;         // stress vector time n+1
    VectorND<6> m_stress_vis_n;
    VectorND<6> m_stress_vis_n1;
    VectorND<6> m_stress_t_n1;
    Matrix m_Cep;
    Matrix m_Ce;
    MatrixND<6,6> mn_Cep;

    // viscous behavior
    double m_chi;
    Matrix m_D;

    // material input
    VectorND<6> m_strain_n;           // strain vector time n
    VectorND<6> m_strain_np1;         // strain vector time n+1
    VectorND<6> m_strainRate_n;
    VectorND<6> m_strainRate_n1;

    Vector return_vector;

    bool m_isElast2Plast;

    // zero internal variables
    void zero();

    // plasticity integration routine
    int    integrate();

    void    calcInitialTangent();
    const Matrix& calcTangent();


    double inner_product(const VectorND<6> &x, const VectorND<6> &y, int type);
    double vector_norm(const VectorND<6> &x, int type);

    VectorND<6> convert_to_stressLike(const VectorND<6>& v);

private:
    void    elastic_integrator();
    int     plastic_integrator();
    void    viscoElastic_integrator();

    // H, dH/dkappa, and H(kappa)/H(kappa_ref). A positive infinite
    // reference omits the old compliance; zero references are handled by compute_psi.
    int hardening(double kappa, double kappa_ref,
                  double& H, double& dH, double& ratio) const;
    int compute_psi(double kappa, bool restart, double& psi, double& dpsi) const;

    double YieldRadius(double kappa) const {
      return std::sqrt(8. / 3.)*m_su;
    }

    constexpr static double small = 1.0e-10;
    constexpr static int max_iterations = 50;
};

} // namespace OpenSees
