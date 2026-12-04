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

// Description: This file contains the implementation for the Borja material class.
// MultiaxialCyclicPlasticity for class
//
//
// [1] Borja R.I, Amies, A.P. "Multiaxial Cyclic Plasticity Model for Clays",
//     ASCE J.Geotech.Eng.Vol 120, No 6, 1051 - 1070
//            

// Written: Diego Turello(*), Alborz Ghofrani and Pedro Arduino
//			Sep 2017, University of Washington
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

class J2CyclicBoundingSurface : public NDMaterial {

public:

	// full constructor
	J2CyclicBoundingSurface(int tag, 
		int classTag,
		double G,
		double K,
		double su,
		double rho,
		double h,
		double m,
		double h0,
		double chi,
		double beta);

	// destructor
	virtual ~J2CyclicBoundingSurface();

	const char *getClassType() const override { return "J2CyclicBoundingSurface"; }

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
	static char unsigned m_ElastFlag;	// 1: enforce elastic response

protected:
    enum class HardenMean {
		Arithmetic,
		Harmonic
	} m_hardeningMean = HardenMean::Harmonic;

    // material parameters
	double m_su;          // undrained shear strength
	double m_R;           // radius of the bounding surface
	double m_bulk;        // bulk modulus
	double m_shear;       // shear modulus
	double m_density;     // material density
	double m_h_par;       // exponential hardening parameter
	double m_m_par;       // exponential hardening parameter
	double m_h0_par;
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
	int	integrate();

	void    calcInitialTangent();
	const Matrix& calcTangent();


	double trace(const VectorND<6>& V) const;
	double inner_product(const VectorND<6> &x, const VectorND<6> &y, int type);
	double vector_norm(const VectorND<6> &x, int type);

	VectorND<6> convert_to_stressLike(const VectorND<6>& v);

private:
	void	elastic_integrator();
	int     plastic_integrator();
	void    viscoElastic_integrator();
	// hardening function
	int hardening(double kappa, double& H, double & dH) const;
	int compute_psi(double kappa, bool restart, double& psi, double& dpsi) const;

	double YieldRadius(double kappa) const {
	  return std::sqrt(8. / 3.)*m_su;
	}

	constexpr static double small = 1.0e-10;
    constexpr static int max_iterations = 50;
	constexpr static bool new_algorithm = true;
};

} // namespace OpenSees
