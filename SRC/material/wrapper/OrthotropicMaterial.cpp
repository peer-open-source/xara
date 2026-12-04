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
                                                                        
// $Revision: 1.4 $
// $Date: 2020-04-19 23:01:25 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/OrthotropicMaterial.h,v $

// Davide Raino, Massimo Petracca - ASDEA Software, Italy
//
// A Generic Orthotropic Material Wrapper that can convert any
// nonlinear isotropic material into an orthotropic one by means of tensor
// mapping
//

#include <OrthotropicMaterial.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Logging.h>
#include <Matrix.h>
#include <Vector.h>
#include <cassert>
#include <cstring>

OrthotropicMaterial::OrthotropicMaterial(
	int tag, 
	NDMaterial &theIsoMat,
	double Ex, double Ey, double Ez, 
	double Gxy, double Gyz, double Gzx,
	double vxy, double vyz, double vzx,
	double Asigmaxx, double Asigmayy, double Asigmazz, 
	double Asigmaxyxy, double Asigmayzyz, double Asigmaxzxz)
	: NDMaterial(tag, ND_TAG_OrthotropicMaterial)
{
	// copy the isotropic material
	theIsotropicMaterial = theIsoMat.getCopy("ThreeDimensional");
	assert(theIsotropicMaterial != 0);
	assert(Asigmaxx > 0.0 && Asigmayy > 0.0 && Asigmazz > 0.0);
	assert(Asigmaxyxy > 0.0 && Asigmayzyz > 0.0 && Asigmaxzxz > 0.0);

	// compute the initial orthotropic constitutive tensor
	static Matrix C0(6, 6);
	C0.Zero();
	double vyx = vxy * Ey / Ex;
	double vzy = vyz * Ez / Ey;
	double vxz = vzx * Ex / Ez;
	double d = (1.0 - vxy * vyx - vyz * vzy - vzx * vxz - 2.0*vxy*vyz*vzx) / (Ex*Ey*Ez);
	C0(0, 0) = (1.0 - vyz * vzy) / (Ey*Ez*d);
	C0(1, 1) = (1.0 - vzx * vxz) / (Ez*Ex*d);
	C0(2, 2) = (1.0 - vxy * vyx) / (Ex*Ey*d);
	C0(1, 0) = (vxy + vxz * vzy) / (Ez*Ex*d);
	C0(0, 1) = C0(1, 0);
	C0(2, 0) = (vxz + vxy * vyz) / (Ex*Ey*d);
	C0(0, 2) = C0(2, 0);
	C0(2, 1) = (vyz + vxz * vyx) / (Ex*Ey*d);
	C0(1, 2) = C0(2, 1);
	C0(3, 3) = Gxy;
	C0(4, 4) = Gyz;
	C0(5, 5) = Gzx;

	// compute the Asigma and its inverse

	static Matrix Asigma(6, 6);
	Asigma.Zero();
	Asigma(0, 0) = Asigmaxx;
	Asigma(1, 1) = Asigmayy;
	Asigma(2, 2) = Asigmazz;
	Asigma(3, 3) = Asigmaxyxy;
	Asigma(4, 4) = Asigmayzyz;
	Asigma(5, 5) = Asigmaxzxz;
	for (int i = 0; i < 6; ++i)
		Asigma_inv(i) = 1.0 / Asigma(i, i);

	// compute the initial isotropic constitutive tensor and its inverse
	static Matrix C0iso(6, 6);
	static Matrix C0iso_inv(6, 6);
	C0iso = theIsotropicMaterial->getInitialTangent();
	int res = C0iso.Invert(C0iso_inv);
	if (res < 0) {
		opserr << "nDMaterial Orthotropic Error: the isotropic material gave a singular initial tangent.\n";
		exit(-1);
	}

	// compute the strain tensor map inv(C0_iso) * Asigma * C0_ortho
	static Matrix Asigma_C0(6, 6);
	Asigma_C0.addMatrixProduct(0.0, Asigma, C0, 1.0);
	Aepsilon.addMatrixProduct(0.0, C0iso_inv, Asigma_C0, 1.0);
}

OrthotropicMaterial::OrthotropicMaterial()
	: NDMaterial(0, ND_TAG_OrthotropicMaterial)
{
}

OrthotropicMaterial::~OrthotropicMaterial()
{ 
	if (theIsotropicMaterial)
		delete theIsotropicMaterial;
}

double
OrthotropicMaterial::getRho()
{
	return theIsotropicMaterial->getRho();
}

int
OrthotropicMaterial::setTrialStrain(const Vector & strain)
{
	// strain in orthotropic space
	epsilon = strain;

	// move to isotropic space
	static Vector eps_iso(6);
	eps_iso.addMatrixVector(0.0, Aepsilon, epsilon, 1.0);

	// call isotropic material
	int res = theIsotropicMaterial->setTrialStrain(eps_iso);
	if (res != 0) {
		// opserr << "nDMaterial Orthotropic Error: the isotropic material failed in setTrialStrain.\n";
		return res;
	}
	return 0;
}

const Vector &
OrthotropicMaterial::getStrain()
{
	return epsilon;
}


const Vector &
OrthotropicMaterial::getStress()
{
	// stress in isotropic space
	const Vector& sigma_iso = theIsotropicMaterial->getStress();

	// move to orthotropic space
	static Vector sigma(6);
	for (int i = 0; i < 6; ++i)
		sigma(i) = Asigma_inv(i) * sigma_iso(i);
	return sigma;
}

const Matrix &
OrthotropicMaterial::getTangent()
{
	// tensor in isotropic space
	const Matrix &C_iso = theIsotropicMaterial->getTangent();

	// compute orthotripic tangent
	static Matrix C(6, 6);
	static Matrix temp(6, 6);
	static Matrix invAsigma(6, 6);
	invAsigma.Zero();
	for (int i = 0; i < 6; ++i)
		invAsigma(i, i) = Asigma_inv(i);
	temp.addMatrixProduct(0.0, C_iso, Aepsilon, 1.0);
	C.addMatrixProduct(0.0, invAsigma, temp, 1.0);
	return C;
}

const Matrix &
OrthotropicMaterial::getInitialTangent()
{
	// tensor in isotropic space
	const Matrix& C_iso = theIsotropicMaterial->getInitialTangent();

	// compute orthotripic tangent
	static Matrix C(6, 6);
	static Matrix temp(6, 6);
	static Matrix invAsigma(6, 6);
	invAsigma.Zero();
	for (int i = 0; i < 6; ++i)
		invAsigma(i, i) = Asigma_inv(i);
	temp.addMatrixProduct(0.0, C_iso, Aepsilon, 1.0);
	C.addMatrixProduct(0.0, invAsigma, temp, 1.0);
	return C;;
}


int
OrthotropicMaterial::commitState()
{
	return theIsotropicMaterial->commitState();
}

int
OrthotropicMaterial::revertToLastCommit()
{
	return theIsotropicMaterial->revertToLastCommit();
}

int
OrthotropicMaterial::revertToStart()
{
	return theIsotropicMaterial->revertToStart();
}

NDMaterial * 
OrthotropicMaterial::getCopy()
{
	OrthotropicMaterial *theCopy = new OrthotropicMaterial();
	theCopy->setTag(getTag());
	theCopy->theIsotropicMaterial = theIsotropicMaterial->getCopy("ThreeDimensional");
	theCopy->epsilon = epsilon;
	theCopy->Aepsilon = Aepsilon;
	theCopy->Asigma_inv = Asigma_inv;
	return theCopy;
}


NDMaterial* 
OrthotropicMaterial::getCopy(const char* code)
{
	if (std::strcmp(code, "ThreeDimensional") == 0)
		return getCopy();

	return NDMaterial::getCopy(code);
}


const char* 
OrthotropicMaterial::getType() const
{
	return "ThreeDimensional";
}


int
OrthotropicMaterial::getOrder() const
{
	return 6;
}


void
OrthotropicMaterial::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"material\": " << theIsotropicMaterial->getTag();
    s << "}";
	return;
  }
  else {
	s << "Orthotropic Material, tag: " << this->getTag() << "\n";
  }
}


int
OrthotropicMaterial::setParameter(const char** argv, int argc, Parameter& param)
{
	// forward to the adapted (isotropic) material
	return theIsotropicMaterial->setParameter(argv, argc, param);
}


Response* 
OrthotropicMaterial::setResponse(const char** argv, int argc, OPS_Stream& s)
{
	if (argc > 0) {
		if (std::strcmp(argv[0], "stress") == 0 || 
			std::strcmp(argv[0], "stresses") == 0 || 
			std::strcmp(argv[0], "strain") == 0 || 
			std::strcmp(argv[0], "strains") == 0 ||
			std::strcmp(argv[0], "Tangent") == 0 || 
			std::strcmp(argv[0], "tangent") == 0) {
			// stresses, strain and tangent should be those of this adapter (orthotropic)
			return NDMaterial::setResponse(argv, argc, s);
		}
		else {
			// any other response should be obtained from the adapted (isotropic) material
			return theIsotropicMaterial->setResponse(argv, argc, s);
		}
	}
	return NDMaterial::setResponse(argv, argc, s);
}
