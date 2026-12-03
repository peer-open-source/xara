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
#include <ElasticPlaneStress.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Logging.h>
#include <math.h>

Vector ElasticPlaneStress :: stress_vec(3) ;
Matrix ElasticPlaneStress :: tangent_matrix(3,3) ;


ElasticPlaneStress::
ElasticPlaneStress()
 : 
  NDMaterial(0, ND_TAG_ElasticPlaneStress), 
  strain_vec(3),
  E(0),
  nu(0),
  rho(0)
{
}


ElasticPlaneStress::
ElasticPlaneStress(int tag, 
                   double E_,
                   double nu_,
                   double rho_) : 
NDMaterial(tag, ND_TAG_ElasticPlaneStress), 
strain_vec(3),
E(E_),
nu(nu_),
rho(rho_)
{ 

}


ElasticPlaneStress::~ElasticPlaneStress() 
{

} 


NDMaterial*
ElasticPlaneStress::getCopy() 
{ 
  ElasticPlaneStress  *clone;
  clone = new ElasticPlaneStress();   //new instance of this class
  *clone = *this ;                 // asignment to make copy
  return clone ;
}


const char*
ElasticPlaneStress::getType() const
{
  return "PlaneStress" ;
}


int
ElasticPlaneStress :: getOrder( ) const 
{ 
  return 3 ; 
} 

double
ElasticPlaneStress::getRho( )
{
  return rho;
}


int
ElasticPlaneStress::setTrialStrain( const Vector &strain_from_element ) 
{
  strain_vec = strain_from_element;
  return 0 ;
}




const Vector&
ElasticPlaneStress::getStrain() 
{
  return strain_vec;
}


const Vector& 
ElasticPlaneStress::getStress() 
{
  //stress_vec = this->getTangent() * strain_vec;
  double den = 1 - nu*nu;
  double G = E / (2*(1+nu));

  stress_vec(0) = E/den*(strain_vec(0) + nu*strain_vec(1));
  stress_vec(1) = E/den*(strain_vec(1) + nu*strain_vec(0));
  stress_vec(2) = G*strain_vec(2);
  
  return stress_vec ;
}

const Matrix& 
ElasticPlaneStress::getTangent() 
{
  // matrix to tensor mapping
  //  Matrix      Tensor
  // -------     -------
  //   0           0 0
  //   1           1 1
  //   2           0 1  ( or 1 0 ) 
  // 
       
  double den = 1 - nu*nu;
  double G = E / (2.0*(1.0+nu));

  tangent_matrix(0,0) = E / den ;
  tangent_matrix(1,1) = E / den ;
  tangent_matrix(2,2) = G ;

  tangent_matrix(0,1) = nu * E / den ;
  tangent_matrix(1,0) = nu * E / den ;

  tangent_matrix(0,2) = 0. ;
  tangent_matrix(2,0) = 0. ;

  tangent_matrix(1,2) = 0. ;
  tangent_matrix(2,1) = 0. ;

  return tangent_matrix ;
} 


const Matrix&
ElasticPlaneStress::getInitialTangent( ) 
{
  // matrix to tensor mapping
  //  Matrix      Tensor
  // -------     -------
  //   0           0 0
  //   1           1 1
  //   2           0 1  ( or 1 0 ) 
  //
  return this->getTangent();
} 

int 
ElasticPlaneStress::commitState() 
{
  return 0;
}

int 
ElasticPlaneStress::revertToLastCommit() 
{
  return 0;
}


int 
ElasticPlaneStress::revertToStart()
{
  return 0;
}


void
ElasticPlaneStress::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": "   << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"E\": " << E << ", ";
    s << "\"nu\": " << nu << ", ";
    s << "\"density\": " << this->getRho();
    s << "}";
  }
  else {
    s << "\n" ;
    s << "ElasticPlaneStress : " ; 
    s << this->getType() << "\n" ;
    s << "Elastic Modulus =   " << E     << "\n" ;
    s << "Poisson's ratio =  " << nu     << "\n" ;
    s << "mass density =        " << this->getRho()     << "\n";
    s << "\n" ;
  }
}
