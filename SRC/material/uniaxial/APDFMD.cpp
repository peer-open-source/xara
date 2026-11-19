
#include "APDFMD.h"
#include <iostream>
#include <Vector.h>
#include <float.h>
#include <math.h>

#include <elementAPI.h>
void *
OPS_ADD_RUNTIME_VPV(OPS_APDFMD)
{
    static int numAPDFMD = 0;
    if (numAPDFMD == 0) {
        opslog << "APDFMD unaxial material - Written by BUCEA 2024; \n";
        numAPDFMD++;
    }

    UniaxialMaterial* theMaterial = 0;

    int    iData[1];
    double dData[7];
    double mData[2];
    int numData;

    numData = 1;
    if (OPS_GetIntInput(&numData, iData) != 0) {
        opserr << "WARNING invalid uniaxialMaterial APDFMD tag" << endln;
        return 0;
    }

    numData = 7;
    if (OPS_GetDoubleInput(&numData, dData) != 0) {
        opserr << "WARNING invalid uniaxialMaterial APDFMD\n";
        return 0;
    }

    theMaterial = new APDFMD(iData[0], dData[0], dData[1], dData[2], dData[3], dData[4], dData[5], dData[6]);
 
    if (theMaterial == 0) {
    opserr << "WARNING could not create uniaxialMaterial of type APDFMD\n";
    return 0;
  }
  return theMaterial;
}


APDFMD::APDFMD(int tag,double _Fy1, double _E1,double _ad2,double _Fy2, double _E2, double _rezaA2, double _rezaN2):
  UniaxialMaterial(tag, MAT_TAG_APDFMD),
  Fy1(_Fy1), E1(_E1), ad2(_ad2),Fy2(_Fy2), E2(_E2),rezaAA2(_rezaA2), rezaNN2(_rezaN2)
{
  konP = 0;
  kon = 0;
  epsP = 0.0;
  sigP = 0.0;
  sig = 0.0;
  eps = 0.0;

  epsmaxP1 = Fy1/E1;
  epsminP1 = -epsmaxP1;
  epsmaxP2 = Fy2 / E2+ ad2;
  epsminP2= -epsmaxP2;

  epsplP = 0.0;
  epssAP = 0.0;
  sigsAP = 0.0;
  epssrP = 0.0;
  sigsrP = 0.0;
  CrotMax= 0.0 ;

} 


APDFMD::APDFMD():
  UniaxialMaterial(0, MAT_TAG_APDFMD)
{
  konP = 0;
}

APDFMD::~APDFMD()
{
  // Does nothing
}

UniaxialMaterial*
APDFMD::getCopy()
{
  APDFMD *theCopy = new APDFMD(this->getTag(), Fy1, E1,ad2, Fy2, E2,rezaAA2, rezaNN2);
  return theCopy;
}

double
APDFMD::getInitialTangent()
{
  return E1;
}

int
APDFMD::setTrialStrain(double strain, double strainRate)
{
    double epsy1 = Fy1 / E1;
    eps = strain;
    double deps = eps - epsP;
   
    TrotMax = CrotMax;
    if (strain >= CrotMax) {
        TrotMax = strain;
    }
    if ( TrotMax <= ad2) {
        epsmax1 = epsmaxP1;
        epsmin1 = epsminP1;
        epspl = epsplP;
        epssA = epssAP;
        sigsA = sigsAP;
      
        sigr = sigsrP;
        kon = konP;
     
        if (kon == 0 || kon == 3) {
            if (fabs(deps) < 10.0 * DBL_EPSILON) {
                sig = 0;
                kon = 3;
                return 0;
            }
            else {
                epsmax1 = epsy1;
                epsmin1 = -epsy1;
                if (deps < 0.0) {
                    kon = 2;
                    epssA = epsmin1;
                    sigsA = Fy1;
                    epspl = epsmin1;
                }
                else {
                    kon = 1;
                    epssA = epsmax1;
                    sigsA = Fy1;
                    epspl = epsmax1;
                }
            }

        }
        if (kon == 2 && deps > 0.0) {
            kon = 20;
        }
        else if (kon == 1 && deps < 0.0) {
            kon = 10;
            epsr = epsP;
            sigr = sigP;
        }
        else if (kon == 10 && deps > 0.0) {
            kon = 20;
        }
        else if (kon == 20 && eps >= CrotMax) {
            kon = 1;
        }
        if (kon == 2 || kon == 1) {
            if (-epsy1 < eps && eps < epsy1) {
                sig = E1 * eps;
            }
            else if (eps >= epsy1) {
                sig = Fy1;
            }
            else if (eps <= -epsy1) {
                sig = -Fy1;
            }
        }
        else if (kon == 10) {
          
            sig = sigP + E1 * (eps - epsP);
            if (sig <= -Fy1) {
                sig = -Fy1;
            }
        }
        else if (kon == 20) {
            
            sig = sigP + E1 * (eps - epsP);
            if (sig >= Fy1) {
                sig = Fy1;
            }
        }
    }

    else if (TrotMax > ad2) {
        double epsy2 = Fy2/ E2 + ad2;
        epsmax2 = epsmaxP2;
        epsmin2 = epsminP2;
        epssC = epssCP;
        sigsC = sigsCP;
        epsr = epssrP;
        sigr = sigsrP;
        kon = konP;
       
        if (kon == 0 || kon == 3) {
            if (fabs(deps) < 10.0 * DBL_EPSILON) {
                sig = 0;
                kon = 3;
                return 0;
            }
            else {
                epsmax2 = epsy2;
                epsmin2 = -epsy2;
                if (deps < 0.0) {
                    kon = 2;
                    epssC = epsmin2;
                    sigsC = Fy2 +Fy1;
                    epspl = epsmin2;
                }
                else {
                    kon = 1;
                    epssC = epsmax2;
                    sigsC = Fy2 +Fy1;
                    epspl = epsmax2;
                }
            }
         
        }

        if (epsr == 0) {
            stap = ad2;
            stan = -ad2;
        }

        double momz = sigr - Fy1;
        double rotch = fabs(momz) / E2 * (1 + rezaAA2 * pow(fabs(momz) /(Fy2 * 2), rezaNN2)) - TrotMax;
        double rotc = -fabs(momz) / E2 * (1 + rezaAA2 * pow(fabs(momz) / (Fy2 * 2), rezaNN2)) + TrotMax;
        stan = -ad2 + (rotc - ad2);
        stap = rotc - (stan - rotch);

 

       if (stap > ad2) {
            stap = ad2;
        }
        if (stan < -ad2) {
            stan = -ad2;
        }

        if (kon == 2 && deps > 0.0) {
            kon = 20;
        }
        else if (kon == 1 && deps < 0.0) {
            kon = 10;
        }
        else if (kon == 10 && eps < stan) {
            kon = 2;
        }
        else if (kon == 20 && eps > stap) {
            kon = 1;
        }
        if (kon == 1) {
            if (eps < stap) {
                sig = Fy1;
            }
            else {
                if (stap < 0) {
                    double stress1 = Fy1;
                    double stress2 = findstress1(eps, E2, Fy2,stap, rezaAA2, rezaNN2);
                    sig = stress1 + stress2;
              
                }
                else if (stap > 0) {
                    double stress1 = Fy1;
                    double stress2 = findstress1(eps, E2, Fy2, stap, rezaAA2, rezaNN2);
                    sig = stress1 + stress2;
              
                }
              
            }
        
        }
        else if (kon == 2) {
            if (eps > stan) {
                double stress1 = -Fy1;
                sig = stress1;
            }
            else {

                if (stan < 0) {
                    double stress1 = -Fy1;
                    double stress3 = findstress1(eps, E2, Fy2, stan, rezaAA2, rezaNN2);
                    sig= stress1 + stress3;
                }
                else if (stan > 0) {

                    double stress1 = -Fy1;
                    double stress3 = findstress1(eps, E2, Fy2, stan, rezaAA2, rezaNN2);
                    sig = stress1 +stress3;
                   
                }
            }
        
        }
        else if (kon == 20) {

            double rotch = fabs(momz) / E2 * (1 + rezaAA2 * pow(fabs(momz) / (Fy2 * 2), rezaNN2)) - TrotMax;
            if (eps < rotch)
            {
                double stress1p = -Fy1 + E1 * (eps + epsr);
                if (stress1p > Fy1) {
                    stress1p = Fy1;
                }
                double stress2p = findstressp(eps, momz, E2, Fy2, rezaAA2, rezaNN2);
                sig = stress1p + stress2p;
            
            }
            else
            {
                double stress1p = -Fy1 + E1 * (eps + epsr);
                if (stress1p > Fy1) {
                    stress1p = Fy1;
                }
                sig = stress1p;
               
            }

        }
        else if (kon == 10) {
            double rotc = -fabs(momz) / E2 * (1 + rezaAA2 * pow(fabs(momz) / (Fy2 * 2), rezaNN2)) + TrotMax;
            if (eps > rotc)
            {
                double stress1n = Fy1+ E1 * (eps - epsr);
               if (stress1n < -Fy1) {
                    stress1n = -Fy1;
                }
                double stress2n = findstressn(eps, momz, E2, Fy2, rezaAA2, rezaNN2);
                sig = stress1n + stress2n;
          
            }
            else
            {
          
                double stress1n = sigP + E1 * (eps - epsP);
                sig = stress1n;
                if (sig < -Fy1) {
                    sig = -Fy1;
                }
               
            }

        }

    }

    if (strain == TrotMax) {
        epsr = eps;
        sigr = sig;
    }

    return 0;
}

double APDFMD::findstress1(double targetStrain, double K, double mq, double yi, double rezaAA, double rezaNN)
{
    double low = -1000.0;
    double high = 1000.0;
    double tolerance = 1e-8;
    while (high - low > tolerance) {
        double mid = (low + high) / 2;
        double currentStrain = (mid / K) * (1 + rezaAA * pow(fabs(mid / mq), rezaNN-1)) + yi;

        if (currentStrain < targetStrain) {
            low = mid;
        }
        else {
            high = mid;
        }
    }
    return (low + high) / 2;
}
double APDFMD::findstressp(double targetStrain, double mz, double K, double  mq, double rezaAA, double rezaNN)
{
    double low = -1000.0;
    double high = 1000.0;
    double tolerance = 1e-8;
    while (high - low > tolerance) {
        double mid = (low + high) / 2;
        double currentStrain = (mid + mz) / K * (1 + rezaAA * pow(fabs(mid + mz) / mq / 2, rezaNN-1)) - TrotMax;
        if (currentStrain < targetStrain) {
            low = mid;
        }
        else {
            high = mid;
        }
    }
    return (low + high) / 2;
}

double 
APDFMD::findstressn(double targetStrain, double mz, double K, double  mq, double rezaAA, double rezaNN)
{
    double low = -1000.0;
    double high = 1000.0;
    double tolerance = 1e-6;
    while (high - low > tolerance) {
        double mid = (low + high) / 2;
        double currentStrain = ((mid - mz) / K) * (1 + rezaAA * pow(fabs(mid - mz) / mq / 2, rezaNN-1)) + TrotMax;

        if (currentStrain < targetStrain) {
            low = mid;
        }
        else {
            high = mid;
        }
    }
    return (low + high) / 2;
}

double
APDFMD::getStrain()
{
  return eps;
}

double
APDFMD::getStress()
{
  return sig;
}

double
APDFMD::getTangent()
{
    return E1;
}

int
APDFMD::commitState()
{
  epsminP2 = epsmin2;
  epsmaxP2 = epsmax2;
  epsminP2 = epsmin2;
  epsmaxP2 = epsmax2;
  epsplP = epspl;
  epssAP = epssA;
  sigsAP = sigsA;
  epssCP = epssC;
  sigsCP = sigsC;
  epssrP = epsr;
  sigsrP = sigr;
  konP = kon;
  CrotMax = TrotMax;
  
  sigP = sig;
  epsP = eps;

  return 0;
}

int
APDFMD::revertToLastCommit()
{
  epsmin2 = epsminP2;
  epsmax2 = epsmaxP2;
  epsmin2 = epsminP2;
  epsmax2 = epsmaxP2;
  epspl = epsplP;
  epssA = epssAP;
  sigsA = sigsAP;
  epssC = epssCP;
  sigsC = sigsCP;
  epsr = epssrP;
  sigr = sigsrP;
  kon = konP;
  TrotMax = CrotMax;

  sig = sigP;
  eps = epsP;

  return 0;
}

int
APDFMD::revertToStart()
{
  epsP = 0.0;
  sigP = 0.0;
  sig = 0.0;
  eps = 0.0;

  konP = 0;
  epsmaxP1 = Fy1/E1;
  epsminP1 = -epsmaxP1;
  epsmaxP2 = Fy2 / E2 + ad2;
  epsminP2 = -epsmaxP2;
  CrotMax = 0.0;
  epsplP = 0.0;
  epssAP = 0.0;
  sigsAP = 0.0;
  epssrP = 0.0;
  sigsrP = 0.0;

  return 0;
}


void
APDFMD::Print(OPS_Stream &s, int flag)
{
	if (flag == OPS_PRINT_PRINTMODEL_JSON) {
		s << OPS_PRINT_JSON_MATE_INDENT << "{";
		s << "\"name\": " << this->getTag() << ", ";
		s << "\"type\": \"" << this->getClassType() << "\" ";
		s << "}";
		return;
	}
  s << "APDFMD:(strain, stress, tangent) " << eps << " " << sig  << "\n";
}
