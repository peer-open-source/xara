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

#pragma once

#include <UniaxialMaterial.h>

class SteelGPF : public UniaxialMaterial
{
  public:
    enum class Hardening {Filippou83, PowerRange};
    SteelGPF(int tag,
            double fy, double E0, double b,
            double R0, double cR1, double cR2,
            double a1, double a2, double a3, double a4,
            Hardening HM,
            double sigInit,
            double density
    );

    SteelGPF();
    virtual ~SteelGPF();
    

    const char *getClassType() const {return "SteelGPF";}

    double getInitialTangent();
    UniaxialMaterial *getCopy();
    double getRho() override { return density; }

    int setTrialStrain(double strain, double strainRate = 0.0); 
    double getStrain();      
    double getStress();
    double getTangent();
    
    int commitState() final;
    int revertToLastCommit() final;    
    int revertToStart() final;
    
    void Print(OPS_Stream &, int flag) final;

    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int parameterID, Information &info);
    
    //by SAJalali
    virtual double getEnergy() { return EnergyP; };

 private:
    enum {POSITIVE = 1, NEGATIVE = 2, UNLOADED = 3};

	// matpar : STEEL FIXED PROPERTIES
    double Fy;  //  = matpar(1)  : yield stress
    double E0;  //  = matpar(2)  : initial stiffness
    double b;   //  = matpar(3)  : hardening ratio (Esh/E0)
    double R0;  //  = matpar(4)  : exp transition elastic-plastic
    double cR1; //  = matpar(5)  : coefficient for changing R0 to R
    double cR2; //  = matpar(6)  : coefficient for changing R0 to R
    double a1;  //  = matpar(7)  : coefficient for isotropic hardening in compression
    double a2;  //  = matpar(8)  : coefficient for isotropic hardening in compression
    double a3;  //  = matpar(9)  : coefficient for isotropic hardening in tension
    double a4;  //  = matpar(10) : coefficient for isotropic hardening in tension
    Hardening HM; //             : hardening model
    double sigini; // initial 
    double density; // mass per unit volume

    // hstvP : STEEL HISTORY VARIABLES
    double epsminP; //  = hstvP(1) : max eps in compression
    double epsmaxP; //  = hstvP(2) : max eps in tension
    double epsplP;  //  = hstvP(3) : plastic excursion
    double epss0P;  //  = hstvP(4) : eps at asymptotes intersection
    double sigs0P;  //  = hstvP(5) : sig at asymptotes intersection
    double epssrP;  //  = hstvP(6) : eps at last inversion point
    double sigsrP;  //  = hstvP(7) : sig at last inversion point
    int    konP;    //  = hstvP(8) : index for loading/unloading
    // hstv : STEEL HISTORY VARIABLES   
    double epsP;  //  = strain at previous converged step
    double sigP;  //  = stress at previous converged step
    double eP;    //   stiffness modulus at last converged step;

    double EnergyP; //by SAJalali

    double epsmin;
    double epsmax;
    double epspl;
    double epss0;
    double sigs0;
    double epsr;
    double sigr;

    int    kon;    
    double sig;
    double e;     
    double eps;   //  = strain at current step

    //
    // Functions
    //
    double macaulay(double x) const {
      if (x < 0)
        return 0;
      else
        return x;
    }

    double hardening(double epsmax, double epsmin, double a3, double a4) {
      double epsy = Fy / E0;

      double d1 = (epsmax - epsmin) / (2.0*(a4 * epsy));
      double shft = 1.0 + a3 * std::pow(d1, 0.8);
      return Fy*shft;
    }

    void asymptote(double shft, double n, 
                   double epsr, double sigr,
                   double& epss0, double& sigs0) {
      double Hk = b*E0/(1.0 - b);
      double eps_pr = epsr - sigr/E0;
      double delta = n * (Hk * eps_pr + n*shft - sigr);
      epss0 = epsr + n*delta / E0;
      sigs0 = sigr + n*delta;
    }
};
