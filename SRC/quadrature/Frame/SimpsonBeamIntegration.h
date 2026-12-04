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

/* Created: 7/19
** Written by: Mohammad Salehi (mohammad.salehi@tamu.edu)
*/

#ifndef SimpsonBeamIntegration_h
#define SimpsonBeamIntegration_h

#include "BeamIntegration.h"

class Matrix;
class ElementalLoad;
class Channel;
class FEM_ObjectBroker;

class SimpsonBeamIntegration : public BeamIntegration
{
 public:
	 SimpsonBeamIntegration();
	 virtual ~SimpsonBeamIntegration();

  void getSectionLocations(int nIP, double L, double *xi) const;
  void getSectionWeights(int nIP, double L, double *wt) const;

  BeamIntegration *getCopy();
  const char *getClassType() const override {return "Simpson";}



  void Print(OPS_Stream &s, int flag);  
};

#endif
