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

// $Revision: 1.2 $
// $Date: 2003-06-10 00:36:09 $
// $Source: /usr/local/cvs/OpenSees/SRC/element/forceBeamColumn/LobattoBeamIntegration.h,v $
#pragma once
#include "BeamIntegration.h"

class Matrix;
class ElementalLoad;
class Channel;
class FEM_ObjectBroker;

class LobattoBeamIntegration : public BeamIntegration
{
 public:
  LobattoBeamIntegration();
  virtual ~LobattoBeamIntegration();

  void getSectionLocations(int nIP, double L, double *xi) const;
  void getSectionWeights(int nIP, double L, double *wt) const;

  BeamIntegration *getCopy();
  const char *getClassType() const override {return "Lobatto";}

  // These two methods do nothing
  int sendSelf(int cTag, Channel &) {return 0;}
  int recvSelf(int cTag, Channel &, FEM_ObjectBroker &) {return 0;}

  void Print(OPS_Stream &s, int flag = 0);  
};
