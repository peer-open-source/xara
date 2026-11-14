//===----------------------------------------------------------------------===//
//
//        OpenSees - Open System for Earthquake Engineering Simulation
//
//===----------------------------------------------------------------------===//
//
//  Rohit Kaul       (rkaul@stanford.edu)
//  Greg Deierlein   (ggd@stanford.edu)
//
#pragma once
#include <CyclicModel.h>

class LinearCyclic : public CyclicModel
{
public:
	LinearCyclic(int tag);
	~LinearCyclic();
	 void Print (OPS_Stream &, int = 0);
	 CyclicModel *getCopy();

protected:
	double getTaskFactor();
};
