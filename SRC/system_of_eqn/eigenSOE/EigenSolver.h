//
// Written: Jun Peng
// Created: Sat Feb. 6, 1999
// Revision: A
//
// Description: This file contains the class definition of EigenSOE.
// EigenSOE is a subclass of Solver.
// This is an abstract base class and thus no objects of it's type
// can be instantiated. Instances of EigenSolver are used to solve
// a EigenSOE. (perform eigen analysis)
//
// This class is inheritanted from the base class of Solver
// which was created by fmk (Frank).

#pragma once
#include <MovableObject.h>

class EigenSOE;
class Vector;

class EigenSolver : public MovableObject
{
public:
  EigenSolver(int classTag);
  virtual ~EigenSolver();
  const char *getClassType() const override {return "EigenSolver";}

  virtual int solve(int numModes, bool generalized, bool findSmallest = true) =0;
  virtual int getEigenvector(int mode, Vector &theVector) =0;
  virtual const Vector &getEigenvector(int mode) = 0;
  virtual double getEigenvalue(int mode) = 0;     

  virtual int setSize() = 0;
    
private:
};
