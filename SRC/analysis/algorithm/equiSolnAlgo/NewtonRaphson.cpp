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
//
// Description: This file contains the class definition for
// NewtonRaphson. NewtonRaphson is a class which uses the
// Newton-Raphson solution algorithm to solve the equations.
//
// What: "@(#)NewtonRaphson.C, revA"
//
// Written: fmk
// Created: Sun Sept 15 15:06:47: 1996
//
#include <NewtonRaphson.h>
#include <IncrementalIntegrator.h>
#include <LinearSOE.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ConvergenceTest.h>
#include <ID.h>
#include <utility/XaraTimer.h>


NewtonRaphson::NewtonRaphson(IncrementalIntegrator::TangentFlagType prediction_tangent,
                             IncrementalIntegrator::TangentFlagType correction_tangent,
                            double iFact,
                            double cFact)
:EquiSolnAlgo(EquiALGORITHM_TAGS_NewtonRaphson),
 prediction_tangent(prediction_tangent),
 correction_tangent(correction_tangent),
 iFactor(iFact), cFactor(cFact)
{

}


NewtonRaphson::~NewtonRaphson()
{
  if (getenv("XARA_PROFILE"))
    timer.print(std::cerr);
}


int
NewtonRaphson::solveCurrentStep()
{
  // set up some pointers and check they are valid
  // NOTE this could be taken away if we set Ptrs as protecetd in superclass
  IncrementalIntegrator *theIntegrator = this->getIncrementalIntegratorPtr();
  LinearSOE  *theSOE = this->getLinearSOEptr();

  if  ((theIntegrator== nullptr)
    || (theSOE       == nullptr)
    || (theTest      == nullptr)) {
    return SolutionAlgorithm::BadAlgorithm;
  }
  G.resize(theSOE->getNumEqn());
  dX.resize(theSOE->getNumEqn());

  //
  // 1 Form unbalance
  //
  timer.start<Steps::Residual>();
  G.Zero();
  int status = theIntegrator->formUnbalance(G);
  timer.stop<Steps::Residual>();
  if (status < 0)
    return SolutionAlgorithm::BadFormResidual;


  // Start test; this should be done after the initial residual is formed
  // Its prbably good to pass theTest as an argument to solveCurrentStep.
  theSOE->setB(G);
  if (theTest->start(*theSOE) < 0)
    return SolutionAlgorithm::BadTestStart;


  int result = ConvergenceTest::Continue;

  numIterations = 0;

  //
  // 2 Corrections
  //
  do {
    //
    // 2.1 Form tangent
    //
    timer.start<Steps::Tangent>();
    if (numIterations == 0) {
      SOLUTION_ALGORITHM_tangentFlag = prediction_tangent;
      status = theIntegrator->formTangent(prediction_tangent);
    }
    else {
      SOLUTION_ALGORITHM_tangentFlag = correction_tangent;
      status = theIntegrator->formTangent(correction_tangent, iFactor, cFactor);
    }
    timer.stop<Steps::Tangent>();
    if (status < 0)
      return SolutionAlgorithm::BadFormTangent;

    //
    // 2.2 Solve for dx
    //
    timer.start<Steps::Solve>();
    status = theSOE->solve(G, dX);
    timer.stop<Steps::Solve>();
    if (status < 0)
      return SolutionAlgorithm::BadLinearSolve;

    timer.start<Steps::Update>();
    status = theIntegrator->update(dX);
    timer.stop<Steps::Update>();
    if (status < 0)
      return SolutionAlgorithm::BadStepUpdate;

    //
    // 2.3 Form updated residual
    //
    timer.start<Steps::Residual>();
    G.Zero();
    status = theIntegrator->formUnbalance(G);
    timer.stop<Steps::Residual>();
    if (status < 0)
      return SolutionAlgorithm::BadFormResidual;
    // opserr << "R[" << numIterations << "] = " << theSOE->getB();

    //
    // 2.4 Test on updated residual
    //
    result = theTest->test(G, dX);
    numIterations++;
    this->record(numIterations);

  } while (result == ConvergenceTest::Continue);

  if (result == ConvergenceTest::Failure)
    return SolutionAlgorithm::TestFailed;

  // if postive result, we are returning what the convergence test
  // returned which should be the number of iterations
  return result;
}


void
NewtonRaphson::Print(OPS_Stream &s, int flag) const
{
  if (flag == 0) {
    s << "NewtonRaphson" << "\n";
  }
}


int
NewtonRaphson::getNumIterations() const
{
  return numIterations;
}
