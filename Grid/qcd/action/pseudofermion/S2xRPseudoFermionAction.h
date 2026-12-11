/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/action/pseudofermion/S2xRPseudoFermionAction.h

    Copyright (C) 2026

Author: Peter Boyle <paboyle@ph.ed.ac.uk>

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License along
    with this program; if not, write to the Free Software Foundation, Inc.,
    51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.

    See the full license in the file "LICENSE" in the top level distribution directory
*************************************************************************************/
/*  END LEGAL */
#pragma once

#include <Grid/qcd/utils/IcosahedralFiveD.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Pseudofermion actions for the fermion operators on S2 x R, unpreconditioned.
//
// Operator is any class (WilsonS2xRFermion, CayleyS2xRFermion) with
//
//   types   : GaugeField, FermionField
//   members : VertexGrid                    the grid of the gauge field
//   methods : FermionGrid()                 the grid of the fermion; VertexGrid with or without a leading Ls
//             ImportGauge(U)
//             M(in,out), Mdag(in,out), MdagM(in,out)
//             DhopDeriv(X,Y,dMdU)           delta Re < Y , M X > = - eps Re tr( P dMdU ) under U -> exp(eps P) U
//             Description()                 parameters, for the log
//
// The operators are borrowed; their gauge links are re-imported from the field passed to each call.
////////////////////////////////////////////////////////////////////////////////////////

// Mdag M as a Hermitian linear operator for the iterative solvers
template<class Operator>
class S2xRMdagMOperator : public LinearOperatorBase<typename Operator::FermionField> {
public:
  typedef typename Operator::FermionField Field;
  Operator *Mat;
  S2xRMdagMOperator(Operator *Mat_) : Mat(Mat_)
  {
  }
  void Op(const Field &in, Field &out)
  {
    Mat->MdagM(in,out);
  }
  void AdjOp(const Field &in, Field &out)
  {
    Mat->MdagM(in,out);
  }
  void HermOp(const Field &in, Field &out)
  {
    Mat->MdagM(in,out);
  }
  void HermOpAndNorm(const Field &in, Field &out,RealD &n1,RealD &n2)
  {
    Mat->MdagM(in,out);
    ComplexD dot = innerProduct(in,out);
    n1 = real(dot);
    n2 = norm2(out);
  }
  void OpDiag(const Field &in, Field &out)
  {
    GRID_ASSERT(0);
  }
  void OpDir(const Field &in, Field &out,int dir,int disp)
  {
    GRID_ASSERT(0);
  }
  void OpDirAll(const Field &in, std::vector<Field> &out)
  {
    GRID_ASSERT(0);
  }
};

// eta with P(eta) ~ exp( - eta^dag eta ), drawn from the generator of the HMC, which lives on the
// four dimensional grid: a fermion with a fifth dimension is filled one s slice at a time.
template<class FermionField>
void S2xRGaussianPseudoFermion(GridParallelRNG &pRNG,GridBase *VertexGrid,FermionField &eta)
{
  if ( eta.Grid()==VertexGrid ) {
    gaussian(pRNG,eta);
  } else {
    int Ls = IcosahedralFiveDimLs(VertexGrid,eta.Grid());
    FermionField eta4(VertexGrid);
    for(int s=0;s<Ls;s++){
      gaussian(pRNG,eta4);
      IcosahedralInsertSlice(eta4,eta,s);
    }
  }
  eta = eta*std::sqrt(0.5);
}

////////////////////////////////////////////////////////////////////////////////////////
// Two flavour pseudofermion action  S = phi^dag ( Mdag M )^-1 phi
//
// The physical action for the Wilson operator. For a domain wall operator it is a code test only
// (forces, energy conservation): the physical weight needs the Pauli-Villars determinant, the ratio action below.
////////////////////////////////////////////////////////////////////////////////////////
template<class Operator>
class TwoFlavourS2xRPseudoFermionAction : public Action<typename Operator::GaugeField> {
public:
  typedef typename Operator::GaugeField   GaugeField;
  typedef typename Operator::FermionField FermionField;

  Operator *Op;
  RealD ActionTolerance;
  RealD ForceTolerance;
  Integer MaxIterations;
  FermionField Phi;

  TwoFlavourS2xRPseudoFermionAction(Operator *Op_,
				    RealD ActionTolerance_,
				    RealD ForceTolerance_,
				    Integer MaxIterations_)
    : Op(Op_),
      ActionTolerance(ActionTolerance_),
      ForceTolerance(ForceTolerance_),
      MaxIterations(MaxIterations_),
      Phi(Op_->FermionGrid())
  {
  }
  virtual std::string action_name()
  {
    return "TwoFlavourS2xRPseudoFermionAction";
  }
  virtual std::string LogParameters()
  {
    std::stringstream sstream;
    sstream << GridLogMessage << "["<<action_name()<<"] " << Op->Description() << std::endl;
    return sstream.str();
  }
  // phi = Mdag eta
  virtual void refresh(const GaugeField &U, GridSerialRNG &sRNG, GridParallelRNG &pRNG)
  {
    Op->ImportGauge(U);
    FermionField eta(Op->FermionGrid());
    S2xRGaussianPseudoFermion(pRNG,Op->VertexGrid,eta);
    Op->Mdag(eta,Phi);
  }
  // X = ( Mdag M )^-1 phi
  void Solve(const GaugeField &U,RealD tolerance,FermionField &X)
  {
    Op->ImportGauge(U);
    S2xRMdagMOperator<Operator> MdagM(Op);
    ConjugateGradient<FermionField> CG(tolerance,MaxIterations);
    X = Zero();
    CG(MdagM,Phi,X);
  }
  virtual RealD S(const GaugeField &U)
  {
    FermionField X(Op->FermionGrid());
    Solve(U,ActionTolerance,X);
    return real(innerProduct(Phi,X));
  }
  // With X = ( Mdag M )^-1 phi and Y = M X: delta S = - 2 Re < Y , delta M X >.
  // In the convention delta S = - 2 eps Re tr( P dSdU ) of the gauge actions this is dSdU = - dMdU.
  virtual void deriv(const GaugeField &U, GaugeField &dSdU)
  {
    FermionField X(Op->FermionGrid());
    FermionField Y(Op->FermionGrid());
    Solve(U,ForceTolerance,X);
    Op->M(X,Y);
    Op->DhopDeriv(X,Y,dSdU);
    dSdU = dSdU*(-1.0);
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Two flavour ratio pseudofermion action  S = phi^dag V ( Mdag M )^-1 Vdag phi
//
// det( Mdag M ) / det( Vdag V ): M is the denominator operator and V the numerator; for domain
// wall fermions V is the Pauli-Villars operator, M at wall mass one.
// The two operators may share one Wilson operator; each imports the gauge field for itself.
////////////////////////////////////////////////////////////////////////////////////////
template<class Operator>
class TwoFlavourRatioS2xRPseudoFermionAction : public Action<typename Operator::GaugeField> {
public:
  typedef typename Operator::GaugeField   GaugeField;
  typedef typename Operator::FermionField FermionField;

  Operator *NumOp; // V
  Operator *DenOp; // M
  RealD ActionTolerance;
  RealD ForceTolerance;
  Integer MaxIterations;
  FermionField Phi;

  TwoFlavourRatioS2xRPseudoFermionAction(Operator *NumOp_,
					 Operator *DenOp_,
					 RealD ActionTolerance_,
					 RealD ForceTolerance_,
					 Integer MaxIterations_)
    : NumOp(NumOp_),
      DenOp(DenOp_),
      ActionTolerance(ActionTolerance_),
      ForceTolerance(ForceTolerance_),
      MaxIterations(MaxIterations_),
      Phi(DenOp_->FermionGrid())
  {
    GRID_ASSERT(NumOp->FermionGrid()==DenOp->FermionGrid());
  }
  virtual std::string action_name()
  {
    return "TwoFlavourRatioS2xRPseudoFermionAction";
  }
  virtual std::string LogParameters()
  {
    std::stringstream sstream;
    sstream << GridLogMessage << "["<<action_name()<<"] numerator   " << NumOp->Description() << std::endl;
    sstream << GridLogMessage << "["<<action_name()<<"] denominator " << DenOp->Description() << std::endl;
    return sstream.str();
  }
  // S = | M^-dag Vdag phi |^2, so phi = V^-dag Mdag eta = V ( Vdag V )^-1 Mdag eta
  virtual void refresh(const GaugeField &U, GridSerialRNG &sRNG, GridParallelRNG &pRNG)
  {
    FermionField eta(DenOp->FermionGrid());
    FermionField tmp(DenOp->FermionGrid());
    FermionField sol(DenOp->FermionGrid());
    S2xRGaussianPseudoFermion(pRNG,DenOp->VertexGrid,eta);
    DenOp->ImportGauge(U);
    DenOp->Mdag(eta,tmp);
    NumOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> VdagV(NumOp);
    ConjugateGradient<FermionField> CG(ActionTolerance,MaxIterations);
    sol = Zero();
    CG(VdagV,tmp,sol);
    NumOp->M(sol,Phi);
  }
  // X = ( Mdag M )^-1 Vdag phi
  void Solve(const GaugeField &U,RealD tolerance,FermionField &X)
  {
    FermionField rhs(DenOp->FermionGrid());
    NumOp->ImportGauge(U);
    NumOp->Mdag(Phi,rhs);
    DenOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> MdagM(DenOp);
    ConjugateGradient<FermionField> CG(tolerance,MaxIterations);
    X = Zero();
    CG(MdagM,rhs,X);
  }
  virtual RealD S(const GaugeField &U)
  {
    FermionField X(DenOp->FermionGrid());
    FermionField rhs(DenOp->FermionGrid());
    Solve(U,ActionTolerance,X);
    NumOp->Mdag(Phi,rhs);
    return real(innerProduct(rhs,X));
  }
  // With X = ( Mdag M )^-1 Vdag phi:
  //   delta S = 2 Re < phi , delta V X > - 2 Re < M X , delta M X >
  // and in the convention delta S = - 2 eps Re tr( P dSdU ):  dSdU = dVdU( X , phi ) - dMdU( X , M X ).
  virtual void deriv(const GaugeField &U, GaugeField &dSdU)
  {
    FermionField X(DenOp->FermionGrid());
    FermionField Y(DenOp->FermionGrid());
    GaugeField dV(U.Grid());
    Solve(U,ForceTolerance,X);
    DenOp->M(X,Y);
    DenOp->DhopDeriv(X,Y,dSdU);
    NumOp->DhopDeriv(X,Phi,dV);
    dSdU = dV - dSdU;
  }
};

NAMESPACE_END(Grid);
