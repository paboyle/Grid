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

////////////////////////////////////////////////////////////////////////////////////////
// One flavour rational ratio pseudofermion action (RHMC)
//
//   S = phi^dag ( Vdag V )^{1/4} ( Mdag M )^{-1/2} ( Vdag V )^{1/4} phi
//
// det( Mdag M )^{1/2} / det( Vdag V )^{1/2}: one flavour of the operator M over the numerator V; for
// domain wall fermions V is the Pauli-Villars operator. The same construction as Grid's
// OneFlavourRatioRationalPseudoFermionAction, without red-black preconditioning.
//
// The powers are rational approximations on [ lo , hi ], which must contain the spectra of both
// Mdag M and Vdag V, in partial fraction form applied with the multishift conjugate gradient:
//
//   x^{+1/4} ~ a_0 + sum_k a_k / ( x + b_k )      x^{-1/2} ~ c_0 + sum_k c_k / ( x + d_k )
//
// Every BoundsCheckFreq-th evaluation of S checks the upper bound and the inverse square root
// on Mdag M; zero disables the check.
////////////////////////////////////////////////////////////////////////////////////////
template<class Operator>
class OneFlavourRationalRatioS2xRPseudoFermionAction : public Action<typename Operator::GaugeField> {
public:
  typedef typename Operator::GaugeField   GaugeField;
  typedef typename Operator::FermionField FermionField;
  typedef OneFlavourRationalParams Params;

  Operator *NumOp; // V
  Operator *DenOp; // M
  Params param;
  FermionField Phi;
  int ActionCalls;

  MultiShiftFunction PowerQuarter;
  MultiShiftFunction PowerNegQuarter;
  MultiShiftFunction PowerNegHalf;
  MultiShiftFunction MDPowerQuarter;
  MultiShiftFunction MDPowerNegHalf;

  OneFlavourRationalRatioS2xRPseudoFermionAction(Operator *NumOp_,
						 Operator *DenOp_,
						 const Params &param_)
    : NumOp(NumOp_),
      DenOp(DenOp_),
      param(param_),
      Phi(DenOp_->FermionGrid()),
      ActionCalls(0)
  {
    GRID_ASSERT(NumOp->FermionGrid()==DenOp->FermionGrid());
    AlgRemez remez(param.lo,param.hi,param.precision);

    std::cout << GridLogMessage << "Generating degree "<<param.degree<<" for x^(1/2)"<<std::endl;
    remez.generateApprox(param.degree,1,2);
    PowerNegHalf.Init(remez,param.tolerance,true);
    MDPowerNegHalf.Init(remez,param.mdtolerance,true);

    std::cout << GridLogMessage << "Generating degree "<<param.degree<<" for x^(1/4)"<<std::endl;
    remez.generateApprox(param.degree,1,4);
    PowerQuarter.Init(remez,param.tolerance,false);
    MDPowerQuarter.Init(remez,param.mdtolerance,false);
    PowerNegQuarter.Init(remez,param.tolerance,true);
  }
  virtual std::string action_name()
  {
    return "OneFlavourRationalRatioS2xRPseudoFermionAction";
  }
  virtual std::string LogParameters()
  {
    std::stringstream sstream;
    sstream << GridLogMessage << "["<<action_name()<<"] numerator   " << NumOp->Description() << std::endl;
    sstream << GridLogMessage << "["<<action_name()<<"] denominator " << DenOp->Description() << std::endl;
    sstream << GridLogMessage << "["<<action_name()<<"] " << param << std::endl;
    return sstream.str();
  }
  // S = | ( Mdag M )^{-1/4} ( Vdag V )^{1/4} phi |^2, so phi = ( Vdag V )^{-1/4} ( Mdag M )^{1/4} eta
  virtual void refresh(const GaugeField &U, GridSerialRNG &sRNG, GridParallelRNG &pRNG)
  {
    FermionField eta(DenOp->FermionGrid());
    FermionField tmp(DenOp->FermionGrid());
    S2xRGaussianPseudoFermion(pRNG,DenOp->VertexGrid,eta);

    DenOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> MdagM(DenOp);
    ConjugateGradientMultiShift<FermionField> msCG_M(param.MaxIter,PowerQuarter);
    msCG_M(MdagM,eta,tmp);

    NumOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> VdagV(NumOp);
    ConjugateGradientMultiShift<FermionField> msCG_V(param.MaxIter,PowerNegQuarter);
    msCG_V(VdagV,tmp,Phi);
  }
  virtual RealD S(const GaugeField &U)
  {
    FermionField X(DenOp->FermionGrid());
    FermionField Y(DenOp->FermionGrid());

    // ( Vdag V )^{1/4} phi
    NumOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> VdagV(NumOp);
    ConjugateGradientMultiShift<FermionField> msCG_V(param.MaxIter,PowerQuarter);
    msCG_V(VdagV,Phi,X);

    // ( Mdag M )^{-1/4} ( Vdag V )^{1/4} phi
    DenOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> MdagM(DenOp);
    ConjugateGradientMultiShift<FermionField> msCG_M(param.MaxIter,PowerNegQuarter);
    msCG_M(MdagM,X,Y);

    ActionCalls++;
    if ( (param.BoundsCheckFreq>0) && ((ActionCalls%param.BoundsCheckFreq)==0) ) {
      FermionField noise(DenOp->FermionGrid());
      noise = Phi;
      HighBoundCheck(MdagM,noise,param.hi);
      InverseSqrtBoundsCheck(param.MaxIter,param.tolerance*100,MdagM,noise,PowerNegHalf);
    }
    return norm2(Y);
  }
  // With chi = R_V phi, psi = R_M chi, where R_V and R_M are the two rational functions, and
  //   p_k = ( Vdag V + b_k )^-1 phi ,  x_k = ( Mdag M + d_k )^-1 chi ,  q_k = ( Vdag V + b_k )^-1 psi :
  //
  //   delta S = - sum_k c_k 2 Re < M x_k , delta M x_k >
  //             - sum_k a_k 2 Re [ < V p_k , delta V q_k > + < V q_k , delta V p_k > ]
  //
  // and in the convention delta S = - 2 eps Re tr( P dSdU ):
  //
  //   dSdU = - sum_k c_k dMdU( x_k , M x_k ) - sum_k a_k [ dVdU( q_k , V p_k ) + dVdU( p_k , V q_k ) ]
  virtual void deriv(const GaugeField &U, GaugeField &dSdU)
  {
    const int n_f  = MDPowerNegHalf.poles.size();
    const int n_pv = MDPowerQuarter.poles.size();
    GridBase *grid = DenOp->FermionGrid();

    std::vector<FermionField> p_k(n_pv,grid);
    std::vector<FermionField> q_k(n_pv,grid);
    std::vector<FermionField> x_k(n_f ,grid);
    FermionField chi(grid);
    FermionField psi(grid);
    FermionField tmp(grid);
    FermionField Y(grid);
    GaugeField   dM(U.Grid());

    NumOp->ImportGauge(U);
    DenOp->ImportGauge(U);
    S2xRMdagMOperator<Operator> MdagM(DenOp);
    S2xRMdagMOperator<Operator> VdagV(NumOp);
    ConjugateGradientMultiShift<FermionField> msCG_V(param.MaxIter,MDPowerQuarter);
    ConjugateGradientMultiShift<FermionField> msCG_M(param.MaxIter,MDPowerNegHalf);

    msCG_V(VdagV,Phi,p_k,chi);
    msCG_M(MdagM,chi,x_k,psi);
    msCG_V(VdagV,psi,q_k,tmp);

    dSdU = Zero();
    for(int k=0;k<n_f;k++){
      RealD ck = MDPowerNegHalf.residues[k];
      DenOp->M(x_k[k],Y);
      DenOp->DhopDeriv(x_k[k],Y,dM);
      dSdU = dSdU - ck*dM;
    }
    for(int k=0;k<n_pv;k++){
      RealD ak = MDPowerQuarter.residues[k];
      NumOp->M(p_k[k],Y);
      NumOp->DhopDeriv(q_k[k],Y,dM);
      dSdU = dSdU - ak*dM;
      NumOp->M(q_k[k],Y);
      NumOp->DhopDeriv(p_k[k],Y,dM);
      dSdU = dSdU - ak*dM;
    }
  }
};

NAMESPACE_END(Grid);
