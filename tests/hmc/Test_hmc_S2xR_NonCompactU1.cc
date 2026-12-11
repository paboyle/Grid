/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/hmc/Test_hmc_S2xR_NonCompactU1.cc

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
#include <Grid/Grid.h>
#include <Grid/qcd/observables/S2xR_noncompact.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Non-compact U(1) HMC on S2 x R
//
//   step size     : dH falls as dt^2 from one fixed starting point (leapfrog and Omelyan)
//   reversibility : forward, flip the momenta, back; the field and H return
//   Polyakov mode : the sum of the flat angles moves by exactly (trajectory length) x (sum of
//                   the flat momenta), for any step size: the mode feels no force
//   exact values  : the action is Gaussian.
//                   S2 x R, any positive weights : < S > = 15 L^2 Lt
//                   rectangle weights zero       : independent slices with F = 20 L^2 triangles each,
//                       < S > = Lt (F-1)/2 ,
//                       < theta_f^2 > = (1/beta_f) ( 1 - (1/beta_f) / sum_g (1/beta_g) )
//
// HMC on a Gaussian action is not ergodic at fixed trajectory length (a mode whose period divides
// the trajectory keeps its amplitude), so the ensemble runs cycle three incommensurate lengths,
// long enough to turn the softest modes through a large angle.
//
// Usage: --grid L.L.Lt.10 with Lt a multiple of the SIMD width
////////////////////////////////////////////////////////////////////////////////////////

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                Field;
typedef Gimpl::ComplexField         ComplexField;
typedef Gimpl::TriangleWeightField  TriangleWeightField;
typedef Gimpl::RectangleWeightField RectangleWeightField;
typedef Representations<EmptyRep<Field> >    RepresentationPolicy;
typedef NoSmearing<Gimpl>                    SmearingPolicy;
typedef ActionSet<Field,RepresentationPolicy>   ActionSetType;
typedef ActionLevel<Field,RepresentationPolicy> ActionLevelType;
typedef LeapFrog<Gimpl,SmearingPolicy,RepresentationPolicy>     LeapFrogType;
typedef MinimumNorm2<Gimpl,SmearingPolicy,RepresentationPolicy> OmelyanType;

class S2xRSetup {
public:
  GridBase *VertexGrid;
  GridBase *EdgeGrid;
  IcosahedralSupport<Gimpl> Support;
  TriangleWeightField  TriW;
  RectangleWeightField RectW;
  NonCompactU1S2xRGaugeAction<Gimpl> *Action;
  ActionLevelType Level;
  ActionSetType   TheAction;
  SmearingPolicy  Smearing;

  // Uniform weights: one per triangle type and one for every rectangle
  S2xRSetup(GridBase *_VertexGrid,GridBase *_EdgeGrid,RealD betaTri0,RealD betaTri1,RealD betaRect)
    : VertexGrid(_VertexGrid),
      EdgeGrid(_EdgeGrid),
      Support(_VertexGrid,_EdgeGrid),
      TriW(_EdgeGrid),
      RectW(_EdgeGrid),
      Level(1)
  {
    ComplexField w(EdgeGrid);
    w = betaTri0;
    PokeIndex<LorentzIndex>(TriW,w,0);
    w = betaTri1;
    PokeIndex<LorentzIndex>(TriW,w,1);
    w = betaRect;
    for(int k=0;k<Gimpl::Nsphere;k++){
      PokeIndex<LorentzIndex>(RectW,w,k);
    }
    // constructed after the weights are set: the action checks them
    Action = new NonCompactU1S2xRGaugeAction<Gimpl>(1.0,&TriW,&RectW,&Support);
    Level.push_back(Action);
    TheAction.push_back(Level);
  }
  ~S2xRSetup()
  {
    delete Action;
  }
};

template<class IntegratorType>
void IntegratorChecks(std::string name,S2xRSetup &Setup)
{
  const int nstep = 3;
  int   MDsteps[nstep] = { 8, 16, 32 };
  RealD dH[nstep];
  RealD trajL = 0.5;
  for(int i=0;i<nstep;i++){
    // Identical start and momenta every pass
    std::vector<int> pseeds({1,2,3,4});
    std::vector<int> sseeds({5,6,7,8});
    GridParallelRNG pRNG(Setup.EdgeGrid);
    pRNG.SeedFixedIntegers(pseeds);
    GridSerialRNG sRNG;
    sRNG.SeedFixedIntegers(sseeds);

    Field A(Setup.VertexGrid);
    Gimpl::RandomConfiguration(pRNG,A,1.0,1);
    Field Astart(Setup.VertexGrid);
    Astart = A;

    IntegratorParameters MD(MDsteps[i],trajL);
    IntegratorType Integrator(Setup.VertexGrid,MD,Setup.TheAction,Setup.Smearing);

    Integrator.refresh(A,sRNG,pRNG);
    RealD poly0 = Setup.Action->PolyakovAngle(A);
    RealD polyP = Setup.Action->PolyakovAngle(Integrator.P);
    RealD H0 = Integrator.S(A);
    Integrator.integrate(A);
    RealD H1 = Integrator.S(A);
    RealD poly1 = Setup.Action->PolyakovAngle(A);

    Integrator.reverse_momenta();
    Integrator.integrate(A);
    RealD H2 = Integrator.S(A);

    Field dA = A - Astart;
    RealD dAreverse = std::sqrt(norm2(dA)/norm2(Astart));
    dH[i] = H1-H0;
    RealD drift = (poly1-poly0) - trajL*polyP;
    std::cout << GridLogMessage << " "<<name<<" : MD steps "<<MDsteps[i]<<" dH "<<dH[i]
	      << " ; reversed: relative change of A "<<dAreverse<<" dH "<<H2-H0
	      << " ; Polyakov angle moved "<<poly1-poly0<<" defect "<<drift<<std::endl;
    GRID_ASSERT(dAreverse < 1.0e-12);
    GRID_ASSERT(fabs(H2-H0) < 1.0e-8);
    GRID_ASSERT(fabs(poly1-poly0) > 1.0e-6);
    GRID_ASSERT(fabs(drift) < 1.0e-12);
  }
  for(int i=1;i<nstep;i++){
    RealD ratio = dH[i-1]/dH[i];
    std::cout << GridLogMessage << " "<<name<<" : dH ratio on halving the step "<<ratio<<" (expect 4)"<<std::endl;
    GRID_ASSERT( (ratio > 3.0) && (ratio < 5.0) );
  }
}

// Binned mean and error of history[first..] of one component
void MeanError(const std::vector<std::vector<RealD> > &history,int first,int o,RealD &mean,RealD &err)
{
  const int bin = 25; // the softest modes decorrelate over many trajectories
  int nbin = (history.size()-first)/bin;
  RealD m  = 0.0;
  RealD m2 = 0.0;
  for(int b=0;b<nbin;b++){
    RealD binavg = 0.0;
    for(int i=0;i<bin;i++){
      binavg += history[first+b*bin+i][o];
    }
    binavg = binavg/bin;
    m  += binavg;
    m2 += binavg*binavg;
  }
  m  = m/nbin;
  m2 = m2/nbin;
  mean = m;
  err  = std::sqrt((m2-m*m)/(nbin-1));
}
void Compare(std::string name,RealD mean,RealD err,RealD exact)
{
  std::cout << GridLogMessage << " "<<name<<" "<<mean<<" +/- "<<err<<" exact "<<exact<<" deviation "<<(mean-exact)/err<<" sigma"<<std::endl;
  GRID_ASSERT(fabs(mean-exact) < 4.0*err);
  GRID_ASSERT(err < 0.02*fabs(exact));
}

// Metropolis HMC from a cold start, cycling three trajectory lengths; returns the logger histories
void Ensemble(S2xRSetup &Setup,int ntraj,int MDstepsPerUnit,S2xRNonCompactLogger<Gimpl> &Logger)
{
  std::vector<int> pseeds({11,12,13,14});
  std::vector<int> sseeds({15,16,17,18});
  GridParallelRNG pRNG(Setup.EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  Field A(Setup.VertexGrid);
  Gimpl::ColdConfiguration(pRNG,A);

  const int ncycle = 3;
  RealD lengths[ncycle] = { 3.0, 1.86, 1.14 };
  std::vector<OmelyanType *> Integrators;
  std::vector<HybridMonteCarlo<OmelyanType> *> HMCs;
  std::vector<HmcObservable<Field> *> Observables;
  Observables.push_back(&Logger);
  for(int c=0;c<ncycle;c++){
    HMCparameters HMCpar;
    HMCpar.StartTrajectory    = 0;
    HMCpar.Trajectories       = 1;
    HMCpar.NoMetropolisUntil  = 0;
    HMCpar.MetropolisTest     = true;
    HMCpar.PerformRandomShift = false;
    HMCpar.StartingType       = "ColdStart";
    HMCpar.MD.name    = "MinimumNorm2";
    HMCpar.MD.MDsteps = (int)(MDstepsPerUnit*lengths[c])+1;
    HMCpar.MD.trajL   = lengths[c];
    Integrators.push_back(new OmelyanType(Setup.VertexGrid,HMCpar.MD,Setup.TheAction,Setup.Smearing));
    HMCs.push_back(new HybridMonteCarlo<OmelyanType>(HMCpar,*Integrators[c],sRNG,pRNG,Observables,A));
  }
  for(int traj=0;traj<ntraj;traj++){
    HMCs[traj%ncycle]->evolve();
  }
  for(int c=0;c<ncycle;c++){
    delete HMCs[c];
    delete Integrators[c];
  }
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  const int L  = latt_size[0];
  const int Lt = latt_size[2];

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  const int ntherm = 100;
  const int ntraj  = 2100;
  const int F      = 20*L*L; // triangles per slice

  ///////////////////////////////////////////////////////////
  // Integrator checks on S2 x R
  ///////////////////////////////////////////////////////////
  {
    S2xRSetup Setup(&VertexGrid,&EdgeGrid,1.3,0.9,1.1);
    IntegratorChecks<LeapFrogType>("leapfrog",Setup);
    IntegratorChecks<OmelyanType> ("Omelyan ",Setup);
  }

  ///////////////////////////////////////////////////////////
  // S2 x R: the total action
  ///////////////////////////////////////////////////////////
  {
    S2xRSetup Setup(&VertexGrid,&EdgeGrid,1.3,0.9,1.1);
    S2xRNonCompactLogger<Gimpl> Logger(Setup.Action);
    Ensemble(Setup,ntraj,16,Logger);
    std::vector<std::vector<RealD> > Stot;
    for(size_t i=0;i<Logger.ActionHistory.size();i++){
      RealD s = 0.0;
      for(int o=0;o<5;o++){
	s += Logger.ActionHistory[i][o];
      }
      Stot.push_back(std::vector<RealD>(1,s));
    }
    RealD mean;
    RealD err;
    MeanError(Stot,ntherm,0,mean,err);
    Compare("S2 x R     : < S >",mean,err,15.0*L*L*Lt);
  }

  ///////////////////////////////////////////////////////////
  // Decoupled slices: the action and the triangle angle variances
  ///////////////////////////////////////////////////////////
  {
    RealD beta0 = 0.8;
    RealD beta1 = 1.4;
    S2xRSetup Setup(&VertexGrid,&EdgeGrid,beta0,beta1,0.0);
    S2xRNonCompactLogger<Gimpl> Logger(Setup.Action);
    Ensemble(Setup,ntraj,16,Logger);

    std::vector<std::vector<RealD> > Stot;
    for(size_t i=0;i<Logger.ActionHistory.size();i++){
      Stot.push_back(std::vector<RealD>(1,Logger.ActionHistory[i][0]+Logger.ActionHistory[i][1]));
      GRID_ASSERT(Logger.ActionHistory[i][2]+Logger.ActionHistory[i][3]+Logger.ActionHistory[i][4]==0.0);
    }
    RealD mean;
    RealD err;
    MeanError(Stot,ntherm,0,mean,err);
    Compare("S2 slices  : < S >",mean,err,0.5*Lt*(F-1));

    // half the triangles of a slice have each weight
    RealD suminv = 0.5*F*(1.0/beta0+1.0/beta1);
    RealD exact0 = (1.0/beta0)*(1.0-(1.0/beta0)/suminv);
    RealD exact1 = (1.0/beta1)*(1.0-(1.0/beta1)/suminv);
    MeanError(Logger.Theta2History,ntherm,0,mean,err);
    Compare("S2 slices  : < theta^2 > triangle 0",mean,err,exact0);
    std::cout << GridLogMessage << "              without the closed surface constraint it would be "<<1.0/beta0<<std::endl;
    MeanError(Logger.Theta2History,ntherm,1,mean,err);
    Compare("S2 slices  : < theta^2 > triangle 1",mean,err,exact1);
    std::cout << GridLogMessage << "              without the closed surface constraint it would be "<<1.0/beta1<<std::endl;
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}
