/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/hmc/Test_hmc_S2xR_WilsonGauge.cc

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
#include <Grid/qcd/observables/S2xR_plaquette.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Pure gauge HMC on S2 x R with the Wilson action, compact U(1) and SU(3)
//
//   step size     : dH falls as dt^2 from one fixed starting point (leapfrog and Omelyan)
//   reversibility : forward, flip the momenta, back; U and H return
//   known limit   : compact U(1) with the rectangle weights zero is a stack of independent
//                   S2 slices, on which the triangles are independent to very high accuracy:
//                   < cos theta_f > = I_1(beta_f) / I_0(beta_f)
//
// The grids are built here and borrowed by everything else. The parallel RNG lives on the
// edge grid and the gauge field on the vertex grid.
//
// Usage: --grid L.L.Lt.10 with Lt a multiple of the SIMD width
////////////////////////////////////////////////////////////////////////////////////////

// Modified Bessel functions of integer order by their power series
RealD BesselI(int n,RealD x)
{
  RealD term = 1.0;
  for(int k=1;k<=n;k++){
    term = term*(0.5*x)/k;
  }
  RealD sum = term;
  for(int k=1;k<200;k++){
    term = term*(0.25*x*x)/(k*(k+n));
    sum  = sum + term;
  }
  return sum;
}

template<class Gimpl>
class S2xRSetup {
public:
  typedef typename Gimpl::Field                Field;
  typedef typename Gimpl::ComplexField         ComplexField;
  typedef typename Gimpl::TriangleWeightField  TriangleWeightField;
  typedef typename Gimpl::RectangleWeightField RectangleWeightField;
  typedef Representations<EmptyRep<Field> >    RepresentationPolicy;
  typedef NoSmearing<Gimpl>                    SmearingPolicy;
  typedef ActionSet<Field,RepresentationPolicy>   ActionSetType;
  typedef ActionLevel<Field,RepresentationPolicy> ActionLevelType;

  GridBase *VertexGrid;
  GridBase *EdgeGrid;
  IcosahedralSupport<Gimpl> Support;
  TriangleWeightField  TriW;
  RectangleWeightField RectW;
  WilsonS2xRGaugeAction<Gimpl> Action;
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
      Action(1.0,&TriW,&RectW,&Support),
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
    Level.push_back(&Action);
    TheAction.push_back(Level);
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// One trajectory from a fixed start and fixed momenta; returns dH and the reversibility defects
////////////////////////////////////////////////////////////////////////////////////////
template<class Gimpl,class IntegratorType>
RealD OneTrajectory(S2xRSetup<Gimpl> &Setup,int MDsteps,RealD trajL,RealD &dUreverse,RealD &dHreverse)
{
  typedef typename Gimpl::Field Field;

  // Identical start and momenta every call
  std::vector<int> pseeds({1,2,3,4});
  std::vector<int> sseeds({5,6,7,8});
  GridParallelRNG pRNG(Setup.EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  Field U(Setup.VertexGrid);
  Gimpl::HotConfiguration(pRNG,U);
  Field Ustart(Setup.VertexGrid);
  Ustart = U;

  IntegratorParameters MD(MDsteps,trajL);
  IntegratorType Integrator(Setup.VertexGrid,MD,Setup.TheAction,Setup.Smearing);

  Integrator.refresh(U,sRNG,pRNG);
  RealD H0 = Integrator.S(U);
  Integrator.integrate(U);
  RealD H1 = Integrator.S(U);

  Integrator.reverse_momenta();
  Integrator.integrate(U);
  RealD H2 = Integrator.S(U);

  Field dU = U - Ustart;
  dUreverse = std::sqrt(norm2(dU)/norm2(Ustart));
  dHreverse = H2-H0;
  return H1-H0;
}

template<class Gimpl,class IntegratorType>
void IntegratorChecks(std::string name,S2xRSetup<Gimpl> &Setup)
{
  const int nstep = 3;
  int   MDsteps[nstep] = { 8, 16, 32 };
  RealD dH[nstep];
  RealD trajL = 0.5;
  for(int i=0;i<nstep;i++){
    RealD dUreverse;
    RealD dHreverse;
    dH[i] = OneTrajectory<Gimpl,IntegratorType>(Setup,MDsteps[i],trajL,dUreverse,dHreverse);
    std::cout << GridLogMessage << " "<<name<<" : MD steps "<<MDsteps[i]<<" dH "<<dH[i]
	      << " ; reversed: relative change of U "<<dUreverse<<" dH "<<dHreverse<<std::endl;
    GRID_ASSERT(dUreverse < 1.0e-12);
    GRID_ASSERT(fabs(dHreverse) < 1.0e-8);
  }
  for(int i=1;i<nstep;i++){
    RealD ratio = dH[i-1]/dH[i];
    std::cout << GridLogMessage << " "<<name<<" : dH ratio on halving the step "<<ratio<<" (expect 4)"<<std::endl;
    GRID_ASSERT( (ratio > 3.0) && (ratio < 5.0) );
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
  GRID_ASSERT(latt_size[3]==IcosahedralPatches);

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  ///////////////////////////////////////////////////////////
  // Integrator checks on S2 x R
  ///////////////////////////////////////////////////////////
  {
    typedef IcosahedralU1Gimpl Gimpl;
    S2xRSetup<Gimpl> Setup(&VertexGrid,&EdgeGrid,1.3,0.9,1.1);
    typedef S2xRSetup<Gimpl>::SmearingPolicy       Sm;
    typedef S2xRSetup<Gimpl>::RepresentationPolicy Rp;
    IntegratorChecks<Gimpl,LeapFrog<Gimpl,Sm,Rp> >    ("U(1)  leapfrog",Setup);
    IntegratorChecks<Gimpl,MinimumNorm2<Gimpl,Sm,Rp> >("U(1)  Omelyan ",Setup);
  }
  {
    typedef IcosahedralSU3Gimpl Gimpl;
    S2xRSetup<Gimpl> Setup(&VertexGrid,&EdgeGrid,1.3,0.9,1.1);
    typedef S2xRSetup<Gimpl>::SmearingPolicy       Sm;
    typedef S2xRSetup<Gimpl>::RepresentationPolicy Rp;
    IntegratorChecks<Gimpl,LeapFrog<Gimpl,Sm,Rp> >    ("SU(3) leapfrog",Setup);
    IntegratorChecks<Gimpl,MinimumNorm2<Gimpl,Sm,Rp> >("SU(3) Omelyan ",Setup);
  }

  ///////////////////////////////////////////////////////////
  // Compact U(1) on decoupled S2 slices against the exact one-plaquette result
  ///////////////////////////////////////////////////////////
  {
    typedef IcosahedralU1Gimpl Gimpl;
    typedef Gimpl::Field Field;
    typedef S2xRSetup<Gimpl>::SmearingPolicy       Sm;
    typedef S2xRSetup<Gimpl>::RepresentationPolicy Rp;
    typedef MinimumNorm2<Gimpl,Sm,Rp> IntegratorType;

    RealD beta0 = 0.8;
    RealD beta1 = 1.4;
    S2xRSetup<Gimpl> Setup(&VertexGrid,&EdgeGrid,beta0,beta1,0.0);

    std::vector<int> pseeds({11,12,13,14});
    std::vector<int> sseeds({15,16,17,18});
    GridParallelRNG pRNG(&EdgeGrid);
    pRNG.SeedFixedIntegers(pseeds);
    GridSerialRNG sRNG;
    sRNG.SeedFixedIntegers(sseeds);

    Field U(&VertexGrid);
    Gimpl::HotConfiguration(pRNG,U);

    HMCparameters HMCpar;
    HMCpar.StartTrajectory    = 0;
    HMCpar.Trajectories       = 600;
    HMCpar.NoMetropolisUntil  = 50;
    HMCpar.MetropolisTest     = true;
    HMCpar.PerformRandomShift = false;
    HMCpar.StartingType       = "HotStart";
    HMCpar.MD.name    = "MinimumNorm2";
    HMCpar.MD.MDsteps = 8;
    HMCpar.MD.trajL   = 1.0;

    IntegratorType Integrator(&VertexGrid,HMCpar.MD,Setup.TheAction,Setup.Smearing);

    S2xRPlaquetteLogger<Gimpl> Logger(&Setup.Action);
    std::vector<HmcObservable<Field> *> Observables;
    Observables.push_back(&Logger);

    HybridMonteCarlo<IntegratorType> HMC(HMCpar,Integrator,sRNG,pRNG,Observables,U);
    HMC.evolve();

    // Weighted average over the two triangle types, as the logger forms it
    RealD expect = ( beta0*BesselI(1,beta0)/BesselI(0,beta0)
		   + beta1*BesselI(1,beta1)/BesselI(0,beta1) )/(beta0+beta1);

    // Binned mean and error, thermalisation dropped
    const int bin = 10;
    int ntherm = HMCpar.NoMetropolisUntil;
    int nbin   = (Logger.TriangleHistory.size()-ntherm)/bin;
    RealD mean  = 0.0;
    RealD mean2 = 0.0;
    for(int b=0;b<nbin;b++){
      RealD binavg = 0.0;
      for(int i=0;i<bin;i++){
	binavg += Logger.TriangleHistory[ntherm+b*bin+i];
      }
      binavg = binavg/bin;
      mean  += binavg;
      mean2 += binavg*binavg;
    }
    mean  = mean/nbin;
    mean2 = mean2/nbin;
    RealD err = std::sqrt((mean2-mean*mean)/(nbin-1));
    std::cout << GridLogMessage << " U(1) on S2 : < cos theta > "<<mean<<" +/- "<<err
	      << " exact "<<expect<<" deviation "<<(mean-expect)/err<<" sigma"<<std::endl;
    GRID_ASSERT(err < 0.01);
    GRID_ASSERT(fabs(mean-expect) < 4.0*err);
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}
