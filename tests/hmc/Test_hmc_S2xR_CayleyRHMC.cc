/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/hmc/Test_hmc_S2xR_CayleyRHMC.cc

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
#include <Grid/qcd/action/gauge/NonCompactU1S2xRGaugeAction.h>
#include <Grid/qcd/action/fermion/CayleyS2xRFermion.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// RHMC with one flavour of dynamical domain wall fermions on S2 x R: non-compact U(1) gauge action
// plus the one flavour rational ratio pseudofermion action of the Cayley operator over its
// Pauli-Villars operator, all couplings from a coupling file.
//
//   step size     : dH falls as dt^2 from one fixed starting point (leapfrog and Omelyan)
//   reversibility : forward, flip the momenta, back; the field and H return to solver accuracy
//   Metropolis    : a short run; < exp(-dH) > consistent with one
//
// A code test, not a physics run. Defaults: Ls 8, b 1, c 0 (Shamir), wall mass 0.1, wall height 1.
//
// Usage: --grid L.L.Lt.10 --coeff <file.h5> [--Ls n] [--b b] [--c c] [--mass m]
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                Field;
typedef Gimpl::ComplexField         ComplexField;
typedef Gimpl::TriangleWeightField  TriangleWeightField;
typedef Gimpl::RectangleWeightField RectangleWeightField;
typedef WilsonS2xRFermion<Gimpl>    WilsonOperator;
typedef CayleyS2xRFermion<Gimpl>    CayleyOperator;
typedef WilsonOperator::LegField    LegField;
typedef Representations<EmptyRep<Field> >    RepresentationPolicy;
typedef NoSmearing<Gimpl>                    SmearingPolicy;
typedef ActionSet<Field,RepresentationPolicy>   ActionSetType;
typedef ActionLevel<Field,RepresentationPolicy> ActionLevelType;
typedef LeapFrog<Gimpl,SmearingPolicy,RepresentationPolicy>     LeapFrogType;
typedef MinimumNorm2<Gimpl,SmearingPolicy,RepresentationPolicy> OmelyanType;

template<class IntegratorType>
void IntegratorChecks(std::string name,int first_steps,GridBase *VertexGrid,GridBase *EdgeGrid,ActionSetType &TheAction,SmearingPolicy &Smearing)
{
  const int nstep = 3;
  int   MDsteps[nstep] = { first_steps, 2*first_steps, 4*first_steps };
  RealD dH[nstep];
  RealD trajL = 0.5;
  for(int i=0;i<nstep;i++){
    // Identical start, momenta and pseudofermions every pass
    std::vector<int> pseeds({1,2,3,4});
    std::vector<int> sseeds({5,6,7,8});
    GridParallelRNG pRNG(EdgeGrid);
    pRNG.SeedFixedIntegers(pseeds);
    GridSerialRNG sRNG;
    sRNG.SeedFixedIntegers(sseeds);

    Field A(VertexGrid);
    Gimpl::RandomConfiguration(pRNG,A,0.3,1);
    Field Astart(VertexGrid);
    Astart = A;

    IntegratorParameters MD(MDsteps[i],trajL);
    IntegratorType Integrator(VertexGrid,MD,TheAction,Smearing);

    Integrator.refresh(A,sRNG,pRNG);
    RealD H0 = Integrator.S(A);
    Integrator.integrate(A);
    RealD H1 = Integrator.S(A);

    Integrator.reverse_momenta();
    Integrator.integrate(A);
    RealD H2 = Integrator.S(A);

    Field dA = A - Astart;
    RealD dAreverse = std::sqrt(norm2(dA)/norm2(Astart));
    dH[i] = H1-H0;
    std::cout << GridLogMessage << " "<<name<<" : MD steps "<<MDsteps[i]<<" H "<<H0<<" dH "<<dH[i]
	      << " ; reversed: relative change of A "<<dAreverse<<" dH "<<H2-H0<<std::endl;
    GRID_ASSERT(dAreverse < 1.0e-8);
    GRID_ASSERT(fabs(H2-H0) < 1.0e-6);
  }
  // The leading error term of the Omelyan integrator is small, so the next order is visible at coarse steps:
  // the ratio is required to be near 4 at the finest pair only.
  for(int i=1;i<nstep;i++){
    RealD ratio = dH[i-1]/dH[i];
    std::cout << GridLogMessage << " "<<name<<" : dH ratio on halving the step "<<ratio<<" (expect 4)"<<std::endl;
    if ( i==nstep-1 ) {
      GRID_ASSERT( (ratio > 3.0) && (ratio < 5.0) );
    }
  }
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--coeff"));
  std::string path = GridCmdOptionPayload(argv,argv+argc,"--coeff");

  int   Ls       = 8;
  RealD b        = 1.0;
  RealD c        = 0.0;
  RealD wallmass = 0.1;
  if ( GridCmdOptionExists(argv,argv+argc,"--Ls") ) {
    Ls = std::stoi(GridCmdOptionPayload(argv,argv+argc,"--Ls"));
  }
  if ( GridCmdOptionExists(argv,argv+argc,"--b") ) {
    b = std::stod(GridCmdOptionPayload(argv,argv+argc,"--b"));
  }
  if ( GridCmdOptionExists(argv,argv+argc,"--c") ) {
    c = std::stod(GridCmdOptionPayload(argv,argv+argc,"--c"));
  }
  if ( GridCmdOptionExists(argv,argv+argc,"--mass") ) {
    wallmass = std::stod(GridCmdOptionPayload(argv,argv+argc,"--mass"));
  }

  // SIMD lanes run in the flat direction only; s leads and runs fastest
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  Coordinate latt5({Ls,latt_size[0],latt_size[1],latt_size[2],latt_size[3]});
  Coordinate simd5({1,1,1,vComplex::Nsimd(),1});
  Coordinate mpi5({1,mpi_layout[0],mpi_layout[1],mpi_layout[2],mpi_layout[3]});

  GridCartesianCrossIcosahedron EdgeGrid   (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid (latt_size,simd_layout,mpi_layout,IcosahedralVertices);
  GridCartesianCrossIcosahedron VertexGrid5(latt5,simd5,mpi5,IcosahedralVertices,1);

  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);

  ///////////////////////////////////////////////////////////
  // Couplings
  ///////////////////////////////////////////////////////////
  IcosahedralCouplingFile File;
  File.Read(path);
  GRID_ASSERT(File.L==latt_size[0]);

  TriangleWeightField  TriW(&EdgeGrid);
  RectangleWeightField RectW(&EdgeGrid);
  File.FillTriangleWeights(TriW);
  File.FillRectangleWeights(RectW);

  LegField Kappa(&VertexGrid);
  LegField Tangent(&VertexGrid);
  LegField SpinPhase(&VertexGrid);
  ComplexField H(&VertexGrid);
  ComplexField MassWeight(&VertexGrid);
  File.FillFermionFields(Kappa,Tangent,SpinPhase,H,MassWeight);
  WilsonS2xRGeometry<Gimpl> Geometry;
  Geometry.Kappa      = &Kappa;
  Geometry.Tangent    = &Tangent;
  Geometry.SpinPhase  = &SpinPhase;
  Geometry.H          = &H;
  Geometry.MassWeight = &MassWeight;

  ///////////////////////////////////////////////////////////
  // Actions
  ///////////////////////////////////////////////////////////
  Field Acold(&VertexGrid);
  Acold = Zero();
  RealD M5 = 1.0;
  WilsonOperator Dw(Acold,&Support,Geometry,-M5);
  CayleyOperator Ddwf(&Dw,&VertexGrid5,b,c,wallmass);
  CayleyOperator Dpv (&Dw,&VertexGrid5,b,c,1.0);
  NonCompactU1S2xRGaugeAction<Gimpl> GaugeAction(1.0,&TriW,&RectW,&Support);
  // Mdag M and Vdag V lie in about [3,160] for these parameters (Test_S2xR_cayley_rational);
  // the bounds are checked every 20th action evaluation
  OneFlavourRationalParams Params;
  Params.lo              = 0.3;
  Params.hi              = 500.0;
  Params.MaxIter         = 20000;
  Params.tolerance       = 1.0e-12;
  Params.mdtolerance     = 1.0e-12;
  Params.degree          = 14;
  Params.precision       = 64;
  Params.BoundsCheckFreq = 20;
  OneFlavourRationalRatioS2xRPseudoFermionAction<CayleyOperator> FermionAction(&Dpv,&Ddwf,Params);
  std::cout << FermionAction.LogParameters();

  ActionLevelType Level(1);
  Level.push_back(&FermionAction);
  Level.push_back(&GaugeAction);
  ActionSetType TheAction;
  TheAction.push_back(Level);
  SmearingPolicy Smearing;

  IntegratorChecks<LeapFrogType>("leapfrog", 8,&VertexGrid,&EdgeGrid,TheAction,Smearing);
  IntegratorChecks<OmelyanType> ("Omelyan ",16,&VertexGrid,&EdgeGrid,TheAction,Smearing);

  ///////////////////////////////////////////////////////////
  // A short Metropolis run
  ///////////////////////////////////////////////////////////
  {
    std::vector<int> pseeds({11,12,13,14});
    std::vector<int> sseeds({15,16,17,18});
    GridParallelRNG pRNG(&EdgeGrid);
    pRNG.SeedFixedIntegers(pseeds);
    GridSerialRNG sRNG;
    sRNG.SeedFixedIntegers(sseeds);

    Field A(&VertexGrid);
    Gimpl::ColdConfiguration(pRNG,A);

    const int ntherm = 10;
    const int ntraj  = 30;
    IntegratorParameters MD(12,1.0);
    OmelyanType Integrator(&VertexGrid,MD,TheAction,Smearing);
    RealD sum  = 0.0;
    RealD sum2 = 0.0;
    int accepted = 0;
    for(int traj=0;traj<ntherm+ntraj;traj++){
      Field Anew(&VertexGrid);
      Anew = A;
      Integrator.refresh(Anew,sRNG,pRNG);
      RealD H0 = Integrator.S(Anew);
      Integrator.integrate(Anew);
      RealD H1 = Integrator.S(Anew);
      RealD dH = H1-H0;
      RealD rn;
      random(sRNG,rn);
      bool accept = (dH<0.0) || (rn < exp(-dH));
      if ( accept ) {
	A = Anew;
      }
      std::cout << GridLogMessage << " trajectory "<<traj<<" dH "<<dH<<(accept ? " accepted" : " rejected")<<std::endl;
      if ( traj >= ntherm ) {
	sum  += exp(-dH);
	sum2 += exp(-2.0*dH);
	if ( accept ) {
	  accepted++;
	}
      }
    }
    RealD mean = sum/ntraj;
    RealD err  = std::sqrt((sum2/ntraj-mean*mean)/(ntraj-1));
    std::cout << GridLogMessage << " Metropolis : < exp(-dH) > "<<mean<<" +/- "<<err<<" accepted "<<accepted<<" of "<<ntraj<<std::endl;
    GRID_ASSERT(fabs(mean-1.0) < 4.0*err + 1.0e-3);
    GRID_ASSERT(accepted > ntraj/2);
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_hmc_S2xR_CayleyRHMC needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
