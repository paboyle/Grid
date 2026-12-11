/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/forces/Test_S2xR_wilson_force.cc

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
#include <Grid/qcd/action/fermion/WilsonS2xRFermion.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Force of the two flavour Wilson pseudofermion action on S2 x R, with supplied couplings,
// for compact U(1), non-compact U(1) and SU(3) gauge fields
//
//   The symmetric difference of S under a step +-eps X of the gauge field, through the
//   update the HMC uses, against -2 eps Re tr( X dSdU ): for a global random X, and for X
//   supported on one outer site and one link slot at a time.
//
// Usage: --grid L.L.Lt.10 --coeff <file.h5>
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

template<class Gimpl>
void RunChecks(std::string name,RealD width,IcosahedralCouplingFile &File,GridBase *VertexGrid,GridBase *EdgeGrid,GridSerialRNG &sRNG,GridParallelRNG &pRNG)
{
  typedef typename Gimpl::Field        GaugeField;
  typedef typename Gimpl::ComplexField ComplexField;
  typedef WilsonS2xRFermion<Gimpl>     WilsonOperator;
  typedef typename WilsonOperator::LegField LegField;

  const int Nlink   = Gimpl::Nlink;
  const int Nsphere = Gimpl::Nsphere;

  std::cout << GridLogMessage << "******************************************************"<<std::endl;
  std::cout << GridLogMessage << " Wilson pseudofermion force for "<<name<<std::endl;
  std::cout << GridLogMessage << "******************************************************"<<std::endl;

  IcosahedralSupport<Gimpl> Support(VertexGrid,EdgeGrid);

  LegField Kappa(VertexGrid);
  LegField Tangent(VertexGrid);
  LegField SpinPhase(VertexGrid);
  ComplexField H(VertexGrid);
  ComplexField MassWeight(VertexGrid);
  File.FillFermionFields(Kappa,Tangent,SpinPhase,H,MassWeight);
  WilsonS2xRGeometry<Gimpl> Geometry;
  Geometry.Kappa      = &Kappa;
  Geometry.Tangent    = &Tangent;
  Geometry.SpinPhase  = &SpinPhase;
  Geometry.H          = &H;
  Geometry.MassWeight = &MassWeight;

  // A gauge field of moderate width: the operator stays well conditioned for a quick solve
  GaugeField U(VertexGrid);
  Gimpl::RandomConfiguration(pRNG,U,width,1);

  RealD mass          = 0.5;
  RealD weighted_mass = 0.2;
  WilsonOperator Dw(U,&Support,Geometry,mass,weighted_mass);
  TwoFlavourWilsonS2xRPseudoFermionAction<Gimpl> Action(&Dw,1.0e-13,1.0e-13,10000);

  Action.refresh(U,sRNG,pRNG);
  RealD S = Action.S(U);
  GaugeField dSdU(VertexGrid);
  Action.deriv(U,dSdU);
  dSdU = Gimpl::projectForce(dSdU);
  std::cout << GridLogMessage << " S "<<S<<" force norm2 "<<norm2(dSdU)<<std::endl;
  GRID_ASSERT(norm2(dSdU) > 0.0);

  GaugeField P(VertexGrid);
  Gimpl::generate_momenta(P,sRNG,pRNG);

  auto LinkTraceSum = [&] (const GaugeField &A,const GaugeField &B) {
    ComplexD s = 0.0;
    for(int mu=0;mu<Nlink;mu++){
      auto Amu = PeekIndex<LorentzIndex>(A,mu);
      auto Bmu = PeekIndex<LorentzIndex>(B,mu);
      s = s + TensorRemove(sum(trace(Amu*Bmu)));
    }
    return real(s);
  };
  auto ForceCheck = [&] (const GaugeField &X,RealD eps,RealD &predicted,RealD &measured) {
    GaugeField Xc(VertexGrid);
    Xc = X;
    GaugeField Up(VertexGrid);
    GaugeField Um(VertexGrid);
    Up = U;
    Um = U;
    Gimpl::update_field(Xc,Up, eps);
    Gimpl::update_field(Xc,Um,-eps);
    measured  = 0.5*(Action.S(Up) - Action.S(Um));
    predicted = -2.0*eps*LinkTraceSum(X,dSdU);
  };
  {
    RealD pred;
    RealD meas;
    RealD err[2];
    RealD eps[2] = { 1.0e-2, 1.0e-3 };
    for(int i=0;i<2;i++){
      ForceCheck(P,eps[i],pred,meas);
      err[i] = fabs(meas-pred)/fabs(pred);
      std::cout << GridLogMessage << " force      : global X eps "<<eps[i]<<" dS "<<meas<<" predicted "<<pred<<" relative error "<<err[i]<<std::endl;
    }
    GRID_ASSERT(err[1] < 1.0e-4);
    GRID_ASSERT(err[0]/err[1] > 30.0); // cubic truncation error, so about 100
  }
  {
    // One outer site and one link slot at a time: every pole site and a sample of the rest
    int64_t osites      = VertexGrid->oSites();
    int64_t cart_osites = VertexGrid->CartesianOsites();
    int64_t stride      = cart_osites/40 + 1;
    RealD eps     = 1.0e-3;
    RealD max_err = 0.0;
    int   checked = 0;
    GaugeField X(VertexGrid);
    for(int64_t ss=0;ss<osites;ss++){
      if ( (ss < cart_osites) && (ss%stride!=0) ) {
	continue;
      }
      for(int mu=0;mu<Nlink;mu++){
	if ( (ss >= cart_osites) && (mu<Nsphere) ) {
	  continue; // unused slot
	}
	X = Zero();
	{
	  autoView(X_v,X,CpuWrite);
	  autoView(P_v,P,CpuRead);
	  X_v[ss](mu) = P_v[ss](mu);
	}
	RealD pred;
	RealD meas;
	ForceCheck(X,eps,pred,meas);
	RealD scale = eps*std::sqrt(norm2(X));
	RealD e = fabs(meas-pred)/scale;
	if ( e > max_err ) {
	  max_err = e;
	}
	checked++;
      }
    }
    std::cout << GridLogMessage << " force      : "<<checked<<" single outer site single slot checks, worst error "<<max_err<<std::endl;
    GRID_ASSERT(max_err < 1.0e-4);
  }
  std::cout << GridLogMessage << " "<<name<<" : all checks passed"<<std::endl;
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--coeff"));
  std::string path = GridCmdOptionPayload(argv,argv+argc,"--coeff");

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  std::vector<int> pseeds({1,2,3,4});
  std::vector<int> sseeds({5,6,7,8});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  IcosahedralCouplingFile File;
  File.Read(path);
  GRID_ASSERT(File.L==latt_size[0]);

  RunChecks<IcosahedralU1Gimpl>          ("compact U(1)"    ,0.3,File,&VertexGrid,&EdgeGrid,sRNG,pRNG);
  RunChecks<IcosahedralNonCompactU1Gimpl>("non-compact U(1)",0.3,File,&VertexGrid,&EdgeGrid,sRNG,pRNG);
  RunChecks<IcosahedralSU3Gimpl>         ("SU(3)"           ,0.3,File,&VertexGrid,&EdgeGrid,sRNG,pRNG);

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_wilson_force needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
