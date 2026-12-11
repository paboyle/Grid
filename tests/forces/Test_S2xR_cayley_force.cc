/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/forces/Test_S2xR_cayley_force.cc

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
#include <Grid/qcd/action/fermion/CayleyS2xRFermion.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Force of the pseudofermion actions with the Cayley operator on S2 x R, with supplied couplings,
// for compact U(1), non-compact U(1) and SU(3) gauge fields
//
//   ratio       : S = phi^dag V ( Mdag M )^-1 Vdag phi , V the Pauli-Villars operator; the physical action
//   rational    : S = phi^dag ( Vdag V )^{1/4} ( Mdag M )^{-1/2} ( Vdag V )^{1/4} phi ; one flavour
//   no PV       : S = phi^dag ( Mdag M )^-1 phi ; not a physical weight for domain wall fermions,
//                 here as a test of the link derivative of M on its own
//
// Mobius b = 1.5, c = 0.5 and a wall mass that varies from site to site.
//
//   The symmetric difference of S under a step +-eps X of the gauge field, through the
//   update the HMC uses, against -2 eps Re tr( X dSdU ): for a global random X, and for X
//   supported on one outer site and one link slot at a time.
//
// Usage: --grid L.L.Lt.10 --coeff <file.h5> [--Ls n]
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

template<class Gimpl,class ActionType>
void ForceChecks(std::string name,ActionType &Action,typename Gimpl::Field &U,GridBase *VertexGrid,GridSerialRNG &sRNG,GridParallelRNG &pRNG)
{
  typedef typename Gimpl::Field GaugeField;
  const int Nlink   = Gimpl::Nlink;
  const int Nsphere = Gimpl::Nsphere;

  Action.refresh(U,sRNG,pRNG);
  RealD S = Action.S(U);
  GaugeField dSdU(VertexGrid);
  Action.deriv(U,dSdU);
  dSdU = Gimpl::projectForce(dSdU);
  std::cout << GridLogMessage << " "<<name<<" : S "<<S<<" force norm2 "<<norm2(dSdU)<<std::endl;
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
      // relative to the size the prediction has when X is along the force, so that a direction
      // nearly orthogonal to the force is not judged against its own small prediction
      RealD scale = 2.0*eps[i]*std::sqrt(norm2(P)*norm2(dSdU));
      err[i] = fabs(meas-pred)/scale;
      std::cout << GridLogMessage << " "<<name<<" : global X eps "<<eps[i]<<" dS "<<meas<<" predicted "<<pred<<" error / ( 2 eps |X| |F| ) "<<err[i]<<std::endl;
    }
    GRID_ASSERT(err[1] < 1.0e-4);
    GRID_ASSERT(err[0]/err[1] > 30.0); // cubic truncation error, so about 100
  }
  {
    // One outer site and one link slot at a time: every pole site and a sample of the rest
    int64_t osites      = VertexGrid->oSites();
    int64_t cart_osites = VertexGrid->CartesianOsites();
    int64_t stride      = cart_osites/20 + 1;
    RealD eps     = 3.0e-4; // the error is cubic in eps and grows with the force, largest for SU(3)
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
    std::cout << GridLogMessage << " "<<name<<" : "<<checked<<" single outer site single slot checks, worst error "<<max_err<<std::endl;
    GRID_ASSERT(max_err < 1.0e-4);
  }
}

template<class Gimpl>
void RunChecks(std::string name,RealD width,IcosahedralCouplingFile &File,GridBase *VertexGrid,GridBase *EdgeGrid,GridBase *VertexGrid5,GridSerialRNG &sRNG,GridParallelRNG &pRNG)
{
  typedef typename Gimpl::Field        GaugeField;
  typedef typename Gimpl::ComplexField ComplexField;
  typedef typename Gimpl::scalar_type  scalar_type;
  typedef WilsonS2xRFermion<Gimpl>     WilsonOperator;
  typedef CayleyS2xRFermion<Gimpl>     CayleyOperator;
  typedef typename WilsonOperator::LegField LegField;

  std::cout << GridLogMessage << "******************************************************"<<std::endl;
  std::cout << GridLogMessage << " Cayley pseudofermion forces for "<<name<<std::endl;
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

  GaugeField U(VertexGrid);
  Gimpl::RandomConfiguration(pRNG,U,width,1);

  RealD M5 = 1.0;
  WilsonOperator Dw(U,&Support,Geometry,-M5);

  int Ls = IcosahedralFiveDimLs(VertexGrid,VertexGrid5);
  RealD b = 1.5;
  RealD c = 0.5;
  std::vector<ComplexD> bs(Ls,ComplexD(b));
  std::vector<ComplexD> cs(Ls,ComplexD(c));

  // Wall mass 0.1 ( 1 + 0.5 r ), r uniform in [0,1) site by site
  ComplexField WallMass(VertexGrid);
  ComplexField PVMass(VertexGrid);
  random(pRNG,WallMass);
  WallMass = 0.5*(WallMass + conjugate(WallMass));
  WallMass = 0.05*WallMass;
  PVMass   = scalar_type(0.1);
  WallMass = WallMass + PVMass;
  PVMass   = scalar_type(1.0);

  CayleyOperator Ddwf(&Dw,VertexGrid5,bs,cs,WallMass);
  CayleyOperator Dpv (&Dw,VertexGrid5,bs,cs,PVMass);

  TwoFlavourS2xRPseudoFermionAction<CayleyOperator>      NoPV(&Ddwf,1.0e-13,1.0e-13,20000);
  TwoFlavourRatioS2xRPseudoFermionAction<CayleyOperator> Ratio(&Dpv,&Ddwf,1.0e-13,1.0e-13,20000);
  std::cout << Ratio.LogParameters();

  // Mdag M and Vdag V lie in about [6,430] here (Test_S2xR_cayley_rational); the bounds are checked every 40th action
  OneFlavourRationalParams Params;
  Params.lo              = 0.5;
  Params.hi              = 1000.0;
  Params.MaxIter         = 20000;
  Params.tolerance       = 1.0e-13;
  Params.mdtolerance     = 1.0e-13;
  Params.degree          = 16;
  Params.precision       = 64;
  Params.BoundsCheckFreq = 40;
  OneFlavourRationalRatioS2xRPseudoFermionAction<CayleyOperator> Rational(&Dpv,&Ddwf,Params);
  std::cout << Rational.LogParameters();

  ForceChecks<Gimpl,TwoFlavourRatioS2xRPseudoFermionAction<CayleyOperator> >("ratio      ",Ratio,U,VertexGrid,sRNG,pRNG);
  ForceChecks<Gimpl,TwoFlavourS2xRPseudoFermionAction<CayleyOperator> >     ("no PV      ",NoPV ,U,VertexGrid,sRNG,pRNG);
  ForceChecks<Gimpl,OneFlavourRationalRatioS2xRPseudoFermionAction<CayleyOperator> >("rational   ",Rational,U,VertexGrid,sRNG,pRNG);

  // The ratio of an operator with itself is the Gaussian weight: S = eta^dag eta, no force
  {
    TwoFlavourRatioS2xRPseudoFermionAction<CayleyOperator> Unit(&Ddwf,&Ddwf,1.0e-13,1.0e-13,20000);
    Unit.refresh(U,sRNG,pRNG);
    GaugeField U2(VertexGrid);
    Gimpl::RandomConfiguration(pRNG,U2,width,1);
    RealD S1 = Unit.S(U);
    RealD S2 = Unit.S(U2);
    GaugeField dSdU(VertexGrid);
    Unit.deriv(U,dSdU);
    RealD dof = 1.0*VertexGrid5->gSites()*Ns*Gimpl::Nrep;
    std::cout << GridLogMessage << " unit ratio  : S "<<S1<<" on another gauge field "<<S2<<" per complex component "<<S1/dof<<" force norm2 "<<norm2(dSdU)<<std::endl;
    GRID_ASSERT(fabs(S1-S2) < 1.0e-8*fabs(S1));
    GRID_ASSERT(norm2(dSdU) < 1.0e-16);
    GRID_ASSERT(fabs(S1/dof-1.0) < 0.2);
  }
  std::cout << GridLogMessage << " "<<name<<" : all checks passed"<<std::endl;
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--coeff"));
  std::string path = GridCmdOptionPayload(argv,argv+argc,"--coeff");
  int Ls = 4;
  if ( GridCmdOptionExists(argv,argv+argc,"--Ls") ) {
    Ls = std::stoi(GridCmdOptionPayload(argv,argv+argc,"--Ls"));
  }

  // SIMD lanes run in the flat direction only; s leads and runs fastest
  Coordinate latt4 = GridDefaultLatt();
  Coordinate simd4({1,1,vComplex::Nsimd(),1});
  Coordinate mpi4  = GridDefaultMpi();
  GRID_ASSERT(latt4.size()==4);
  Coordinate latt5({Ls,latt4[0],latt4[1],latt4[2],latt4[3]});
  Coordinate simd5({1,1,1,vComplex::Nsimd(),1});
  Coordinate mpi5({1,mpi4[0],mpi4[1],mpi4[2],mpi4[3]});

  GridCartesianCrossIcosahedron EdgeGrid   (latt4,simd4,mpi4,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid (latt4,simd4,mpi4,IcosahedralVertices);
  GridCartesianCrossIcosahedron VertexGrid5(latt5,simd5,mpi5,IcosahedralVertices,1);

  std::vector<int> pseeds({1,2,3,4});
  std::vector<int> sseeds({5,6,7,8});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  IcosahedralCouplingFile File;
  File.Read(path);
  GRID_ASSERT(File.L==latt4[0]);

  RunChecks<IcosahedralU1Gimpl>          ("compact U(1)"    ,0.3,File,&VertexGrid,&EdgeGrid,&VertexGrid5,sRNG,pRNG);
  RunChecks<IcosahedralNonCompactU1Gimpl>("non-compact U(1)",0.3,File,&VertexGrid,&EdgeGrid,&VertexGrid5,sRNG,pRNG);
  RunChecks<IcosahedralSU3Gimpl>         ("SU(3)"           ,0.3,File,&VertexGrid,&EdgeGrid,&VertexGrid5,sRNG,pRNG);

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_cayley_force needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
