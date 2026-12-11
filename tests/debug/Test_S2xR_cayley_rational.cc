/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_S2xR_cayley_rational.cc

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
// Single configuration checks of the one flavour rational ratio action with the Cayley operator
// on S2 x R
//
//   range     : largest and smallest eigenvalue of Mdag M and Vdag V (power and inverse power
//               iteration); the approximation interval is set from them and printed
//   powers    : Mdag M ( R_{-1/2} )^2 x = x ,  ( R_{1/4} )^4 x = Vdag V x ,  R_{-1/4} R_{1/4} x = x
//   heatbath  : after refresh S = eta^dag eta, with eta drawn again from an identically seeded generator
//   unit ratio: V = M gives S = eta^dag eta on any gauge field and no force
//   two = 1+1 : phi^dag V ( Mdag M )^-1 Vdag phi (the two flavour ratio action) equals the one
//               flavour form with the approximation of x^{-1/2} applied twice, on the same vector
//
// Random gauge field; Shamir and one Mobius point. Usage: --grid L.L.Lt.10 --coeff <file.h5> [--Ls n]
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                Field;
typedef Gimpl::ComplexField         ComplexField;
typedef WilsonS2xRFermion<Gimpl>    WilsonOperator;
typedef CayleyS2xRFermion<Gimpl>    CayleyOperator;
typedef WilsonOperator::LegField    LegField;
typedef CayleyOperator::FermionField FermionField;
typedef S2xRMdagMOperator<CayleyOperator> HermitianOperator;
typedef OneFlavourRationalRatioS2xRPseudoFermionAction<CayleyOperator> RationalAction;

// Largest and smallest eigenvalue of a positive Hermitian operator
void SpectralRange(HermitianOperator &HermOp,GridBase *grid,GridParallelRNG &pRNG,GridBase *VertexGrid,RealD &lmin,RealD &lmax)
{
  FermionField x(grid);
  FermionField y(grid);
  S2xRGaussianPseudoFermion(pRNG,VertexGrid,x);
  lmax = 0.0;
  for(int i=0;i<200;i++){
    x = x*(1.0/std::sqrt(norm2(x)));
    HermOp.HermOp(x,y);
    lmax = real(innerProduct(x,y));
    x = y;
  }
  S2xRGaussianPseudoFermion(pRNG,VertexGrid,x);
  ConjugateGradient<FermionField> CG(1.0e-8,20000,false);
  lmin = 0.0;
  for(int i=0;i<12;i++){
    x = x*(1.0/std::sqrt(norm2(x)));
    y = Zero();
    CG(HermOp,x,y);
    lmin = 1.0/real(innerProduct(x,y));
    x = y;
  }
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

  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);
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

  Field U(&VertexGrid);
  Field U2(&VertexGrid);
  Gimpl::RandomConfiguration(pRNG,U ,0.3,1);
  Gimpl::RandomConfiguration(pRNG,U2,0.3,1);

  RealD M5   = 1.0;
  RealD mass = 0.1;
  WilsonOperator Dw(U,&Support,Geometry,-M5);

  for(int point=0;point<2;point++){
    RealD b = (point==0) ? 1.0 : 1.5;
    RealD c = (point==0) ? 0.0 : 0.5;
    std::cout << GridLogMessage << "******************************************************"<<std::endl;
    std::cout << GridLogMessage << " One flavour rational ratio: b "<<b<<" c "<<c<<" Ls "<<Ls<<" m "<<mass<<std::endl;
    std::cout << GridLogMessage << "******************************************************"<<std::endl;

    CayleyOperator Ddwf(&Dw,&VertexGrid5,b,c,mass);
    CayleyOperator Dpv (&Dw,&VertexGrid5,b,c,1.0);
    HermitianOperator MdagM(&Ddwf);
    HermitianOperator VdagV(&Dpv);

    Dw.ImportGauge(U);
    RealD mlo;
    RealD mhi;
    RealD vlo;
    RealD vhi;
    SpectralRange(MdagM,&VertexGrid5,pRNG,&VertexGrid,mlo,mhi);
    SpectralRange(VdagV,&VertexGrid5,pRNG,&VertexGrid,vlo,vhi);
    std::cout << GridLogMessage << " range      : Mdag M in ["<<mlo<<","<<mhi<<"] ; Vdag V in ["<<vlo<<","<<vhi<<"]"<<std::endl;
    GRID_ASSERT(mlo > 0.0);
    GRID_ASSERT(vlo > 0.0);

    OneFlavourRationalParams Params;
    Params.lo              = 0.25*std::min(mlo,vlo);
    Params.hi              = 1.5 *std::max(mhi,vhi);
    Params.MaxIter         = 20000;
    Params.tolerance       = 1.0e-12;
    Params.mdtolerance     = 1.0e-12;
    Params.degree          = 14;
    Params.precision       = 64;
    Params.BoundsCheckFreq = 1;
    RationalAction Rational(&Dpv,&Ddwf,Params);
    std::cout << Rational.LogParameters();

    FermionField x(&VertexGrid5);
    FermionField y(&VertexGrid5);
    FermionField z(&VertexGrid5);
    S2xRGaussianPseudoFermion(pRNG,&VertexGrid,x);
    {
      ConjugateGradientMultiShift<FermionField> NegHalf(Params.MaxIter,Rational.PowerNegHalf);
      NegHalf(MdagM,x,y);
      NegHalf(MdagM,y,z);
      MdagM.HermOp(z,y);
      y = y - x;
      RealD err = std::sqrt(norm2(y)/norm2(x));
      std::cout << GridLogMessage << " powers     : | Mdag M ( R_{-1/2} )^2 x - x | / | x | "<<err<<std::endl;
      GRID_ASSERT(err < 1.0e-8);
    }
    {
      ConjugateGradientMultiShift<FermionField> Quarter(Params.MaxIter,Rational.PowerQuarter);
      Quarter(VdagV,x,y);
      Quarter(VdagV,y,z);
      Quarter(VdagV,z,y);
      Quarter(VdagV,y,z);
      VdagV.HermOp(x,y);
      z = z - y;
      RealD err = std::sqrt(norm2(z)/norm2(y));
      std::cout << GridLogMessage << " powers     : | ( R_{1/4} )^4 x - Vdag V x | / | Vdag V x | "<<err<<std::endl;
      GRID_ASSERT(err < 1.0e-8);
    }
    {
      ConjugateGradientMultiShift<FermionField> Quarter(Params.MaxIter,Rational.PowerQuarter);
      ConjugateGradientMultiShift<FermionField> NegQuarter(Params.MaxIter,Rational.PowerNegQuarter);
      Quarter(MdagM,x,y);
      NegQuarter(MdagM,y,z);
      z = z - x;
      RealD err = std::sqrt(norm2(z)/norm2(x));
      std::cout << GridLogMessage << " powers     : | R_{-1/4} R_{1/4} x - x | / | x | "<<err<<std::endl;
      GRID_ASSERT(err < 1.0e-8);
    }
    {
      // The generator of the test is copied by reseeding: the same eta comes out twice
      std::vector<int> hseeds({21,22,23,24});
      GridParallelRNG hRNG(&EdgeGrid);
      hRNG.SeedFixedIntegers(hseeds);
      FermionField eta(&VertexGrid5);
      S2xRGaussianPseudoFermion(hRNG,&VertexGrid,eta);
      RealD eta2 = norm2(eta);
      hRNG.SeedFixedIntegers(hseeds);
      Rational.refresh(U,sRNG,hRNG);
      RealD S = Rational.S(U);
      std::cout << GridLogMessage << " heatbath   : S "<<S<<" eta^dag eta "<<eta2<<" relative difference "<<fabs(S-eta2)/eta2<<std::endl;
      GRID_ASSERT(fabs(S-eta2) < 1.0e-8*eta2);
    }
    {
      // phi^dag V ( Mdag M )^-1 Vdag phi two ways
      FermionField phi(&VertexGrid5);
      S2xRGaussianPseudoFermion(pRNG,&VertexGrid,phi);
      TwoFlavourRatioS2xRPseudoFermionAction<CayleyOperator> Two(&Dpv,&Ddwf,1.0e-12,1.0e-12,20000);
      Two.Phi = phi;
      RealD S2 = Two.S(U);
      Dw.ImportGauge(U);
      Dpv.Mdag(phi,x);
      ConjugateGradientMultiShift<FermionField> NegHalf(Params.MaxIter,Rational.PowerNegHalf);
      NegHalf(MdagM,x,y);
      RealD S11 = norm2(y);
      std::cout << GridLogMessage << " two = 1+1  : two flavour ratio S "<<S2<<" ; | ( Mdag M )^{-1/2} Vdag phi |^2 "<<S11
		<<" relative difference "<<fabs(S2-S11)/S2<<std::endl;
      GRID_ASSERT(fabs(S2-S11) < 1.0e-8*S2);
    }
    {
      Params.BoundsCheckFreq = 0;
      RationalAction Unit(&Ddwf,&Ddwf,Params);
      std::vector<int> hseeds({31,32,33,34});
      GridParallelRNG hRNG(&EdgeGrid);
      hRNG.SeedFixedIntegers(hseeds);
      FermionField eta(&VertexGrid5);
      S2xRGaussianPseudoFermion(hRNG,&VertexGrid,eta);
      RealD eta2 = norm2(eta);
      hRNG.SeedFixedIntegers(hseeds);
      Unit.refresh(U,sRNG,hRNG);
      RealD S1 = Unit.S(U);
      RealD S2 = Unit.S(U2);
      Field dSdU(&VertexGrid);
      Unit.deriv(U,dSdU);
      std::cout << GridLogMessage << " unit ratio : S "<<S1<<" on another gauge field "<<S2<<" eta^dag eta "<<eta2<<" force norm2 "<<norm2(dSdU)<<std::endl;
      GRID_ASSERT(fabs(S1-eta2) < 1.0e-8*eta2);
      GRID_ASSERT(fabs(S2-eta2) < 1.0e-8*eta2);
      GRID_ASSERT(norm2(dSdU) < 1.0e-12);
    }
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_cayley_rational needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
