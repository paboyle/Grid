/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_S2xR_cayley_overlap.cc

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
// The effective 4D operator of the Cayley fermion on S2 x R against the sign function.
//
// For a random 4D source eta, a 5D solve gives
//
//   q = Export( M^-1 Import( eta ) )
//
// which must equal ( D_ov(m)^-1 - 1 ) eta / ( 1 - m ) with
//
//   D_ov(m) = (1+m)/2 + (1-m)/2 Gamma5 eps_Ls(H) ,  H = Gamma5 (b+c) D_W ( 2 + (b-c) D_W )^-1
//   eps_Ls(x) = ( (1+x)^Ls - (1-x)^Ls ) / ( (1+x)^Ls + (1-x)^Ls )
//
// computed here from the dense 4D Wilson matrix by diagonalising H. This tests the b, c
// coefficients, the chiral projectors, the wall terms and the source/solution convention together.
//
// Random gauge field; Shamir and one Mobius point. Usage: --grid L.L.Lt.10 --coeff <file.h5> [--Ls n]
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

typedef IcosahedralU1Gimpl Gimpl;
typedef Gimpl::Field             GaugeField;
typedef Gimpl::ComplexField      ComplexField;
typedef WilsonS2xRFermion<Gimpl> WilsonOperator;
typedef CayleyS2xRFermion<Gimpl> CayleyOperator;
typedef WilsonOperator::FermionField FermionField;
typedef WilsonOperator::LegField     LegField;

typedef Eigen::Matrix<ComplexD,4,4> Spin4;

Spin4 GammaMatrix(Gamma::Algebra a)
{
  SpinMatrix id;
  id = Zero();
  for(int s=0;s<Ns;s++){
    id()(s,s)() = ComplexD(1.0);
  }
  SpinMatrix g = Gamma(a)*id;
  Spin4 m;
  for(int i=0;i<Ns;i++){
    for(int j=0;j<Ns;j++){
      m(i,j) = g()(i,j)();
    }
  }
  return m;
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--coeff"));
  std::string path = GridCmdOptionPayload(argv,argv+argc,"--coeff");
  int Ls = 8;
  if ( GridCmdOptionExists(argv,argv+argc,"--Ls") ) {
    Ls = std::stoi(GridCmdOptionPayload(argv,argv+argc,"--Ls"));
  }

  Coordinate latt4 = GridDefaultLatt();
  Coordinate simd4({1,1,vComplex::Nsimd(),1});
  Coordinate mpi4  = GridDefaultMpi();
  GRID_ASSERT(latt4.size()==4);
  Coordinate latt5({Ls,latt4[0],latt4[1],latt4[2],latt4[3]});
  Coordinate simd5({1,1,1,vComplex::Nsimd(),1});
  Coordinate mpi5({1,mpi4[0],mpi4[1],mpi4[2],mpi4[3]});
  const int L  = latt4[0];
  const int Lt = latt4[2];

  GridCartesianCrossIcosahedron EdgeGrid   (latt4,simd4,mpi4,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid (latt4,simd4,mpi4,IcosahedralVertices);
  GridCartesianCrossIcosahedron VertexGrid5(latt5,simd5,mpi5,IcosahedralVertices,1);

  std::vector<int> pseeds({1,2,3,4});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  std::vector<int> sseeds({5,6,7,8});
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);

  IcosahedralCouplingFile File;
  File.Read(path);
  GRID_ASSERT(File.L==L);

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

  GaugeField U(&VertexGrid);
  Gimpl::HotConfiguration(pRNG,U);

  const RealD M5   = 1.0;
  const RealD mass = 0.1;
  WilsonOperator Dw(U,&Support,Geometry,-M5,0.0);

  const int nc = IcosahedralPatches*L*L;
  const int nv = nc+2;
  const int dof4 = nv*Lt*Ns;
  GRID_ASSERT(dof4 <= 1400);

  auto PeekF = [&] (const FermionField &F,int row,int t,FermionField::scalar_object &s) {
    if ( row < nc ) {
      Coordinate site({row%L,(row/L)%L,t,row/(L*L)});
      peekSite(s,F,site);
    } else {
      Coordinate orthog(1);
      orthog[0] = t;
      peekPole(s,F,orthog,(row==nc) ? South : North);
    }
  };
  auto PokeF = [&] (FermionField &F,int row,int t,const FermionField::scalar_object &s) {
    if ( row < nc ) {
      Coordinate site({row%L,(row/L)%L,t,row/(L*L)});
      pokeSite(s,F,site);
    } else {
      Coordinate orthog(1);
      orthog[0] = t;
      pokePole(s,F,orthog,(row==nc) ? South : North);
    }
  };
  auto Index4 = [&] (int row,int t,int spin) {
    return (row+nv*t)*Ns+spin;
  };
  auto ToDense = [&] (const FermionField &F) {
    Eigen::VectorXcd v(dof4);
    FermionField::scalar_object s;
    for(int t=0;t<Lt;t++){
      for(int row=0;row<nv;row++){
	PeekF(F,row,t,s);
	for(int i=0;i<Ns;i++){
	  v(Index4(row,t,i)) = s()(i)(0);
	}
      }
    }
    return v;
  };

  // Dense 4D Wilson matrix (mass -M5 included) and Gamma5
  Eigen::MatrixXcd W(dof4,dof4);
  {
    FermionField src(&VertexGrid);
    FermionField res(&VertexGrid);
    FermionField::scalar_object s;
    for(int t=0;t<Lt;t++){
      for(int row=0;row<nv;row++){
	for(int spin=0;spin<Ns;spin++){
	  src = Zero();
	  s = Zero();
	  s()(spin)(0) = ComplexD(1.0);
	  PokeF(src,row,t,s);
	  Dw.M(src,res);
	  W.col(Index4(row,t,spin)) = ToDense(res);
	}
      }
    }
  }
  Spin4 g5 = GammaMatrix(Gamma::Algebra::Gamma5);
  Eigen::MatrixXcd G5 = Eigen::MatrixXcd::Zero(dof4,dof4);
  for(int site=0;site<dof4/Ns;site++){
    for(int i=0;i<Ns;i++){
      for(int j=0;j<Ns;j++){
	G5(site*Ns+i,site*Ns+j) = g5(i,j);
      }
    }
  }
  Eigen::MatrixXcd One = Eigen::MatrixXcd::Identity(dof4,dof4);

  FermionField eta(&VertexGrid);
  gaussian(pRNG,eta);
  Eigen::VectorXcd eta_d = ToDense(eta);

  for(int point=0;point<2;point++){
    RealD b = (point==0) ? 1.0 : 1.5;
    RealD c = (point==0) ? 0.0 : 0.5;

    // Dense effective operator
    Eigen::MatrixXcd Hm = G5*((b+c)*W)*(2.0*One+(b-c)*W).inverse();
    RealD asym = (Hm-Hm.adjoint()).cwiseAbs().maxCoeff();
    Eigen::MatrixXcd Hs = 0.5*(Hm+Hm.adjoint());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> es(Hs);
    Eigen::VectorXd lam = es.eigenvalues();
    Eigen::VectorXcd eps(dof4);
    RealD lmin = 1.0e30;
    RealD lmax = 0.0;
    RealD worst_eps = 0.0;
    for(int i=0;i<dof4;i++){
      RealD x  = lam(i);
      RealD p  = std::pow(1.0+x,Ls);
      RealD q  = std::pow(1.0-x,Ls);
      eps(i)   = (p-q)/(p+q);
      lmin = std::min(lmin,fabs(x));
      lmax = std::max(lmax,fabs(x));
      worst_eps = std::max(worst_eps,fabs(fabs(real(eps(i)))-1.0));
    }
    Eigen::MatrixXcd Eps = es.eigenvectors()*eps.asDiagonal()*es.eigenvectors().adjoint();
    Eigen::MatrixXcd Dov = 0.5*(1.0+mass)*One + 0.5*(1.0-mass)*G5*Eps;
    Eigen::VectorXcd q_ref = (Dov.inverse()*eta_d - eta_d)/(1.0-mass);

    // Grid: 5D solve
    CayleyOperator Ddwf(&Dw,&VertexGrid5,b,c,mass);
    FermionField src5(&VertexGrid5);
    FermionField rhs5(&VertexGrid5);
    FermionField psi5(&VertexGrid5);
    FermionField q(&VertexGrid);
    Ddwf.ImportPhysicalSource(eta,src5);
    Ddwf.Mdag(src5,rhs5);
    S2xRMdagMOperator<CayleyOperator> MdagM(&Ddwf);
    ConjugateGradient<FermionField> CG(1.0e-12,20000);
    psi5 = Zero();
    CG(MdagM,rhs5,psi5);
    Ddwf.ExportPhysicalSolution(psi5,q);
    Eigen::VectorXcd q_grid = ToDense(q);

    RealD diff = (q_grid-q_ref).norm()/q_ref.norm();
    std::cout << GridLogMessage << " overlap    : b "<<b<<" c "<<c<<" Ls "<<Ls<<" m "<<mass<<" ; |H| in ["<<lmin<<","<<lmax<<"], H asymmetry "<<asym
	      <<", largest | |eps_Ls| - 1 | "<<worst_eps<<" ; | q_grid - q_ref | / | q_ref | "<<diff<<std::endl;
    GRID_ASSERT(asym < 1.0e-10);
    GRID_ASSERT(diff < 1.0e-8);
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_cayley_overlap needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
