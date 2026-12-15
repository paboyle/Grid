/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_S2xR_cayley.cc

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
// Single configuration checks of the Cayley operator on S2 x R
//
//   adjoint    : < phi , M psi > = < Mdag phi , psi > with complex s dependent b, c and a complex wall mass field
//   reflection : ( Gamma5 R ) M ( Gamma5 R ) = Mdag for b = 1, c = 0 and a real wall mass field (R: s -> Ls-1-s).
//                For c != 0 (real uniform b, c) the hermitian combination is D_-^-1 M, D_- = 1 - c D_W:
//                ( Gamma5 R ) M ( Gamma5 R ) D_-^dag = D_-^dag Mdag
//   reference  : every matrix element of M and Mdag against a dense matrix assembled here as
//                  ( W x 1 ) ( B + C S ) + 1 - S
//                from the dense 4D Wilson matrix W (read out of the 4D operator, itself checked in
//                Test_S2xR_wilson) and explicit chiral projectors and wall terms (small lattices)
//
// Random gauge field. Usage: --grid L.L.Lt.10 --coeff <file.h5> [--Ls n]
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
  int Ls = 4;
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

  RealD M5 = 1.0;
  WilsonOperator Dw(U,&Support,Geometry,-M5,0.0);

  // Complex s dependent coefficients and a complex wall mass field
  std::vector<ComplexD> bs(Ls);
  std::vector<ComplexD> cs(Ls);
  for(int s=0;s<Ls;s++){
    ComplexD z;
    gaussian(sRNG,z);
    bs[s] = ComplexD(1.5,0.0)+0.2*z;
    gaussian(sRNG,z);
    cs[s] = ComplexD(0.5,0.0)+0.2*z;
  }
  ComplexField WallMass(&VertexGrid);
  gaussian(pRNG,WallMass);
  CayleyOperator Dgen(&Dw,&VertexGrid5,bs,cs,WallMass);

  // The slices of a 5D field
  auto Reflect = [&] (const FermionField &in,FermionField &out) {
    FermionField tmp(&VertexGrid);
    for(int s=0;s<Ls;s++){
      IcosahedralExtractSlice(tmp,in,s);
      IcosahedralInsertSlice(tmp,out,Ls-1-s);
    }
  };
  auto Random5 = [&] (FermionField &f) {
    FermionField tmp(&VertexGrid);
    for(int s=0;s<Ls;s++){
      gaussian(pRNG,tmp);
      IcosahedralInsertSlice(tmp,f,s);
    }
  };

  FermionField psi(&VertexGrid5);
  FermionField phi(&VertexGrid5);
  Random5(psi);
  Random5(phi);

  ///////////////////////////////////////////////////////////
  // Adjoint
  ///////////////////////////////////////////////////////////
  {
    FermionField Mpsi(&VertexGrid5);
    FermionField Mdphi(&VertexGrid5);
    Dgen.M(psi,Mpsi);
    Dgen.Mdag(phi,Mdphi);
    ComplexD a = innerProduct(phi,Mpsi);
    ComplexD b = innerProduct(Mdphi,psi);
    RealD scale = std::sqrt(norm2(phi)*norm2(Mpsi));
    std::cout << GridLogMessage << " adjoint    : <phi,M psi> "<<a<<" <Mdag phi,psi> "<<b<<" relative difference "<<abs(a-b)/scale<<std::endl;
    GRID_ASSERT(abs(a-b) < 1.0e-13*scale);
    GRID_ASSERT(norm2(Mpsi) > 1.0e-3*norm2(psi));
  }

  ///////////////////////////////////////////////////////////
  // Reflection hermiticity: Shamir, real wall mass field
  ///////////////////////////////////////////////////////////
  {
    ComplexField RealMass(&VertexGrid);
    RealMass = real(WallMass);
    {
      RealD b = 1.0;
      RealD c = 0.0;
      std::vector<ComplexD> bu(Ls,ComplexD(b));
      std::vector<ComplexD> cu(Ls,ComplexD(c));
      CayleyOperator Dsym(&Dw,&VertexGrid5,bu,cu,RealMass);
      Gamma G5(Gamma::Algebra::Gamma5);
      FermionField tmp(&VertexGrid5);
      FermionField tmp2(&VertexGrid5);
      FermionField lhs(&VertexGrid5);
      FermionField rhs(&VertexGrid5);
      tmp = G5*psi;
      Reflect(tmp,tmp2);
      Dsym.M(tmp2,tmp);
      tmp2 = G5*tmp;
      Reflect(tmp2,lhs);
      Dsym.Mdag(psi,rhs);
      lhs = lhs - rhs;
      std::cout << GridLogMessage << " reflection : b "<<b<<" c "<<c<<" | G5 R M G5 R psi - Mdag psi |^2 / | Mdag psi |^2 "<<norm2(lhs)/norm2(rhs)<<std::endl;
      GRID_ASSERT(norm2(lhs) < 1.0e-24*norm2(rhs));
    }
    // Mobius: D_-^-1 M is Gamma5 R hermitian, tested as ( G5 R ) M ( G5 R ) D_-^dag = D_-^dag Mdag
    {
      RealD b = 1.5;
      RealD c = 0.5;
      std::vector<ComplexD> bu(Ls,ComplexD(b));
      std::vector<ComplexD> cu(Ls,ComplexD(c));
      CayleyOperator Dsym(&Dw,&VertexGrid5,bu,cu,RealMass);
      Gamma G5(Gamma::Algebra::Gamma5);
      FermionField tmp(&VertexGrid5);
      FermionField tmp2(&VertexGrid5);
      FermionField lhs(&VertexGrid5);
      FermionField rhs(&VertexGrid5);
      Dsym.Dminus(psi,tmp,1);
      tmp2 = G5*tmp;
      Reflect(tmp2,tmp);
      Dsym.M(tmp,tmp2);
      tmp = G5*tmp2;
      Reflect(tmp,lhs);
      Dsym.Mdag(psi,tmp);
      Dsym.Dminus(tmp,rhs,1);
      lhs = lhs - rhs;
      std::cout << GridLogMessage << " reflection : b "<<b<<" c "<<c<<" | G5 R M G5 R Dminus^dag psi - Dminus^dag Mdag psi |^2 / | . |^2 "<<norm2(lhs)/norm2(rhs)<<std::endl;
      GRID_ASSERT(norm2(lhs) < 1.0e-24*norm2(rhs));
    }
  }

  ///////////////////////////////////////////////////////////
  // Dense reference
  ///////////////////////////////////////////////////////////
  const int nc = IcosahedralPatches*L*L;
  const int nv = nc+2;
  const int dof4 = nv*Lt*Ns;
  const int64_t dof5 = (int64_t)dof4*Ls;
  if ( dof5 <= 3000 ) {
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
    auto PeekM = [&] (int row,int t) {
      ComplexField::scalar_object s;
      if ( row < nc ) {
	Coordinate site({row%L,(row/L)%L,t,row/(L*L)});
	peekSite(s,WallMass,site);
      } else {
	Coordinate orthog(1);
	orthog[0] = t;
	peekPole(s,WallMass,orthog,(row==nc) ? South : North);
      }
      return ComplexD(s()()());
    };
    auto Index4 = [&] (int row,int t,int spin) {
      return (row+nv*t)*Ns+spin;
    };

    // Dense 4D Wilson matrix from the 4D operator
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
	    for(int tt=0;tt<Lt;tt++){
	      for(int rr=0;rr<nv;rr++){
		PeekF(res,rr,tt,s);
		for(int i=0;i<Ns;i++){
		  W(Index4(rr,tt,i),Index4(row,t,spin)) = s()(i)(0);
		}
	      }
	    }
	  }
	}
      }
    }
    // S, ( B + C S ) and W x 1 with 5D index = 4D index * Ls + s
    Spin4 one = Spin4::Identity();
    Spin4 g5  = GammaMatrix(Gamma::Algebra::Gamma5);
    Spin4 Pp  = 0.5*(one+g5);
    Spin4 Pm  = 0.5*(one-g5);
    Eigen::MatrixXcd Smat  = Eigen::MatrixXcd::Zero(dof5,dof5);
    Eigen::MatrixXcd BCS   = Eigen::MatrixXcd::Zero(dof5,dof5);
    Eigen::MatrixXcd Wfull = Eigen::MatrixXcd::Zero(dof5,dof5);
    for(int t=0;t<Lt;t++){
      for(int row=0;row<nv;row++){
	ComplexD m = PeekM(row,t);
	for(int s=0;s<Ls;s++){
	  int su = (s+1)%Ls;
	  int sl = (s+Ls-1)%Ls;
	  ComplexD wu = (s==Ls-1) ? -m : ComplexD(1.0);
	  ComplexD wl = (s==0   ) ? -m : ComplexD(1.0);
	  for(int i=0;i<Ns;i++){
	    for(int j=0;j<Ns;j++){
	      Smat(Index4(row,t,i)*Ls+s,Index4(row,t,j)*Ls+su) += std::complex<double>(wu*Pm(i,j));
	      Smat(Index4(row,t,i)*Ls+s,Index4(row,t,j)*Ls+sl) += std::complex<double>(wl*Pp(i,j));
	    }
	  }
	}
      }
    }
    for(int64_t r=0;r<dof5;r++){
      int s = r%Ls;
      BCS.row(r) = std::complex<double>(cs[s])*Smat.row(r);
      BCS(r,r)  += std::complex<double>(bs[s]);
    }
    for(int r=0;r<dof4;r++){
      for(int c=0;c<dof4;c++){
	for(int s=0;s<Ls;s++){
	  Wfull(r*Ls+s,c*Ls+s) = W(r,c);
	}
      }
    }
    Eigen::MatrixXcd Mref = Wfull*BCS + Eigen::MatrixXcd::Identity(dof5,dof5) - Smat;

    // Grid's matrices, column by column
    Eigen::MatrixXcd Mgrid(dof5,dof5);
    Eigen::MatrixXcd Mdgrid(dof5,dof5);
    {
      FermionField src4(&VertexGrid);
      FermionField res4(&VertexGrid);
      FermionField src(&VertexGrid5);
      FermionField res(&VertexGrid5);
      FermionField::scalar_object sp;
      for(int dag=0;dag<2;dag++){
	Eigen::MatrixXcd &Out = dag ? Mdgrid : Mgrid;
	for(int t=0;t<Lt;t++){
	  for(int row=0;row<nv;row++){
	    for(int spin=0;spin<Ns;spin++){
	      src4 = Zero();
	      sp = Zero();
	      sp()(spin)(0) = ComplexD(1.0);
	      PokeF(src4,row,t,sp);
	      for(int s=0;s<Ls;s++){
		src = Zero();
		IcosahedralInsertSlice(src4,src,s);
		if ( dag ) {
		  Dgen.Mdag(src,res);
		} else {
		  Dgen.M(src,res);
		}
		int64_t col = (int64_t)Index4(row,t,spin)*Ls+s;
		for(int ss=0;ss<Ls;ss++){
		  IcosahedralExtractSlice(res4,res,ss);
		  for(int tt=0;tt<Lt;tt++){
		    for(int rr=0;rr<nv;rr++){
		      PeekF(res4,rr,tt,sp);
		      for(int i=0;i<Ns;i++){
			Out((int64_t)Index4(rr,tt,i)*Ls+ss,col) = sp()(i)(0);
		      }
		    }
		  }
		}
	      }
	    }
	  }
	}
      }
    }
    RealD size  = Mref.cwiseAbs().maxCoeff();
    RealD diff  = (Mgrid-Mref).cwiseAbs().maxCoeff();
    RealD diffd = (Mdgrid-Mref.adjoint()).cwiseAbs().maxCoeff();
    int64_t nonzero = (Mref.cwiseAbs().array() > 0.0).count();
    std::cout << GridLogMessage << " reference  : "<<dof5<<" x "<<dof5<<" matrix, "<<nonzero<<" non-zero elements, largest "<<size
	      <<" ; largest difference from Grid, M "<<diff<<" Mdag "<<diffd<<std::endl;
    GRID_ASSERT(diff  < 1.0e-13*size);
    GRID_ASSERT(diffd < 1.0e-13*size);
  } else {
    std::cout << GridLogMessage << " reference  : skipped, "<<dof5<<" degrees of freedom"<<std::endl;
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_cayley needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
