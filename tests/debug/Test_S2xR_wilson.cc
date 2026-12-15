/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_S2xR_wilson.cc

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
// Single configuration checks of the Wilson operator on S2 x R with supplied couplings
//
//   geometry   : the supplied fields satisfy the spin connection relations (tolerance 1e-12)
//   adjoint    : < phi , M psi > = < Mdag phi , psi > on a random gauge field
//   Gamma5     : Gamma5 M Gamma5 = Mdag
//   covariance : M[U^g] g psi = g M[U] psi under a random gauge transform
//   reference  : every matrix element of M against a dense matrix assembled in this file from the
//                file's numbers with explicit 4x4 spin matrices (small lattices)
//
// Usage: --grid L.L.Lt.10 --coeff <file.h5>
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

typedef IcosahedralU1Gimpl Gimpl;
typedef Gimpl::Field             GaugeField;
typedef Gimpl::SphereGaugeField  SphereGaugeField;
typedef Gimpl::LinkField         LinkField;
typedef Gimpl::ComplexField      ComplexField;
typedef Gimpl::DoubledGaugeField DoubledGaugeField;
typedef WilsonS2xRFermion<Gimpl> WilsonOperator;
typedef WilsonOperator::FermionField FermionField;
typedef WilsonOperator::LegField     LegField;

typedef Eigen::Matrix<ComplexD,4,4> Spin4;

// Explicit spin matrix of a Grid gamma, through the matrix (not the vector) multiplication routines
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

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  const int L  = latt_size[0];
  const int Lt = latt_size[2];

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  std::vector<int> pseeds({1,2,3,4});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);

  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);

  ///////////////////////////////////////////////////////////
  // Supplied couplings
  ///////////////////////////////////////////////////////////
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

  RealD mass          = -1.0; // domain wall height, Grid sign
  RealD weighted_mass = 0.3;
  WilsonOperator Dw(U,&Support,Geometry,mass,weighted_mass);

  ///////////////////////////////////////////////////////////
  // Geometry
  ///////////////////////////////////////////////////////////
  {
    auto d = Dw.CheckGeometry();
    std::cout << GridLogMessage << " geometry   : kappa symmetry "<<d.symmetric<<" modulus "<<d.modulus<<" transporter "<<d.transporter
	      <<" tetrad "<<d.tetrad<<" | sum |theta| - 4 pi | "<<d.holonomy_sum<<" bad triangles "<<d.holonomy_bad
	      <<" non-positive kappa "<<d.nonpositive<<std::endl;
    const RealD tol = 1.0e-12;
    GRID_ASSERT(d.symmetric   < tol);
    GRID_ASSERT(d.modulus     < tol);
    GRID_ASSERT(d.transporter < tol);
    GRID_ASSERT(d.tetrad      < tol);
    GRID_ASSERT(d.holonomy_sum< tol*4.0*M_PI*100.0);
    GRID_ASSERT(d.holonomy_bad==0);
    GRID_ASSERT(d.nonpositive ==0);
  }

  ///////////////////////////////////////////////////////////
  // Adjoint and Gamma5 hermiticity
  ///////////////////////////////////////////////////////////
  FermionField psi(&VertexGrid);
  FermionField phi(&VertexGrid);
  gaussian(pRNG,psi);
  gaussian(pRNG,phi);
  FermionField Mpsi(&VertexGrid);
  FermionField Mdphi(&VertexGrid);
  Dw.M(psi,Mpsi);
  Dw.Mdag(phi,Mdphi);
  {
    ComplexD a = innerProduct(phi,Mpsi);
    ComplexD b = innerProduct(Mdphi,psi);
    RealD scale = std::sqrt(norm2(phi)*norm2(Mpsi));
    std::cout << GridLogMessage << " adjoint    : <phi,M psi> "<<a<<" <Mdag phi,psi> "<<b<<" relative difference "<<abs(a-b)/scale<<std::endl;
    GRID_ASSERT(abs(a-b) < 1.0e-13*scale);
    GRID_ASSERT(norm2(Mpsi) > 1.0e-3*norm2(psi));
  }
  {
    Gamma G5(Gamma::Algebra::Gamma5);
    FermionField tmp(&VertexGrid);
    FermionField g5Mg5(&VertexGrid);
    FermionField Mdpsi(&VertexGrid);
    tmp = G5*psi;
    Dw.M(tmp,g5Mg5);
    tmp = G5*g5Mg5;
    Dw.Mdag(psi,Mdpsi);
    tmp = tmp - Mdpsi;
    std::cout << GridLogMessage << " Gamma5     : | G5 M G5 psi - Mdag psi |^2 / | Mdag psi |^2 "<<norm2(tmp)/norm2(Mdpsi)<<std::endl;
    GRID_ASSERT(norm2(tmp) < 1.0e-24*norm2(Mdpsi));
  }

  ///////////////////////////////////////////////////////////
  // Gauge covariance
  ///////////////////////////////////////////////////////////
  {
    GaugeField V(&VertexGrid);
    Gimpl::HotConfiguration(pRNG,V);
    LinkField g = PeekIndex<LorentzIndex>(V,Gimpl::Nsphere); // a random phase on every vertex

    SphereGaugeField Us(&EdgeGrid);
    LinkField        Ut(&VertexGrid);
    Gimpl::Split(U,Us,Ut);
    Support.GaugeTransform(g,Us,Ut);
    GaugeField Ug(&VertexGrid);
    Gimpl::Merge(Ug,Us,Ut,1.0);

    WilsonOperator Dwg(Ug,&Support,Geometry,mass,weighted_mass);
    FermionField gpsi(&VertexGrid);
    FermionField lhs(&VertexGrid);
    FermionField rhs(&VertexGrid);
    gpsi = g*psi;
    Dwg.M(gpsi,lhs);
    rhs = g*Mpsi;
    lhs = lhs - rhs;
    GaugeField dU = Ug - U;
    std::cout << GridLogMessage << " covariance : field moved "<<norm2(dU)<<" defect "<<norm2(lhs)/norm2(rhs)<<std::endl;
    GRID_ASSERT(norm2(dU) > 1.0e-3*norm2(U));
    GRID_ASSERT(norm2(lhs) < 1.0e-24*norm2(rhs));
  }

  ///////////////////////////////////////////////////////////
  // Dense reference, assembled here from the file's numbers
  ///////////////////////////////////////////////////////////
  const int nc = IcosahedralPatches*L*L;
  const int nv = nc+2;
  int64_t dof = (int64_t)nv*Lt*Ns;
  if ( dof <= 1400 ) {
    Spin4 one = Spin4::Identity();
    Spin4 gx  = GammaMatrix(Gamma::Algebra::GammaX);
    Spin4 gy  = GammaMatrix(Gamma::Algebra::GammaY);
    Spin4 gz  = GammaMatrix(Gamma::Algebra::GammaZ);

    // neighbour rows from Grid's stencil, slice of reduced flat coordinate zero
    auto OsiteOfRow = [&] (int row) {
      if ( row < nc ) {
	Coordinate ocoor({row%L,(row/L)%L,0,row/(L*L)});
	return (int64_t)VertexGrid.oIndex(ocoor);
      }
      Coordinate pole({0,0,0,(row==nc) ? 0 : HemiPatches});
      return (int64_t)VertexGrid.PoleSiteForOcoor(pole);
    };
    std::map<int64_t,int> row_of_osite;
    for(int row=0;row<nv;row++){
      row_of_osite[OsiteOfRow(row)] = row;
    }
    auto Peek = [&] (const DoubledGaugeField &F,int row,int t,DoubledGaugeField::scalar_object &s) {
      if ( row < nc ) {
	Coordinate site({row%L,(row/L)%L,t,row/(L*L)});
	peekSite(s,F,site);
      } else {
	Coordinate orthog(1);
	orthog[0] = t;
	peekPole(s,F,orthog,(row==nc) ? South : North);
      }
    };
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
    auto Index = [&] (int row,int t,int spin) {
      return (row+nv*t)*Ns+spin;
    };

    // Links on every leg, without the boundary phase: double store here
    GaugeField Ulink(&VertexGrid);
    Gimpl::MatterLinks(U,Ulink);
    SphereGaugeField Us(&EdgeGrid);
    LinkField        Ut(&VertexGrid);
    Gimpl::Split(Ulink,Us,Ut);
    DoubledGaugeField Uds(&VertexGrid);
    Support.DoubleStore(Us,Ut,Uds);

    Eigen::MatrixXcd Mref = Eigen::MatrixXcd::Zero(dof,dof);
    for(int t=0;t<Lt;t++){
      for(int row=0;row<nv;row++){
	DoubledGaugeField::scalar_object links;
	Peek(Uds,row,t,links);
	RealD sumk = 0.0;
	for(int leg=0;leg<6;leg++){
	  RealD k = File.kappa[row*6+leg];
	  sumk += k;
	  if ( k==0.0 ) {
	    continue;
	  }
	  RealD a = File.alpha[row*6+leg];
	  RealD w = File.omega[row*6+leg];
	  Spin4 edotg = cos(a)*gx + sin(a)*gy;
	  Spin4 Omega = cos(0.5*w)*one - sin(0.5*w)*(gx*gy);
	  Spin4 hop   = -0.5*k*(one-edotg)*Omega;
	  int nbr = row_of_osite[Support.NNvv.GetHostEntry(leg,OsiteOfRow(row))->_offset];
	  ComplexD link = links(leg)()(0,0);
	  for(int i=0;i<Ns;i++){
	    for(int j=0;j<Ns;j++){
	      Mref(Index(row,t,i),Index(nbr,t,j)) += std::complex<double>(hop(i,j)*link);
	    }
	  }
	}
	RealD kt = File.kappa_t[row];
	{
	  int tp = (t+1)%Lt;
	  RealD sign = (t==Lt-1) ? -1.0 : 1.0; // antiperiodic
	  Spin4 hop = -0.5*kt*(one-gz);
	  ComplexD link = links(6)()(0,0);
	  for(int i=0;i<Ns;i++){
	    for(int j=0;j<Ns;j++){
	      Mref(Index(row,t,i),Index(row,tp,j)) += std::complex<double>(sign*hop(i,j)*link);
	    }
	  }
	}
	{
	  int tm = (t+Lt-1)%Lt;
	  RealD sign = (t==0) ? -1.0 : 1.0;
	  Spin4 hop = -0.5*kt*(one+gz);
	  ComplexD link = links(7)()(0,0);
	  for(int i=0;i<Ns;i++){
	    for(int j=0;j<Ns;j++){
	      Mref(Index(row,t,i),Index(row,tm,j)) += std::complex<double>(sign*hop(i,j)*link);
	    }
	  }
	}
	RealD diag = File.h[row]*sumk + kt + mass + weighted_mass*File.mass_weight[row];
	for(int i=0;i<Ns;i++){
	  Mref(Index(row,t,i),Index(row,t,i)) += diag;
	}
      }
    }

    // Grid's matrix, column by column
    Eigen::MatrixXcd Mgrid(dof,dof);
    FermionField src(&VertexGrid);
    FermionField res(&VertexGrid);
    for(int t=0;t<Lt;t++){
      for(int row=0;row<nv;row++){
	for(int spin=0;spin<Ns;spin++){
	  src = Zero();
	  FermionField::scalar_object s;
	  s = Zero();
	  s()(spin)(0) = ComplexD(1.0);
	  PokeF(src,row,t,s);
	  Dw.M(src,res);
	  for(int tt=0;tt<Lt;tt++){
	    for(int rr=0;rr<nv;rr++){
	      PeekF(res,rr,tt,s);
	      for(int i=0;i<Ns;i++){
		Mgrid(Index(rr,tt,i),Index(row,t,spin)) = s()(i)(0);
	      }
	    }
	  }
	}
      }
    }
    RealD diff = (Mgrid-Mref).cwiseAbs().maxCoeff();
    RealD size = Mref.cwiseAbs().maxCoeff();
    int64_t nonzero = (Mref.cwiseAbs().array() > 0.0).count();
    std::cout << GridLogMessage << " reference  : "<<dof<<" x "<<dof<<" matrix, "<<nonzero<<" non-zero elements, largest "<<size
	      <<" ; largest difference from Grid "<<diff<<std::endl;
    GRID_ASSERT(diff < 1.0e-13*size);
  } else {
    std::cout << GridLogMessage << " reference  : skipped, "<<dof<<" degrees of freedom"<<std::endl;
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_wilson needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
