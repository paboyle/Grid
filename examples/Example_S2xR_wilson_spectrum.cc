/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./examples/Example_S2xR_wilson_spectrum.cc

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
// Free Wilson operator on S2 x R as slice blocks, for spectrum studies.
//
// With unit links the operator is invariant under translation in the flat direction,
//
//   (M psi)(t) = A0 psi(t) + F psi(t+1) + B psi(t-1)
//
// with A0 a dense matrix on one S2 slice and F, B diagonal in the site. On a plane wave
// exp(i k t), with k = (2n+1) pi / Lt for antiperiodic fermions, M acts as
//
//   D(k) = A0 + F exp(i k) + B exp(-i k)
//
// so the spectrum for any Lt is the union over k of the spectra of D(k).
//
// The blocks are read out of WilsonS2xRFermion::M column by column (sources on slice 1),
// checked against M applied to plane waves on this lattice, and written to a binary file:
//
//   int32   nv, Ns
//   double  mass_weight[nv]
//   double  kappa_t[nv]
//   double  position[nv][3]
//   complex A0[nv*Ns][nv*Ns]   row major, index = site*Ns + spin
//   complex F [nv][Ns][Ns]     row major
//   complex B [nv][Ns][Ns]     row major
//
// Usage: --grid L.L.Lt.10 --coeff <file.h5> --out <file.bin>     (Lt >= 4)
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

typedef IcosahedralU1Gimpl Gimpl;
typedef Gimpl::Field             GaugeField;
typedef Gimpl::ComplexField      ComplexField;
typedef WilsonS2xRFermion<Gimpl> WilsonOperator;
typedef WilsonOperator::FermionField FermionField;
typedef WilsonOperator::LegField     LegField;

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--coeff"));
  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--out"));
  std::string path = GridCmdOptionPayload(argv,argv+argc,"--coeff");
  std::string out  = GridCmdOptionPayload(argv,argv+argc,"--out");

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  const int L  = latt_size[0];
  const int Lt = latt_size[2];
  GRID_ASSERT(Lt>=4);

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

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

  // Free field, massless
  GaugeField U(&VertexGrid);
  Gimpl::ColdConfiguration(pRNG,U);
  WilsonOperator Dw(U,&Support,Geometry,0.0,0.0);

  const int nv  = File.Nvertex();
  const int dof = nv*Ns;
  typedef FermionField::scalar_object sobj;

  auto Slice = [&] (int t) {
    Coordinate orthog(1);
    orthog[0] = t;
    return orthog;
  };

  ///////////////////////////////////////////////////////////
  // Blocks, from sources on slice 1
  ///////////////////////////////////////////////////////////
  Eigen::MatrixXcd A0 = Eigen::MatrixXcd::Zero(dof,dof);
  Eigen::MatrixXcd F  = Eigen::MatrixXcd::Zero(dof,dof);
  Eigen::MatrixXcd B  = Eigen::MatrixXcd::Zero(dof,dof);
  FermionField src(&VertexGrid);
  FermionField res(&VertexGrid);
  std::vector<sobj> slice;
  std::vector<sobj> zero(nv);
  for(int row=0;row<nv;row++){
    zero[row] = Zero();
  }
  const int tsrc = 1;
  RealD leak = 0.0;
  for(int row=0;row<nv;row++){
    for(int spin=0;spin<Ns;spin++){
      // SetSphereSlice fills every slice: mask down to the source slice
      std::vector<sobj> point = zero;
      point[row]()(spin)(0) = ComplexD(1.0);
      SetSphereSlice(src,point);
      for(int t=0;t<Lt;t++){
	if ( t != tsrc ) {
	  Coordinate orthog = Slice(t);
	  for(int rr=0;rr<nv;rr++){
	    if ( rr < nv-2 ) {
	      Coordinate site({rr%L,(rr/L)%L,t,rr/(L*L)});
	      pokeSite(zero[rr],src,site);
	    }
	  }
	  pokePole(zero[nv-2],src,orthog,South);
	  pokePole(zero[nv-1],src,orthog,North);
	}
      }
      Dw.M(src,res);
      int col = row*Ns+spin;
      for(int t=0;t<Lt;t++){
	GetSphereSlice(res,slice,Slice(t));
	for(int rr=0;rr<nv;rr++){
	  for(int i=0;i<Ns;i++){
	    ComplexD v = slice[rr]()(i)(0);
	    if ( t==tsrc ) {
	      A0(rr*Ns+i,col) = v;
	    } else if ( t==tsrc-1 ) {
	      F(rr*Ns+i,col) = v;  // (M psi)(t) picks up psi(t+1)
	    } else if ( t==tsrc+1 ) {
	      B(rr*Ns+i,col) = v;
	    } else {
	      leak = std::max(leak,std::abs(v));
	    }
	  }
	}
      }
    }
  }
  // F and B are diagonal in the site
  RealD offsite = 0.0;
  for(int r=0;r<dof;r++){
    for(int c=0;c<dof;c++){
      if ( r/Ns != c/Ns ) {
	offsite = std::max(offsite,std::abs(F(r,c)));
	offsite = std::max(offsite,std::abs(B(r,c)));
      }
    }
  }
  std::cout << GridLogMessage << " blocks     : "<<dof<<" degrees of freedom per slice ; largest element beyond nearest slices "<<leak
	    <<" ; largest site off-diagonal flat hop "<<offsite<<std::endl;
  GRID_ASSERT(leak==0.0);
  GRID_ASSERT(offsite==0.0);

  ///////////////////////////////////////////////////////////
  // Plane waves on this lattice: M ( phi exp(i k t) ) = ( D(k) phi ) exp(i k t)
  ///////////////////////////////////////////////////////////
  {
    RealD worst = 0.0;
    for(int n=0;n<Lt;n++){
      RealD k = (2.0*n+1.0)*M_PI/Lt;
      Eigen::VectorXcd phi(dof);
      for(int i=0;i<dof;i++){
	ComplexD z;
	gaussian(sRNG,z);
	phi(i) = z;
      }
      Eigen::VectorXcd Dphi = (A0 + F*std::exp(ComplexD(0.0,k)) + B*std::exp(ComplexD(0.0,-k)))*phi;
      for(int t=0;t<Lt;t++){
	ComplexD ph = std::exp(ComplexD(0.0,k*t));
	Coordinate orthog = Slice(t);
	for(int rr=0;rr<nv;rr++){
	  sobj s;
	  for(int i=0;i<Ns;i++){
	    s()(i)(0) = phi(rr*Ns+i)*ph;
	  }
	  if ( rr < nv-2 ) {
	    Coordinate site({rr%L,(rr/L)%L,t,rr/(L*L)});
	    pokeSite(s,src,site);
	  } else {
	    pokePole(s,src,orthog,(rr==nv-2) ? South : North);
	  }
	}
      }
      Dw.M(src,res);
      for(int t=0;t<Lt;t++){
	ComplexD ph = std::exp(ComplexD(0.0,k*t));
	GetSphereSlice(res,slice,Slice(t));
	for(int rr=0;rr<nv;rr++){
	  for(int i=0;i<Ns;i++){
	    ComplexD v = slice[rr]()(i)(0);
	    worst = std::max(worst,std::abs(v-Dphi(rr*Ns+i)*ph));
	  }
	}
      }
    }
    std::cout << GridLogMessage << " plane wave : largest | M wave - D(k) wave | over the "<<Lt<<" antiperiodic momenta "<<worst<<std::endl;
    GRID_ASSERT(worst < 1.0e-12);
  }

  ///////////////////////////////////////////////////////////
  // Write
  ///////////////////////////////////////////////////////////
  {
    std::ofstream fout(out,std::ios::binary);
    GRID_ASSERT(fout.is_open());
    int32_t header[2] = {nv,Ns};
    fout.write((const char *)header,sizeof(header));
    fout.write((const char *)File.mass_weight.data(),nv*sizeof(RealD));
    fout.write((const char *)File.kappa_t.data(),nv*sizeof(RealD));
    fout.write((const char *)File.position.data(),3*nv*sizeof(RealD));
    for(int r=0;r<dof;r++){
      for(int c=0;c<dof;c++){
	ComplexD v = A0(r,c);
	fout.write((const char *)&v,sizeof(ComplexD));
      }
    }
    for(int pass=0;pass<2;pass++){
      Eigen::MatrixXcd &Hop = (pass==0) ? F : B;
      for(int rr=0;rr<nv;rr++){
	for(int i=0;i<Ns;i++){
	  for(int j=0;j<Ns;j++){
	    ComplexD v = Hop(rr*Ns+i,rr*Ns+j);
	    fout.write((const char *)&v,sizeof(ComplexD));
	  }
	}
      }
    }
    GRID_ASSERT(fout.good());
    std::cout << GridLogMessage << " written    : "<<out<<std::endl;
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Example_S2xR_wilson_spectrum needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
