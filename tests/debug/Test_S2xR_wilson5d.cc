/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_S2xR_wilson5d.cc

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
// The Wilson operator on S2 x R acting on a field with a fifth dimension (s innermost),
// through the shared kernels, against the same operator on each 4D slice.
//
//   M, Mdag   : 5D result equals the slice by slice result
//   adjoint   : < phi , M psi > = < Mdag phi , psi > on 5D fields
//   DhopDeriv : 5D link derivative equals the sum over slices
//
// Random gauge field. Usage: --grid L.L.Lt.10 --coeff <file.h5> [--Ls n]
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

template<class Gimpl>
void Run(const std::string &name,const IcosahedralCouplingFile &File,
	 GridCartesianCrossIcosahedron &EdgeGrid,GridCartesianCrossIcosahedron &VertexGrid,
	 GridCartesianCrossIcosahedron &VertexGrid5,int Ls)
{
  typedef typename Gimpl::Field        GaugeField;
  typedef typename Gimpl::ComplexField ComplexField;
  typedef WilsonS2xRFermion<Gimpl>     WilsonOperator;
  typedef typename WilsonOperator::FermionField FermionField;
  typedef typename WilsonOperator::LegField     LegField;

  std::vector<int> pseeds({1,2,3,4});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);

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

  GaugeField U(&VertexGrid);
  Gimpl::HotConfiguration(pRNG,U);

  WilsonOperator Dw(U,&Support,Geometry,-1.0,0.3);

  std::vector<FermionField> psi(Ls,&VertexGrid);
  std::vector<FermionField> phi(Ls,&VertexGrid);
  FermionField psi5(&VertexGrid5);
  FermionField phi5(&VertexGrid5);
  FermionField res5(&VertexGrid5);
  FermionField res4(&VertexGrid);
  FermionField tmp4(&VertexGrid);
  for(int s=0;s<Ls;s++){
    gaussian(pRNG,psi[s]);
    gaussian(pRNG,phi[s]);
    IcosahedralInsertSlice(psi[s],psi5,s);
    IcosahedralInsertSlice(phi[s],phi5,s);
  }
  GRID_ASSERT(Dw.FifthDimension(psi5)==Ls);
  GRID_ASSERT(Dw.FifthDimension(psi[0])==1);

  for(int dag=0;dag<2;dag++){
    if ( dag ) {
      Dw.Mdag(psi5,res5);
    } else {
      Dw.M(psi5,res5);
    }
    RealD worst = 0.0;
    RealD size  = 0.0;
    for(int s=0;s<Ls;s++){
      if ( dag ) {
	Dw.Mdag(psi[s],res4);
      } else {
	Dw.M(psi[s],res4);
      }
      size += norm2(res4);
      IcosahedralExtractSlice(tmp4,res5,s);
      tmp4 = tmp4 - res4;
      worst = std::max(worst,norm2(tmp4));
    }
    std::cout << GridLogMessage << " "<<name<<" "<<(dag ? "Mdag" : "M   ")<<" : 5D against slices, largest norm2 difference "<<worst
	      <<" (norm2 "<<size<<")"<<std::endl;
    GRID_ASSERT(size>0.0);
    GRID_ASSERT(worst==0.0);
  }
  {
    FermionField Mpsi(&VertexGrid5);
    FermionField Mdphi(&VertexGrid5);
    Dw.M(psi5,Mpsi);
    Dw.Mdag(phi5,Mdphi);
    ComplexD a = innerProduct(phi5,Mpsi);
    ComplexD b = innerProduct(Mdphi,psi5);
    std::cout << GridLogMessage << " "<<name<<" adjoint : "<<abs(a-b)/abs(a)<<std::endl;
    GRID_ASSERT(abs(a-b) < 1.0e-12*abs(a));
  }
  {
    GaugeField F5(&VertexGrid);
    GaugeField F4(&VertexGrid);
    GaugeField Fsum(&VertexGrid);
    Dw.DhopDeriv(psi5,phi5,F5);
    Fsum = Zero();
    for(int s=0;s<Ls;s++){
      Dw.DhopDeriv(psi[s],phi[s],F4);
      Fsum = Fsum + F4;
    }
    RealD size = norm2(Fsum);
    Fsum = Fsum - F5;
    RealD diff = norm2(Fsum);
    std::cout << GridLogMessage << " "<<name<<" deriv   : 5D against the sum over slices, norm2 difference "<<diff<<" relative "<<diff/size<<std::endl;
    GRID_ASSERT(size>0.0);
    GRID_ASSERT(diff < 1.0e-24*size);
  }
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

  GridCartesianCrossIcosahedron EdgeGrid   (latt4,simd4,mpi4,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid (latt4,simd4,mpi4,IcosahedralVertices);
  GridCartesianCrossIcosahedron VertexGrid5(latt5,simd5,mpi5,IcosahedralVertices,1);

  IcosahedralCouplingFile File;
  File.Read(path);
  GRID_ASSERT(File.L==latt4[0]);

  Run<IcosahedralU1Gimpl>          ("U(1) compact    ",File,EdgeGrid,VertexGrid,VertexGrid5,Ls);
  Run<IcosahedralNonCompactU1Gimpl>("U(1) non-compact",File,EdgeGrid,VertexGrid,VertexGrid5,Ls);
  Run<IcosahedralSU3Gimpl>         ("SU(3)           ",File,EdgeGrid,VertexGrid,VertexGrid5,Ls);

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_wilson5d needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
