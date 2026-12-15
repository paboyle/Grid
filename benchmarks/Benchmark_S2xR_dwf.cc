/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./benchmarks/Benchmark_S2xR_dwf.cc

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

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Speed of the Wilson and Cayley (domain wall) operators on S2 x R
//
// The geometry is synthetic, so that any L can be run without a coupling file: hop weight one
// on every present leg, unit modulus tangent and spin phases that differ leg by leg, unit
// site couplings. The arithmetic performed is that of a real geometry; the operator is not
// a discretisation of anything.
//
//   fingerprint : norm2 of M psi, Mdag psi for fixed seeds; the same numbers must come out of
//                 a CPU and a GPU build. The fields are made from uniform random numbers: Gaussian
//                 ones differ between C++ standard libraries, which return each pair in a different order
//   adjoint     : < phi , M psi > = < Mdag phi , psi > for the Wilson and Cayley operators
//   speed       : 5D sites per second and flop rate of the Wilson kernel on a 5D field, of the
//                 Cayley M, and of Mdag M
//
// Flops are counted for the arithmetic as coded (complex multiply 6, complex add 2, complex
// times real 2; gamma matrices, projectors and the wall sign free), with Nc the colour dimension:
//
//   sphere leg (six)  link times spinor 4 ( 8 Nc^2 - 2 Nc ), leg phases 16,
//                     spin rotation 56 Nc, tangent projection and weight 96 Nc
//   flat leg (two)    link times spinor 4 ( 8 Nc^2 - 2 Nc ), projection and weight 40 Nc
//   site              scale 8 Nc, diagonal 32 Nc
//   Wilson total      256 Nc^2 + 968 Nc + 96            (1320 for U(1), 5304 for SU(3))
//   fifth dimension   88 Nc per kernel call; the Cayley M has two calls and one field add, 184 Nc
//   Cayley M total    256 Nc^2 + 1152 Nc + 96           (1504 for U(1), 5856 for SU(3))
//
// The Wilson kernel applies the full spin structure to four component spinors leg by leg and
// carries its weights as complex numbers, so these counts are well above those of a
// spin-projected kernel; sites per second is the figure to compare between machines.
//
// Usage: --grid L.L.Lt.10 [--Ls n] [--ncall n]
////////////////////////////////////////////////////////////////////////////////////////

// Uniform random fermion, one s slice at a time from the 4D generator
template<class FermionField>
void UniformFermion(GridParallelRNG &pRNG,GridBase *VertexGrid,FermionField &psi)
{
  int Ls = IcosahedralFiveDimLs(VertexGrid,psi.Grid());
  FermionField psi4(VertexGrid);
  for(int s=0;s<Ls;s++){
    random(pRNG,psi4);
    IcosahedralInsertSlice(psi4,psi,s);
  }
}

template<class Gimpl>
void Benchmark(std::string name,GridBase *VertexGrid,GridBase *EdgeGrid,GridBase *VertexGrid5,int ncall,GridParallelRNG &pRNG)
{
  typedef typename Gimpl::Field        GaugeField;
  typedef typename Gimpl::ComplexField ComplexField;
  typedef typename Gimpl::scalar_type  scalar_type;
  typedef WilsonS2xRFermion<Gimpl>     WilsonOperator;
  typedef CayleyS2xRFermion<Gimpl>     CayleyOperator;
  typedef typename WilsonOperator::LegField     LegField;
  typedef typename WilsonOperator::FermionField FermionField;

  const int Nc   = Gimpl::Nrep;
  const int Nleg = Gimpl::Nleg;
  const int Nsphereleg = 2*Gimpl::Nsphere;

  std::cout << GridLogMessage << "******************************************************"<<std::endl;
  std::cout << GridLogMessage << " "<<name<<std::endl;
  std::cout << GridLogMessage << "******************************************************"<<std::endl;

  IcosahedralSupport<Gimpl> Support(VertexGrid,EdgeGrid);

  // Synthetic geometry
  LegField Kappa(VertexGrid);
  LegField Tangent(VertexGrid);
  LegField SpinPhase(VertexGrid);
  ComplexField H(VertexGrid);
  ComplexField MassWeight(VertexGrid);
  H          = scalar_type(1.0);
  MassWeight = scalar_type(1.0);
  {
    IcosahedralStencil &st = Support.NNvv;
    autoView(K_v,Kappa    ,CpuWrite);
    autoView(T_v,Tangent  ,CpuWrite);
    autoView(S_v,SpinPhase,CpuWrite);
    thread_for(ss,VertexGrid->oSites(),{
      for(int leg=0;leg<Nleg;leg++){
	RealD kappa = 1.0;
	if ( leg < Nsphereleg ) {
	  const IcosahedralStencilEntry *SE = st.GetHostEntry(leg,ss);
	  if ( SE->_missing_link ) {
	    kappa = 0.0;
	  }
	}
	RealD alpha = 0.3 + leg;
	RealD omega = 0.2*(leg+1);
	K_v[ss](leg) = scalar_type(kappa);
	T_v[ss](leg) = scalar_type(cos(alpha),sin(alpha));
	S_v[ss](leg) = scalar_type(cos(0.5*omega),sin(0.5*omega));
      }
    });
  }
  WilsonS2xRGeometry<Gimpl> Geometry;
  Geometry.Kappa      = &Kappa;
  Geometry.Tangent    = &Tangent;
  Geometry.SpinPhase  = &SpinPhase;
  Geometry.H          = &H;
  Geometry.MassWeight = &MassWeight;

  // Uniform random matrices projected on the group
  GaugeField U(VertexGrid);
  random(pRNG,U);
  Gimpl::Project(U);

  RealD M5   = 1.0;
  RealD mass = 0.1;
  RealD b    = 1.5;
  RealD c    = 0.5;
  WilsonOperator Dw(U,&Support,Geometry,-M5);
  CayleyOperator Ddwf(&Dw,VertexGrid5,b,c,mass);
  int Ls = Ddwf.Ls;

  FermionField psi(VertexGrid5);
  FermionField phi(VertexGrid5);
  FermionField Mpsi(VertexGrid5);
  FermionField Mdagphi(VertexGrid5);
  UniformFermion(pRNG,VertexGrid,psi);
  UniformFermion(pRNG,VertexGrid,phi);

  std::cout << GridLogMessage << std::setprecision(15);
  std::cout << GridLogMessage << " fingerprint : | psi |^2 "<<norm2(psi)<<" < phi , psi > "<<innerProduct(phi,psi)<<std::endl;
  {
    // Norms of unitary links are fixed numbers: the sum of the link traces tells two gauge fields apart
    ComplexD trU = 0.0;
    for(int mu=0;mu<Gimpl::Nlink;mu++){
      auto Umu = PeekIndex<LorentzIndex>(U,mu);
      trU = trU + TensorRemove(sum(trace(Umu)));
    }
    std::cout << GridLogMessage << " fingerprint : sum tr U "<<trU<<" | Kappa |^2 "<<norm2(Kappa)
	      <<" sum Tangent "<<TensorRemove(sum(PeekIndex<LorentzIndex>(Tangent,0)))
	      <<" sum SpinPhase "<<TensorRemove(sum(PeekIndex<LorentzIndex>(SpinPhase,0)))<<std::endl;
  }
  {
    Dw.M(psi,Mpsi);
    Dw.Mdag(phi,Mdagphi);
    ComplexD lhs = innerProduct(phi,Mpsi);
    ComplexD rhs = innerProduct(Mdagphi,psi);
    RealD err = abs(lhs-rhs)/abs(lhs);
    std::cout << GridLogMessage << " fingerprint : Wilson | M psi |^2 "<<norm2(Mpsi)<<" | Mdag phi |^2 "<<norm2(Mdagphi)<<std::endl;
    std::cout << GridLogMessage << " adjoint     : Wilson relative difference "<<err<<std::endl;
    GRID_ASSERT(err < 1.0e-10);
  }
  {
    Ddwf.M(psi,Mpsi);
    Ddwf.Mdag(phi,Mdagphi);
    ComplexD lhs = innerProduct(phi,Mpsi);
    ComplexD rhs = innerProduct(Mdagphi,psi);
    RealD err = abs(lhs-rhs)/abs(lhs);
    std::cout << GridLogMessage << " fingerprint : Cayley | M psi |^2 "<<norm2(Mpsi)<<" | Mdag phi |^2 "<<norm2(Mdagphi)<<std::endl;
    std::cout << GridLogMessage << " adjoint     : Cayley relative difference "<<err<<std::endl;
    GRID_ASSERT(err < 1.0e-10);
  }
  std::cout << GridLogMessage << std::setprecision(6);

  RealD sites5        = 1.0*VertexGrid5->gSites();
  RealD wilson_flops  = 256.0*Nc*Nc +  968.0*Nc + 96.0;
  RealD cayley_flops  = 256.0*Nc*Nc + 1152.0*Nc + 96.0;
  RealD bytes         = sites5*Ns*Nc*sizeof(scalar_type);
  std::cout << GridLogMessage << " speed       : "<<sites5<<" 5D sites, Ls "<<Ls<<", fermion field "<<bytes/1.0e9<<" GB, "<<ncall<<" calls"<<std::endl;

  auto Report = [&] (std::string what,RealD seconds,RealD flops_per_site) {
    RealD per_call = seconds/ncall;
    std::cout << GridLogMessage << " speed       : "<<what<<" "<<per_call*1.0e3<<" ms per call, "
	      <<sites5/per_call/1.0e6<<" M 5D sites/s, "
	      <<flops_per_site*sites5/per_call/1.0e9<<" Gflop/s"<<std::endl;
  };
  {
    Dw.M(psi,Mpsi); // warm up
    RealD t0 = usecond();
    for(int i=0;i<ncall;i++){
      Dw.M(psi,Mpsi);
    }
    RealD t1 = usecond();
    Report("Wilson M on the 5D field",(t1-t0)*1.0e-6,wilson_flops);
  }
  {
    Ddwf.M(psi,Mpsi);
    RealD t0 = usecond();
    for(int i=0;i<ncall;i++){
      Ddwf.M(psi,Mpsi);
    }
    RealD t1 = usecond();
    Report("Cayley M               ",(t1-t0)*1.0e-6,cayley_flops);
  }
  {
    Ddwf.MdagM(psi,Mpsi);
    RealD t0 = usecond();
    for(int i=0;i<ncall;i++){
      Ddwf.MdagM(psi,Mpsi);
    }
    RealD t1 = usecond();
    Report("Cayley Mdag M          ",(t1-t0)*1.0e-6,2.0*cayley_flops);
  }
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  int Ls    = 16;
  int ncall = 50;
  if ( GridCmdOptionExists(argv,argv+argc,"--Ls") ) {
    Ls = std::stoi(GridCmdOptionPayload(argv,argv+argc,"--Ls"));
  }
  if ( GridCmdOptionExists(argv,argv+argc,"--ncall") ) {
    ncall = std::stoi(GridCmdOptionPayload(argv,argv+argc,"--ncall"));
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

  std::cout << GridLogMessage << "Benchmark_S2xR_dwf: L "<<latt4[0]<<" Lt "<<latt4[2]<<" Ls "<<Ls
	    <<" ; "<<VertexGrid.gSites()<<" 4D vertex sites ; threads "<<GridThread::GetThreads()
	    <<" ; Nsimd "<<vComplex::Nsimd()<<std::endl;

  std::vector<int> pseeds({1,2,3,4});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);

  Benchmark<IcosahedralU1Gimpl> ("Compact U(1), Mobius b 1.5 c 0.5",&VertexGrid,&EdgeGrid,&VertexGrid5,ncall,pRNG);
  Benchmark<IcosahedralSU3Gimpl>("SU(3), Mobius b 1.5 c 0.5"       ,&VertexGrid,&EdgeGrid,&VertexGrid5,ncall,pRNG);

  std::cout << GridLogMessage << "Benchmark complete" << std::endl;
  Grid_finalize();
}
