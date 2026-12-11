/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_S2xR_fived_layout.cc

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
#include <Grid/qcd/utils/IcosahedralSupport.h>
#include <Grid/qcd/utils/IcosahedralFiveD.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Fifth dimension innermost on the icosahedral grids: grid ( Ls, L, L, Lt, 10 )
//
//   layout   : osite5 = Ls * osite4 + s for every outer site and lane, poles included
//   transfer : insert / extract of 4D slices; the norm of the 5D field is the sum over slices
//   random   : a 5D random field fills every pole site
//   stencil  : the 4D nearest neighbour stencil applied to the 5D field by index arithmetic
//              equals the same kernel applied to each 4D slice
//
// Usage: --grid L.L.Lt.10 [--Ls n]
////////////////////////////////////////////////////////////////////////////////////////

typedef IcosahedralU1Gimpl Gimpl;
typedef Gimpl::Simd Simd;
typedef Lattice<iScalar<iVector<iScalar<Simd>,Ns> > > FermionField;

// Sum of the eight neighbours, legs weighted 1..8. Ls = 1 on the 4D grid.
void NeighbourSum(IcosahedralStencil &st,GridBase *grid4,const FermionField &in,FermionField &out,int Ls)
{
  GRID_ASSERT(in.Grid()->oSites()==Ls*grid4->oSites());
  autoView(in_v ,in ,AcceleratorRead);
  autoView(out_v,out,AcceleratorWriteDiscard);
  autoView(st_v ,st ,AcceleratorRead);
  const int Nsimdm1 = Simd::Nsimd()-1;
  const int legTp = 6;
  const int legTm = 7;
  accelerator_for(sss,in.Grid()->oSites(),Simd::Nsimd(),{
    int sU = sss/Ls;
    int s  = sss%Ls;
    auto res = in_v(sss)();
    res = Zero();
    for(int leg=0;leg<8;leg++){
      auto SE = st_v.GetEntry(leg,sU);
      int rot = 0;
      if ( SE->_permute ) {
	rot = (leg==legTp) ? 1 : ( (leg==legTm) ? Nsimdm1 : 0 );
      }
      auto chi = coalescedReadRotate(in_v[Ls*SE->_offset+s](),rot);
      if ( !SE->_missing_link ) {
	res = res + chi*(RealD)(leg+1);
      }
    }
    coalescedWrite(out_v[sss](),res);
  });
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  int Ls = 8;
  if ( GridCmdOptionExists(argv,argv+argc,"--Ls") ) {
    Ls = std::stoi(GridCmdOptionPayload(argv,argv+argc,"--Ls"));
  }

  // SIMD lanes run in the flat direction only
  Coordinate latt4 = GridDefaultLatt();
  Coordinate simd4({1,1,vComplex::Nsimd(),1});
  Coordinate mpi4  = GridDefaultMpi();
  GRID_ASSERT(latt4.size()==4);
  Coordinate latt5({Ls,latt4[0],latt4[1],latt4[2],latt4[3]});
  Coordinate simd5({1,1,1,vComplex::Nsimd(),1});
  Coordinate mpi5({1,mpi4[0],mpi4[1],mpi4[2],mpi4[3]});
  const int Lt = latt4[2];

  GridCartesianCrossIcosahedron EdgeGrid   (latt4,simd4,mpi4,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid (latt4,simd4,mpi4,IcosahedralVertices);
  GridCartesianCrossIcosahedron EdgeGrid5  (latt5,simd5,mpi5,IcosahedralEdges,1);
  GridCartesianCrossIcosahedron VertexGrid5(latt5,simd5,mpi5,IcosahedralVertices,1);

  ///////////////////////////////////////////////////////////
  // Layout
  ///////////////////////////////////////////////////////////
  {
    GRID_ASSERT(IcosahedralFiveDimLs(&VertexGrid,&VertexGrid5)==Ls);
    GRID_ASSERT(IcosahedralFiveDimLs(&EdgeGrid,&EdgeGrid5)==Ls);
    int64_t bad = 0;
    for(int64_t ss=0;ss<VertexGrid5.CartesianOsites();ss++){
      for(int lane=0;lane<VertexGrid5.iSites();lane++){
	Coordinate c5;
	Coordinate c4;
	VertexGrid5.RankIndexToGlobalCoor(VertexGrid5.ThisRank(),ss,lane,c5);
	VertexGrid.RankIndexToGlobalCoor(VertexGrid.ThisRank(),ss/Ls,lane,c4);
	if ( c5[0] != ss%Ls ) {
	  bad++;
	}
	for(int d=0;d<4;d++){
	  if ( c5[d+1] != c4[d] ) {
	    bad++;
	  }
	}
      }
    }
    // Poles: every flat coordinate and both poles
    int64_t badpole = 0;
    for(int t=0;t<VertexGrid._rdimensions[2];t++){
      for(int s=0;s<Ls;s++){
	for(int north=0;north<2;north++){
	  int patch = north ? HemiPatches : 0;
	  Coordinate c4({0,0,t,patch});
	  Coordinate c5({s,0,0,t,patch});
	  int64_t p4 = VertexGrid.PoleSiteForOcoor(c4);
	  int64_t p5 = VertexGrid5.PoleSiteForOcoor(c5);
	  if ( p5 != Ls*p4+s ) {
	    badpole++;
	  }
	  if ( p5 < VertexGrid5.CartesianOsites() || p5 >= VertexGrid5.oSites() ) {
	    badpole++;
	  }
	}
      }
    }
    std::cout << GridLogMessage << " layout     : Ls "<<Ls<<" ; 4D outer sites "<<VertexGrid.oSites()<<" of which poles "
	      <<VertexGrid.oSites()-VertexGrid.CartesianOsites()<<" ; 5D outer sites "<<VertexGrid5.oSites()<<" of which poles "
	      <<VertexGrid5.oSites()-VertexGrid5.CartesianOsites()<<" ; coordinate mismatches "<<bad<<" pole mismatches "<<badpole<<std::endl;
    GRID_ASSERT(bad==0);
    GRID_ASSERT(badpole==0);
  }

  std::vector<int> seeds4({1,2,3,4});
  std::vector<int> seeds5({5,6,7,8});
  GridParallelRNG pRNG4(&EdgeGrid);
  pRNG4.SeedFixedIntegers(seeds4);
  GridParallelRNG pRNG5(&EdgeGrid5);
  pRNG5.SeedFixedIntegers(seeds5);

  ///////////////////////////////////////////////////////////
  // Transfer
  ///////////////////////////////////////////////////////////
  std::vector<FermionField> slices(Ls,&VertexGrid);
  FermionField psi5(&VertexGrid5);
  FermionField tmp4(&VertexGrid);
  {
    psi5 = Zero();
    RealD sum = 0.0;
    for(int s=0;s<Ls;s++){
      gaussian(pRNG4,slices[s]);
      sum += norm2(slices[s]);
      IcosahedralInsertSlice(slices[s],psi5,s);
    }
    RealD worst = 0.0;
    for(int s=0;s<Ls;s++){
      IcosahedralExtractSlice(tmp4,psi5,s);
      tmp4 = tmp4 - slices[s];
      worst = std::max(worst,norm2(tmp4));
    }
    RealD n5 = norm2(psi5);
    std::cout << GridLogMessage << " transfer   : round trip difference "<<worst<<" ; norm2 5D "<<n5<<" sum of slices "<<sum
	      <<" relative difference "<<std::abs(n5-sum)/sum<<std::endl;
    GRID_ASSERT(worst==0.0);
    GRID_ASSERT(std::abs(n5-sum) < 1.0e-13*sum);
  }

  ///////////////////////////////////////////////////////////
  // Random 5D field: every site filled, poles included
  ///////////////////////////////////////////////////////////
  {
    FermionField eta5(&VertexGrid5);
    gaussian(pRNG5,eta5);
    int64_t empty = 0;
    int64_t sites = 0;
    {
      autoView(eta_v,eta5,CpuRead);
      for(int64_t ss=0;ss<VertexGrid5.oSites();ss++){
	ExtractBuffer<FermionField::scalar_object> buf(Simd::Nsimd());
	extract(eta_v[ss],buf);
	for(int lane=0;lane<Simd::Nsimd();lane++){
	  sites++;
	  if ( norm2(buf[lane])==0.0 ) {
	    empty++;
	  }
	}
      }
    }
    RealD n = norm2(eta5);
    RealD expect = 2.0*Ns*sites; // unit variance per real component
    std::cout << GridLogMessage << " random     : "<<sites<<" sites, "<<empty<<" empty ; norm2 / expected "<<n/expect<<std::endl;
    GRID_ASSERT(empty==0);
    GRID_ASSERT(std::abs(n/expect-1.0) < 10.0/std::sqrt(2.0*Ns*sites));
  }

  ///////////////////////////////////////////////////////////
  // The 4D stencil on the 5D field
  ///////////////////////////////////////////////////////////
  {
    IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);
    FermionField res5(&VertexGrid5);
    FermionField res4(&VertexGrid);
    NeighbourSum(Support.NNvv,&VertexGrid,psi5,res5,Ls);
    RealD worst = 0.0;
    RealD size  = 0.0;
    for(int s=0;s<Ls;s++){
      NeighbourSum(Support.NNvv,&VertexGrid,slices[s],res4,1);
      size += norm2(res4);
      IcosahedralExtractSlice(tmp4,res5,s);
      tmp4 = tmp4 - res4;
      worst = std::max(worst,norm2(tmp4));
    }
    std::cout << GridLogMessage << " stencil    : 4D stencil on the 5D field against slice by slice, largest difference "<<worst
	      <<" (norm2 of result "<<size<<")"<<std::endl;
    GRID_ASSERT(size>0.0);
    GRID_ASSERT(worst==0.0);
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}
