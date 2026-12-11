/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./HMC/S2xR_WilsonGauge.cc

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
#include <Grid/qcd/observables/S2xR_plaquette.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Pure gauge HMC on S2 x R with the Wilson action and uniform loop weights
//
// Usage: S2xR_WilsonGauge --grid L.L.Lt.10 [--ParameterFile file.xml]
//
// Lt must be a multiple of the SIMD width. Without a parameter file the defaults below run.
////////////////////////////////////////////////////////////////////////////////////////
struct S2xRHMCParameters: Serializable {
  GRID_SERIALIZABLE_CLASS_MEMBERS(S2xRHMCParameters,
				  std::string, Group,          // "U1" or "SU3"
				  RealD, BetaTriangle0,        // weight of triangles k=0
				  RealD, BetaTriangle1,        // weight of triangles k=1
				  RealD, BetaRectangle,        // weight of the sphere-flat rectangles
				  Integer, Trajectories,
				  Integer, Thermalisation,     // trajectories without Metropolis test
				  Integer, MDsteps,
				  RealD, TrajectoryLength,
				  std::vector<int>, ParallelSeeds,
				  std::vector<int>, SerialSeeds);

  S2xRHMCParameters()
  {
    Group            = "U1";
    BetaTriangle0    = 1.0;
    BetaTriangle1    = 1.0;
    BetaRectangle    = 1.0;
    Trajectories     = 100;
    Thermalisation   = 20;
    MDsteps          = 8;
    TrajectoryLength = 1.0;
    ParallelSeeds    = std::vector<int>({1,2,3,4});
    SerialSeeds      = std::vector<int>({5,6,7,8});
  }
};

template<class Gimpl>
void RunHMC(S2xRHMCParameters &Params,GridBase *VertexGrid,GridBase *EdgeGrid)
{
  typedef typename Gimpl::Field                Field;
  typedef typename Gimpl::ComplexField         ComplexField;
  typedef typename Gimpl::TriangleWeightField  TriangleWeightField;
  typedef typename Gimpl::RectangleWeightField RectangleWeightField;
  typedef Representations<EmptyRep<Field> >    RepresentationPolicy;
  typedef NoSmearing<Gimpl>                    SmearingPolicy;
  typedef MinimumNorm2<Gimpl,SmearingPolicy,RepresentationPolicy> IntegratorType;

  IcosahedralSupport<Gimpl> Support(VertexGrid,EdgeGrid);

  // Uniform weights
  TriangleWeightField  TriW(EdgeGrid);
  RectangleWeightField RectW(EdgeGrid);
  {
    ComplexField w(EdgeGrid);
    w = Params.BetaTriangle0;
    PokeIndex<LorentzIndex>(TriW,w,0);
    w = Params.BetaTriangle1;
    PokeIndex<LorentzIndex>(TriW,w,1);
    w = Params.BetaRectangle;
    for(int k=0;k<Gimpl::Nsphere;k++){
      PokeIndex<LorentzIndex>(RectW,w,k);
    }
  }
  WilsonS2xRGaugeAction<Gimpl> Action(1.0,&TriW,&RectW,&Support);

  ActionLevel<Field,RepresentationPolicy> Level(1);
  Level.push_back(&Action);
  ActionSet<Field,RepresentationPolicy> TheAction;
  TheAction.push_back(Level);
  SmearingPolicy Smearing;

  // The parallel RNG lives on the edge grid
  GridParallelRNG pRNG(EdgeGrid);
  pRNG.SeedFixedIntegers(Params.ParallelSeeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(Params.SerialSeeds);

  Field U(VertexGrid);
  Gimpl::HotConfiguration(pRNG,U);

  HMCparameters HMCpar;
  HMCpar.StartTrajectory    = 0;
  HMCpar.Trajectories       = Params.Trajectories;
  HMCpar.NoMetropolisUntil  = Params.Thermalisation;
  HMCpar.MetropolisTest     = true;
  HMCpar.PerformRandomShift = false;
  HMCpar.StartingType       = "HotStart";
  HMCpar.MD.name    = "MinimumNorm2";
  HMCpar.MD.MDsteps = Params.MDsteps;
  HMCpar.MD.trajL   = Params.TrajectoryLength;

  IntegratorType Integrator(VertexGrid,HMCpar.MD,TheAction,Smearing);

  S2xRPlaquetteLogger<Gimpl> Logger(&Action);
  std::vector<HmcObservable<Field> *> Observables;
  Observables.push_back(&Logger);

  HybridMonteCarlo<IntegratorType> HMC(HMCpar,Integrator,sRNG,pRNG,Observables,U);
  HMC.evolve();
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  S2xRHMCParameters Params;
  if ( GridCmdOptionExists(argv,argv+argc,"--ParameterFile") ) {
    std::string file = GridCmdOptionPayload(argv,argv+argc,"--ParameterFile");
    XmlReader Reader(file);
    read(Reader,"S2xRHMC",Params);
  }
  std::cout << GridLogMessage << "S2xR HMC parameters" << std::endl;
  std::cout << GridLogMessage << Params << std::endl;

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();

  GRID_ASSERT(latt_size.size()==4);
  GRID_ASSERT(latt_size[3]==IcosahedralPatches);

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  std::cout << GridLogMessage << "S2xR volume: L "<<latt_size[0]<<" Lt "<<latt_size[2]
	    << " sphere sites "<<10*latt_size[0]*latt_size[1]+2
	    << " vertex sites "<<VertexGrid.lSites()
	    << " links "<<3*EdgeGrid.lSites()+VertexGrid.lSites()<<std::endl;

  if ( Params.Group == "U1" ) {
    RunHMC<IcosahedralU1Gimpl>(Params,&VertexGrid,&EdgeGrid);
  } else if ( Params.Group == "SU3" ) {
    RunHMC<IcosahedralSU3Gimpl>(Params,&VertexGrid,&EdgeGrid);
  } else {
    std::cout << GridLogError << "Unknown group "<<Params.Group<<std::endl;
    GRID_ASSERT(0);
  }

  Grid_finalize();
}
