/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./HMC/S2xR_NonCompactU1.cc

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
#include <Grid/qcd/observables/S2xR_noncompact.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Non-compact U(1) pure gauge HMC on S2 x R
//
// Usage: S2xR_NonCompactU1 --grid L.L.Lt.10 [--ParameterFile file.xml]
//
// Lt must be a multiple of the SIMD width. The loop weights come from a coupling file
// (Grid configured with HDF5) or, with an empty CouplingFile, are uniform. Either way they
// are multiplied by TriangleScale and RectangleScale; RectangleScale = 0 decouples the slices.
//
// The action is Gaussian, so the trajectory length is cycled over TrajectoryLengths:
// at a fixed length a mode whose period divides the trajectory would keep its amplitude.
////////////////////////////////////////////////////////////////////////////////////////
struct S2xRNonCompactParameters: Serializable {
  GRID_SERIALIZABLE_CLASS_MEMBERS(S2xRNonCompactParameters,
				  std::string, CouplingFile,   // empty: uniform weights
				  RealD, UniformTriangle,      // uniform weight of every triangle
				  RealD, UniformRectangle,     // uniform weight of every rectangle
				  RealD, TriangleScale,
				  RealD, RectangleScale,
				  Integer, Trajectories,
				  Integer, Thermalisation,     // leading trajectories excluded from the averages
				  Integer, MDstepsPerUnit,     // integrator steps per unit trajectory length
				  std::vector<RealD>, TrajectoryLengths,
				  std::vector<int>, ParallelSeeds,
				  std::vector<int>, SerialSeeds);

  S2xRNonCompactParameters()
  {
    CouplingFile     = "";
    UniformTriangle  = 1.0;
    UniformRectangle = 1.0;
    TriangleScale    = 1.0;
    RectangleScale   = 1.0;
    Trajectories     = 300;
    Thermalisation   = 50;
    MDstepsPerUnit   = 16;
    TrajectoryLengths= std::vector<RealD>({3.0,1.86,1.14});
    ParallelSeeds    = std::vector<int>({1,2,3,4});
    SerialSeeds      = std::vector<int>({5,6,7,8});
  }
};

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                Field;
typedef Gimpl::ComplexField         ComplexField;
typedef Gimpl::TriangleWeightField  TriangleWeightField;
typedef Gimpl::RectangleWeightField RectangleWeightField;
typedef Representations<EmptyRep<Field> >    RepresentationPolicy;
typedef NoSmearing<Gimpl>                    SmearingPolicy;
typedef MinimumNorm2<Gimpl,SmearingPolicy,RepresentationPolicy> IntegratorType;

// Binned mean and error of history[first..] of one component
void MeanError(const std::vector<std::vector<RealD> > &history,int first,int o,RealD &mean,RealD &err)
{
  const int bin = 25;
  int nbin = (history.size()-first)/bin;
  RealD m  = 0.0;
  RealD m2 = 0.0;
  for(int b=0;b<nbin;b++){
    RealD binavg = 0.0;
    for(int i=0;i<bin;i++){
      binavg += history[first+b*bin+i][o];
    }
    binavg = binavg/bin;
    m  += binavg;
    m2 += binavg*binavg;
  }
  m  = m/nbin;
  m2 = m2/nbin;
  mean = m;
  err  = (nbin>1) ? std::sqrt((m2-m*m)/(nbin-1)) : 0.0;
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  S2xRNonCompactParameters Params;
  if ( GridCmdOptionExists(argv,argv+argc,"--ParameterFile") ) {
    std::string file = GridCmdOptionPayload(argv,argv+argc,"--ParameterFile");
    XmlReader Reader(file);
    read(Reader,"S2xRNonCompact",Params);
  }
  std::cout << GridLogMessage << "S2xR non-compact U(1) HMC parameters" << std::endl;
  std::cout << GridLogMessage << Params << std::endl;

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  GRID_ASSERT(latt_size[3]==IcosahedralPatches);
  const int L  = latt_size[0];
  const int Lt = latt_size[2];

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  std::cout << GridLogMessage << "S2xR volume: L "<<L<<" Lt "<<Lt
	    << " sphere sites "<<10*L*L+2
	    << " vertex sites "<<VertexGrid.lSites()
	    << " links "<<3*EdgeGrid.lSites()+VertexGrid.lSites()<<std::endl;

  ///////////////////////////////////////////////////////////
  // Loop weights
  ///////////////////////////////////////////////////////////
  TriangleWeightField  TriW(&EdgeGrid);
  RectangleWeightField RectW(&EdgeGrid);
  if ( Params.CouplingFile.size() > 0 ) {
#ifdef HAVE_HDF5
    IcosahedralCouplingFile File;
    File.Read(Params.CouplingFile);
    File.FillTriangleWeights (TriW ,Params.TriangleScale);
    File.FillRectangleWeights(RectW,Params.RectangleScale);
#else
    std::cout << GridLogError << "A coupling file needs Grid configured with HDF5" << std::endl;
    GRID_ASSERT(0);
#endif
  } else {
    ComplexField w(&EdgeGrid);
    w = Params.UniformTriangle*Params.TriangleScale;
    for(int k=0;k<Gimpl::Ntriangle;k++){
      PokeIndex<LorentzIndex>(TriW,w,k);
    }
    w = Params.UniformRectangle*Params.RectangleScale;
    for(int k=0;k<Gimpl::Nsphere;k++){
      PokeIndex<LorentzIndex>(RectW,w,k);
    }
  }

  ///////////////////////////////////////////////////////////
  // Exact values that need only the weights
  ///////////////////////////////////////////////////////////
  const int F = 20*L*L; // triangles per slice
  RealD exactS;
  RealD exactTheta2[2] = { 0.0, 0.0 };
  bool  decoupled = (Params.RectangleScale == 0.0);
  if ( decoupled ) {
    // independent slices; one constraint per slice: the triangle angles of a closed surface sum to zero
    Coordinate orthog(1);
    orthog[0] = 0;
    std::vector<TriangleWeightField::scalar_object> slice;
    GetSphereSlice(TriW,slice,orthog);
    RealD suminv = 0.0;
    for(size_t row=0;row<slice.size();row++){
      for(int k=0;k<2;k++){
	suminv += 1.0/real(slice[row](k)()());
      }
    }
    for(size_t row=0;row<slice.size();row++){
      for(int k=0;k<2;k++){
	RealD inv = 1.0/real(slice[row](k)()());
	exactTheta2[k] += inv*(1.0-inv/suminv)/slice.size();
      }
    }
    exactS = 0.5*Lt*(F-1);
  } else {
    exactS = 15.0*L*L*Lt; // half of ( links - gauge directions - Polyakov mode )
  }

  ///////////////////////////////////////////////////////////
  // HMC, cycling the trajectory length
  ///////////////////////////////////////////////////////////
  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);
  NonCompactU1S2xRGaugeAction<Gimpl> Action(1.0,&TriW,&RectW,&Support);

  ActionLevel<Field,RepresentationPolicy> Level(1);
  Level.push_back(&Action);
  ActionSet<Field,RepresentationPolicy> TheAction;
  TheAction.push_back(Level);
  SmearingPolicy Smearing;

  // The parallel RNG lives on the edge grid
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(Params.ParallelSeeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(Params.SerialSeeds);

  Field A(&VertexGrid);
  Gimpl::ColdConfiguration(pRNG,A);

  S2xRNonCompactLogger<Gimpl> Logger(&Action);
  std::vector<HmcObservable<Field> *> Observables;
  Observables.push_back(&Logger);

  int ncycle = Params.TrajectoryLengths.size();
  GRID_ASSERT(ncycle>0);
  std::vector<IntegratorType *> Integrators;
  std::vector<HybridMonteCarlo<IntegratorType> *> HMCs;
  for(int c=0;c<ncycle;c++){
    HMCparameters HMCpar;
    HMCpar.StartTrajectory    = 0;
    HMCpar.Trajectories       = 1;
    HMCpar.NoMetropolisUntil  = 0;
    HMCpar.MetropolisTest     = true;
    HMCpar.PerformRandomShift = false;
    HMCpar.StartingType       = "ColdStart";
    HMCpar.MD.name    = "MinimumNorm2";
    HMCpar.MD.MDsteps = (int)(Params.MDstepsPerUnit*Params.TrajectoryLengths[c])+1;
    HMCpar.MD.trajL   = Params.TrajectoryLengths[c];
    Integrators.push_back(new IntegratorType(&VertexGrid,HMCpar.MD,TheAction,Smearing));
    HMCs.push_back(new HybridMonteCarlo<IntegratorType>(HMCpar,*Integrators[c],sRNG,pRNG,Observables,A));
  }
  int total = Params.Thermalisation+Params.Trajectories;
  for(int traj=0;traj<total;traj++){
    HMCs[traj%ncycle]->evolve();
  }

  ///////////////////////////////////////////////////////////
  // Summary
  ///////////////////////////////////////////////////////////
  {
    std::vector<std::vector<RealD> > Sparts;
    for(size_t i=0;i<Logger.ActionHistory.size();i++){
      std::vector<RealD> s(3);
      s[0] = Logger.ActionHistory[i][0]+Logger.ActionHistory[i][1];
      s[1] = Logger.ActionHistory[i][2]+Logger.ActionHistory[i][3]+Logger.ActionHistory[i][4];
      s[2] = s[0]+s[1];
      Sparts.push_back(s);
    }
    int first = Params.Thermalisation;
    RealD mean;
    RealD err;
    MeanError(Sparts,first,2,mean,err);
    std::cout << GridLogMessage << "S2xR summary: < S > "<<mean<<" +/- "<<err<<" exact "<<exactS<<" deviation "<<(mean-exactS)/err<<" sigma"<<std::endl;
    MeanError(Sparts,first,0,mean,err);
    std::cout << GridLogMessage << "S2xR summary: < S triangle >  "<<mean<<" +/- "<<err<<std::endl;
    MeanError(Sparts,first,1,mean,err);
    std::cout << GridLogMessage << "S2xR summary: < S rectangle > "<<mean<<" +/- "<<err<<std::endl;
    const char *names[5] = { "tri0 ","tri1 ","rectX","rectY","rectD" };
    for(int o=0;o<5;o++){
      MeanError(Logger.Theta2History,first,o,mean,err);
      std::cout << GridLogMessage << "S2xR summary: < theta^2 > "<<names[o]<<" "<<mean<<" +/- "<<err;
      if ( decoupled && (o<2) ) {
	std::cout << " exact "<<exactTheta2[o]<<" deviation "<<(mean-exactTheta2[o])/err<<" sigma";
      }
      std::cout << std::endl;
    }
  }

  for(int c=0;c<ncycle;c++){
    delete HMCs[c];
    delete Integrators[c];
  }
  Grid_finalize();
}
