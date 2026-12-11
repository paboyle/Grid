/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/forces/Test_S2xR_gauge_force.cc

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
#include <Grid/qcd/action/gauge/WilsonS2xRGaugeAction.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Single configuration checks of the S2 x R Wilson gauge action, for compact U(1) and SU(3)
//
//   lanes      : the rotated lane read agrees with the SIMD rotate
//   momenta    : kinetic energy 1/2 per generator per used link; unused pole slots zero
//   update     : links stay in the group; the update is reversible
//   invariance : S is gauge invariant with random loop weights
//   staples    : sum over links of Re tr(link x weighted staple) counts every weighted loop
//                three (triangle) or four (rectangle) times
//   force      : dS under U -> exp(eps X) U against deriv, for a global random X and for X
//                supported on one outer site and one link slot at a time
//
// Usage: --grid L.L.Lt.10 with Lt a multiple of the SIMD width
////////////////////////////////////////////////////////////////////////////////////////

template<class Field>
RealD LinkTraceSum(const Field &A,const Field &B,int Nlink)
{
  ComplexD s = 0.0;
  for(int mu=0;mu<Nlink;mu++){
    auto Amu = PeekIndex<LorentzIndex>(A,mu);
    auto Bmu = PeekIndex<LorentzIndex>(B,mu);
    s = s + TensorRemove(sum(trace(Amu*Bmu)));
  }
  return real(s);
}

template<class Gimpl>
void RunChecks(std::string name,GridBase *VertexGrid,GridBase *EdgeGrid,GridSerialRNG &sRNG,GridParallelRNG &pRNG)
{
  typedef typename Gimpl::Field                Field;
  typedef typename Gimpl::SphereGaugeField     SphereGaugeField;
  typedef typename Gimpl::LinkField            LinkField;
  typedef typename Gimpl::ComplexField         ComplexField;
  typedef typename Gimpl::TriangleWeightField  TriangleWeightField;
  typedef typename Gimpl::RectangleWeightField RectangleWeightField;
  typedef typename Gimpl::scalar_type          scalar_type;
  typedef typename Gimpl::Simd                 Simd;

  const int Nlink   = Gimpl::Nlink;
  const int Nsphere = Gimpl::Nsphere;
  const int Nrep    = Gimpl::Nrep;

  std::cout << GridLogMessage << "******************************************************"<<std::endl;
  std::cout << GridLogMessage << " Checks for "<<name<<std::endl;
  std::cout << GridLogMessage << "******************************************************"<<std::endl;

  IcosahedralSupport<Gimpl> Support(VertexGrid,EdgeGrid);

  int64_t cart_sites   = EdgeGrid->lSites();
  int64_t vertex_sites = VertexGrid->lSites();
  int64_t used_links   = Nsphere*cart_sites + vertex_sites;

  ///////////////////////////////////////////////////////////
  // Rotated lane read
  ///////////////////////////////////////////////////////////
  {
    LinkField a(VertexGrid);
    gaussian(pRNG,a);
    typedef typename LinkField::vector_object vobj;
    vobj x;
    {
      autoView(a_v,a,CpuRead);
      x = a_v[0];
    }
    const int Nsimd = Simd::Nsimd();
    for(int rot=0;rot<Nsimd;rot++){
      vobj r;
      rotate(r,x,rot);
      for(int lane=0;lane<Nsimd;lane++){
	auto diff = extractLane(lane,r) - rotatedLaneRead(x,rot,lane);
	GRID_ASSERT(norm2(diff)==0.0);
      }
    }
    std::cout << GridLogMessage << " lanes      : rotated lane read agrees with rotate"<<std::endl;
  }

  ///////////////////////////////////////////////////////////
  // Momenta
  ///////////////////////////////////////////////////////////
  Field P(VertexGrid);
  {
    Gimpl::generate_momenta(P,sRNG,pRNG);
    RealD KE     = -Gimpl::FieldSquareNorm(P)/HMC_MOMENTUM_DENOMINATOR;
    RealD ngen   = used_links*Gimpl::AlgebraDimension;
    RealD expect = 0.5*ngen;
    RealD sigma  = std::sqrt(0.5*ngen);
    std::cout << GridLogMessage << " momenta    : kinetic energy "<<KE<<" expect "<<expect<<" +/- "<<sigma<<std::endl;
    GRID_ASSERT(fabs(KE-expect) < 5.0*sigma);

    SphereGaugeField Ps(EdgeGrid);
    LinkField        Pt(VertexGrid);
    Gimpl::Split(P,Ps,Pt);
    RealD unused = norm2(P) - norm2(Ps) - norm2(Pt);
    std::cout << GridLogMessage << " momenta    : norm on unused pole slots "<<unused<<std::endl;
    GRID_ASSERT(fabs(unused) < 1.0e-12*norm2(P));

    Field Pp = Gimpl::projectForce(P);
    Pp = Pp - P;
    std::cout << GridLogMessage << " momenta    : deviation from the algebra "<<norm2(Pp)<<std::endl;
    GRID_ASSERT(norm2(Pp) < 1.0e-24*norm2(P));
  }

  ///////////////////////////////////////////////////////////
  // Field update
  ///////////////////////////////////////////////////////////
  Field U(VertexGrid);
  Gimpl::HotConfiguration(pRNG,U);
  {
    LinkField one(VertexGrid);
    scalar_type sone(1.0);
    one = sone;
    RealD defect = 0.0;
    for(int mu=0;mu<Nlink;mu++){
      LinkField Umu = PeekIndex<LorentzIndex>(U,mu);
      LinkField UUd = Umu*adj(Umu);
      UUd = UUd - one;
      defect += norm2(UUd);
    }
    std::cout << GridLogMessage << " update     : unitarity defect of a hot start "<<defect<<std::endl;
    GRID_ASSERT(defect < 1.0e-20*vertex_sites);

    Field Uref(VertexGrid);
    Uref = U;
    RealD ep = 0.1;
    Gimpl::update_field(P,U, ep);
    Field dU = U - Uref;
    RealD moved = norm2(dU);
    Gimpl::update_field(P,U,-ep);
    dU = U - Uref;
    std::cout << GridLogMessage << " update     : moved "<<moved<<" returned to within "<<norm2(dU)<<std::endl;
    GRID_ASSERT(moved > 1.0e-3*norm2(Uref));
    GRID_ASSERT(norm2(dU) < 1.0e-24*norm2(Uref));
    U = Uref;
  }

  ///////////////////////////////////////////////////////////
  // Random positive loop weights, varying in every direction
  ///////////////////////////////////////////////////////////
  TriangleWeightField  TriW(EdgeGrid);
  RectangleWeightField RectW(EdgeGrid);
  {
    ComplexField r(EdgeGrid);
    ComplexField half(EdgeGrid);
    half = 0.5;
    for(int k=0;k<Gimpl::Ntriangle;k++){
      random(pRNG,r);
      r = (r+conjugate(r))*0.5 + half;
      PokeIndex<LorentzIndex>(TriW,r,k);
    }
    for(int k=0;k<Nsphere;k++){
      random(pRNG,r);
      r = (r+conjugate(r))*0.5 + half;
      PokeIndex<LorentzIndex>(RectW,r,k);
    }
  }
  RealD beta = 1.0;
  WilsonS2xRGaugeAction<Gimpl> Action(beta,&TriW,&RectW,&Support);

  ///////////////////////////////////////////////////////////
  // Unit field
  ///////////////////////////////////////////////////////////
  {
    Field Uone(VertexGrid);
    Gimpl::ColdConfiguration(pRNG,Uone);
    RealD S0 = Action.S(Uone);
    std::cout << GridLogMessage << " invariance : S on the unit field "<<S0<<std::endl;
    GRID_ASSERT(fabs(S0) < 1.0e-9);
    GRID_ASSERT(fabs(Action.TriangleAverage(Uone) -1.0)<1.0e-12);
    GRID_ASSERT(fabs(Action.RectangleAverage(Uone)-1.0)<1.0e-12);
  }

  ///////////////////////////////////////////////////////////
  // Gauge invariance
  ///////////////////////////////////////////////////////////
  RealD S = Action.S(U);
  {
    Field V(VertexGrid);
    Gimpl::HotConfiguration(pRNG,V);
    LinkField g = PeekIndex<LorentzIndex>(V,Nsphere); // a random group element on every vertex

    SphereGaugeField Us(EdgeGrid);
    LinkField        Ut(VertexGrid);
    Gimpl::Split(U,Us,Ut);
    Support.GaugeTransform(g,Us,Ut);
    Field Ug(VertexGrid);
    Gimpl::Merge(Ug,Us,Ut,1.0);

    RealD Sg = Action.S(Ug);
    Field dU = Ug - U;
    std::cout << GridLogMessage << " invariance : S "<<S<<" transformed "<<Sg<<" diff "<<Sg-S<<" field moved "<<norm2(dU)<<std::endl;
    GRID_ASSERT(S > 1.0);
    GRID_ASSERT(norm2(dU) > 1.0e-3*norm2(U));
    GRID_ASSERT(fabs(Sg-S) < 1.0e-11*fabs(S));
  }

  ///////////////////////////////////////////////////////////
  // Staple counting
  ///////////////////////////////////////////////////////////
  Field dSdU(VertexGrid);
  Action.deriv(U,dSdU);
  {
    RealD sumWtri;
    RealD sumWtrtri;
    RealD sumWrect;
    RealD sumWtrrect;
    Action.TriangleSums (U,sumWtri ,sumWtrtri);
    Action.RectangleSums(U,sumWrect,sumWtrrect);

    ComplexD s = 0.0;
    for(int mu=0;mu<Nlink;mu++){
      auto dmu = PeekIndex<LorentzIndex>(dSdU,mu);
      s = s + TensorRemove(sum(trace(dmu)));
    }
    RealD got    = real(s);
    RealD expect = (0.5*beta/Nrep)*(3.0*sumWtrtri + 4.0*sumWtrrect);
    std::cout << GridLogMessage << " staples    : sum Re tr(link x staple) "<<got<<" expect "<<expect<<" diff "<<got-expect<<std::endl;
    GRID_ASSERT(fabs(got-expect) < 1.0e-11*(fabs(sumWtri)+fabs(sumWrect)));
  }

  ///////////////////////////////////////////////////////////
  // Force: symmetric difference of S under U -> exp(+-eps X) U against -2 eps Re tr( X dSdU )
  ///////////////////////////////////////////////////////////
  auto ForceCheck = [&] (const Field &X,RealD eps,RealD &predicted,RealD &measured) {
    Field Xc(VertexGrid);
    Xc = X;
    Field Up(VertexGrid);
    Field Um(VertexGrid);
    Up = U;
    Um = U;
    Gimpl::update_field(Xc,Up, eps);
    Gimpl::update_field(Xc,Um,-eps);
    measured  = 0.5*(Action.S(Up) - Action.S(Um));
    predicted = -2.0*eps*LinkTraceSum(X,dSdU,Nlink);
  };
  {
    RealD pred;
    RealD meas;
    RealD err[2];
    RealD eps[2] = { 1.0e-2, 1.0e-3 };
    for(int i=0;i<2;i++){
      ForceCheck(P,eps[i],pred,meas);
      err[i] = fabs(meas-pred)/fabs(pred);
      std::cout << GridLogMessage << " force      : global X eps "<<eps[i]<<" dS "<<meas<<" predicted "<<pred<<" relative error "<<err[i]<<std::endl;
    }
    GRID_ASSERT(err[1] < 1.0e-4);
    GRID_ASSERT(err[0]/err[1] > 30.0); // cubic truncation error, so about 100
  }
  {
    // X supported on one outer site (all of its SIMD lanes, so several time slices) and one link slot at a time.
    // Small lattices: every outer site. Larger lattices: every pole site, every site on a patch boundary
    // (all seams, pole neighbours and five-fold corners) in the first reduced time slice, and a sample of the rest.
    int64_t osites      = VertexGrid->oSites();
    int64_t cart_osites = VertexGrid->CartesianOsites();
    std::vector<int64_t> sites;
    if ( osites <= 400 ) {
      for(int64_t ss=0;ss<osites;ss++){
	sites.push_back(ss);
      }
    } else {
      const int tdim = 2;
      int L = EdgeGrid->_rdimensions[0];
      int64_t stride = cart_osites/100 + 1;
      for(int64_t ss=0;ss<cart_osites;ss++){
	Coordinate Coor;
	EdgeGrid->oCoorFromOindex(Coor,ss);
	bool boundary = (Coor[0]==0)||(Coor[0]==L-1)||(Coor[1]==0)||(Coor[1]==L-1);
	if ( (boundary && (Coor[tdim]==0)) || (ss%stride==0) ) {
	  sites.push_back(ss);
	}
      }
      for(int64_t ss=cart_osites;ss<osites;ss++){
	sites.push_back(ss);
      }
    }
    RealD eps     = 1.0e-3;
    RealD max_err = 0.0;
    int   checked = 0;
    Field X(VertexGrid);
    for(int64_t idx=0;idx<(int64_t)sites.size();idx++){
      int64_t ss = sites[idx];
      for(int mu=0;mu<Nlink;mu++){
	if ( (ss >= VertexGrid->CartesianOsites()) && (mu<Nsphere) ) {
	  continue; // unused slot
	}
	X = Zero();
	{
	  autoView(X_v,X,CpuWrite);
	  autoView(P_v,P,CpuRead);
	  X_v[ss](mu) = P_v[ss](mu);
	}
	RealD pred;
	RealD meas;
	ForceCheck(X,eps,pred,meas);
	RealD scale = eps*std::sqrt(norm2(X));
	RealD e = fabs(meas-pred)/scale;
	if ( e > max_err ) {
	  max_err = e;
	}
	if ( e > 1.0e-4 ) {
	  std::cout << GridLogMessage << " force      : FAIL osite "<<ss<<" slot "<<mu<<" dS "<<meas<<" predicted "<<pred<<std::endl;
	}
	checked++;
      }
    }
    std::cout << GridLogMessage << " force      : "<<checked<<" single outer site single slot checks on "<<sites.size()<<" of "<<osites<<" outer sites, worst error "<<max_err<<std::endl;
    GRID_ASSERT(max_err < 1.0e-4);
  }
  std::cout << GridLogMessage << " "<<name<<" : all checks passed"<<std::endl;
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();

  GRID_ASSERT(latt_size.size()==4);
  GRID_ASSERT(latt_size[3]==IcosahedralPatches);

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  // The parallel RNG lives on the edge grid
  std::vector<int> pseeds({1,2,3,4});
  std::vector<int> sseeds({5,6,7,8});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  RunChecks<IcosahedralU1Gimpl> ("compact U(1)",&VertexGrid,&EdgeGrid,sRNG,pRNG);
  RunChecks<IcosahedralSU3Gimpl>("SU(3)"       ,&VertexGrid,&EdgeGrid,sRNG,pRNG);

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}
