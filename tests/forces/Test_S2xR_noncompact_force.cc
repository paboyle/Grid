/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/forces/Test_S2xR_noncompact_force.cc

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
#include <Grid/qcd/action/gauge/NonCompactU1S2xRGaugeAction.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Single configuration checks of the non-compact U(1) gauge action on S2 x R
//
//   policy     : momenta, the field stays anti-Hermitian, additive update is reversible
//   loops      : every multiplicative loop of the links exp(A) equals exp(i x additive loop angle),
//                site by site: fixes each sign, seam, pole and corner of the additive kernels
//                against the tested multiplicative ones
//   flux       : the triangle angles of the closed surface sum to zero
//   invariance : loop angles unchanged, site by site, under A -> A + d(lambda), and under a
//                shift of all flat links of a time slice (the Polyakov mode)
//   force      : S is exactly quadratic, so the finite difference is exact for any step;
//                checked globally and for every outer site and link slot
//   Gauss law  : the force has no component along a gauge direction
//   null space : the Hessian has exactly (10 L^2 + 2) Lt flat directions (small lattices)
//
// Usage: --grid L.L.Lt.10 with Lt a multiple of the SIMD width
////////////////////////////////////////////////////////////////////////////////////////

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                Field;
typedef Gimpl::SphereGaugeField     SphereGaugeField;
typedef Gimpl::LinkField            LinkField;
typedef Gimpl::ComplexField         ComplexField;
typedef Gimpl::TriangleWeightField  TriangleWeightField;
typedef Gimpl::RectangleWeightField RectangleWeightField;

const int Nlink   = Gimpl::Nlink;
const int Nsphere = Gimpl::Nsphere;

RealD LinkTraceSum(const Field &A,const Field &B)
{
  ComplexD s = 0.0;
  for(int mu=0;mu<Nlink;mu++){
    auto Amu = PeekIndex<LorentzIndex>(A,mu);
    auto Bmu = PeekIndex<LorentzIndex>(B,mu);
    s = s + TensorRemove(sum(trace(Amu*Bmu)));
  }
  return real(s);
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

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
  std::vector<int> sseeds({5,6,7,8});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);

  int64_t cart_sites   = EdgeGrid.lSites();
  int64_t vertex_sites = VertexGrid.lSites();
  int64_t used_links   = Nsphere*cart_sites + vertex_sites;
  Complex ci(0.0,1.0);

  ///////////////////////////////////////////////////////////
  // Policy
  ///////////////////////////////////////////////////////////
  Field P(&VertexGrid);
  Field A(&VertexGrid);
  {
    Gimpl::generate_momenta(P,sRNG,pRNG);
    RealD KE     = -Gimpl::FieldSquareNorm(P)/HMC_MOMENTUM_DENOMINATOR;
    RealD expect = 0.5*used_links;
    RealD sigma  = std::sqrt(0.5*used_links);
    std::cout << GridLogMessage << " policy     : kinetic energy "<<KE<<" expect "<<expect<<" +/- "<<sigma<<std::endl;
    GRID_ASSERT(fabs(KE-expect) < 5.0*sigma);

    Gimpl::ColdConfiguration(pRNG,A);
    GRID_ASSERT(norm2(A)==0.0);
    Gimpl::HotConfiguration(pRNG,A);

    Field Aref(&VertexGrid);
    Aref = A;
    Gimpl::update_field(P,A, 0.37);
    Field dA = A - Aref;
    RealD moved = norm2(dA);
    Gimpl::update_field(P,A,-0.37);
    dA = A - Aref;
    std::cout << GridLogMessage << " policy     : moved "<<moved<<" returned to within "<<norm2(dA)<<std::endl;
    GRID_ASSERT(moved > 1.0e-3*norm2(Aref));
    GRID_ASSERT(norm2(dA) < 1.0e-26*norm2(Aref));
    A = Aref;

    // Anti-Hermitian, and nothing in the unused pole slots
    RealD herm = 0.0;
    for(int mu=0;mu<Nlink;mu++){
      LinkField Amu = PeekIndex<LorentzIndex>(A,mu);
      LinkField sym = Amu + adj(Amu);
      herm += norm2(sym);
    }
    SphereGaugeField As(&EdgeGrid);
    LinkField        At(&VertexGrid);
    Gimpl::Split(A,As,At);
    RealD unused = norm2(A) - norm2(As) - norm2(At);
    std::cout << GridLogMessage << " policy     : Hermitian part "<<herm<<" norm on unused pole slots "<<unused<<" field norm "<<norm2(A)<<std::endl;
    GRID_ASSERT(herm==0.0);
    GRID_ASSERT(fabs(unused) < 1.0e-12*norm2(A));
  }

  ///////////////////////////////////////////////////////////
  // Loops: multiplicative loop of exp(A) = exp(i x additive loop angle)
  ///////////////////////////////////////////////////////////
  for(int pass=0;pass<2;pass++){
    RealD width = (pass==0) ? 3.0 : 300.0;
    Field B(&VertexGrid);
    Gimpl::RandomConfiguration(pRNG,B,width,1);
    Field U(&VertexGrid);
    Gimpl::MatterLinks(B,U);

    SphereGaugeField Bs(&EdgeGrid);
    LinkField        Bt(&VertexGrid);
    SphereGaugeField Us(&EdgeGrid);
    LinkField        Ut(&VertexGrid);
    Gimpl::Split(B,Bs,Bt);
    Gimpl::Split(U,Us,Ut);

    // unit modulus links
    LinkField one(&VertexGrid);
    one = Complex(1.0);
    RealD unit = 0.0;
    for(int mu=0;mu<Nlink;mu++){
      LinkField Umu = PeekIndex<LorentzIndex>(U,mu);
      LinkField d   = Umu*adj(Umu) - one;
      unit += norm2(d);
    }

    std::vector<ComplexField> ang(5,&EdgeGrid);
    std::vector<ComplexField> plq(5,&EdgeGrid);
    Support.ForwardTriangleAngles(Bs,ang[0],ang[1]);
    Support.TemporalPlaquetteAngles(Bt,Bs,ang[2],ang[3],ang[4]);
    Support.ForwardTriangles(Us,plq[0],plq[1]);
    Support.TemporalPlaquette(Ut,Us,plq[2],plq[3],plq[4]);
    RealD defect = 0.0;
    RealD size   = 0.0;
    for(int o=0;o<5;o++){
      ComplexField e = exp(ci*ang[o]);
      e = e - plq[o];
      defect += norm2(e);
      size   += norm2(ang[o]);
    }
    RealD tol = 1.0e-24*width*width*cart_sites;
    std::cout << GridLogMessage << " loops      : link width "<<width<<" sum of squared loop angles "<<size
	      <<" unit modulus defect "<<unit<<" exp identity defect "<<defect<<" (tolerance "<<tol<<")"<<std::endl;
    GRID_ASSERT(unit   < 1.0e-24*vertex_sites);
    GRID_ASSERT(defect < tol);
    GRID_ASSERT(size   > cart_sites);
  }

  ///////////////////////////////////////////////////////////
  // Flux through the closed surface, and invariance
  ///////////////////////////////////////////////////////////
  {
    SphereGaugeField As(&EdgeGrid);
    LinkField        At(&VertexGrid);
    Gimpl::Split(A,As,At);
    std::vector<ComplexField> ang(5,&EdgeGrid);
    Support.ForwardTriangleAngles(As,ang[0],ang[1]);
    Support.TemporalPlaquetteAngles(At,As,ang[2],ang[3],ang[4]);

    // Grid's two triangle types have opposite orientation
    ComplexD flux = TensorRemove(sum(ang[0])) - TensorRemove(sum(ang[1]));
    RealD scale = std::sqrt(norm2(ang[0])+norm2(ang[1]));
    std::cout << GridLogMessage << " flux       : sum of triangle angles "<<real(flux)<<" on a scale "<<scale<<std::endl;
    GRID_ASSERT(abs(flux) < 1.0e-11*scale);

    // gauge shift by a random lambda
    LinkField lambda(&VertexGrid);
    IcosahedralGroupNonCompactU1::GaussianAlgebraMatrix(pRNG,lambda);
    lambda = lambda*10.0;
    SphereGaugeField Gs(&EdgeGrid);
    LinkField        Gt(&VertexGrid);
    Gs = As;
    Gt = At;
    Support.GaugeShift(lambda,Gs,Gt);
    SphereGaugeField dGs = Gs - As;
    std::vector<ComplexField> gang(5,&EdgeGrid);
    Support.ForwardTriangleAngles(Gs,gang[0],gang[1]);
    Support.TemporalPlaquetteAngles(Gt,Gs,gang[2],gang[3],gang[4]);
    RealD defect = 0.0;
    RealD size   = 0.0;
    for(int o=0;o<5;o++){
      ComplexField d = gang[o] - ang[o];
      defect += norm2(d);
      size   += norm2(ang[o]);
    }
    std::cout << GridLogMessage << " invariance : gauge shift moved the links by "<<norm2(dGs)<<" loop angle defect "<<defect<<" on "<<size<<std::endl;
    GRID_ASSERT(norm2(dGs) > 1.0e-3*norm2(As));
    GRID_ASSERT(defect < 1.0e-24*size);

    // Polyakov mode: every flat link of time slice t shifted by the same amount
    const int tdim = 2;
    ComplexField tcoor(&VertexGrid);
    LatticeCoordinate(tcoor,tdim);
    LinkField unitlink(&VertexGrid);
    unitlink = Complex(1.0);
    LinkField shift = unitlink*(tcoor*tcoor+tcoor)*ci;
    Gt = At + shift;
    Support.ForwardTriangleAngles(As,gang[0],gang[1]);
    Support.TemporalPlaquetteAngles(Gt,As,gang[2],gang[3],gang[4]);
    defect = 0.0;
    for(int o=0;o<5;o++){
      ComplexField d = gang[o] - ang[o];
      defect += norm2(d);
    }
    std::cout << GridLogMessage << " invariance : time slice shift of the flat links by "<<norm2(shift)<<" loop angle defect "<<defect<<std::endl;
    GRID_ASSERT(defect < 1.0e-24*(size+norm2(shift)));
  }

  ///////////////////////////////////////////////////////////
  // Random positive loop weights, varying in every direction
  ///////////////////////////////////////////////////////////
  TriangleWeightField  TriW(&EdgeGrid);
  RectangleWeightField RectW(&EdgeGrid);
  {
    ComplexField r(&EdgeGrid);
    ComplexField half(&EdgeGrid);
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
  NonCompactU1S2xRGaugeAction<Gimpl> Action(beta,&TriW,&RectW,&Support);

  ///////////////////////////////////////////////////////////
  // Force: exact for a quadratic action
  //   S(A+X) - S(A-X)         = -4 Re tr( X dSdA )
  //   S(A+X) + S(A-X) - 2S(A) = 2 S(X)
  ///////////////////////////////////////////////////////////
  Field dSdA(&VertexGrid);
  Action.deriv(A,dSdA);
  RealD S = Action.S(A);
  GRID_ASSERT(S > 1.0);
  auto ForceCheck = [&] (const Field &X,RealD &err_linear,RealD &err_quadratic) {
    Field Ap = A + X;
    Field Am = A - X;
    RealD Sp = Action.S(Ap);
    RealD Sm = Action.S(Am);
    RealD SX = Action.S(X);
    RealD predicted = -4.0*LinkTraceSum(X,dSdA);
    RealD scale = Sp+Sm+2.0*S;
    err_linear    = fabs((Sp-Sm)-predicted)/scale;
    err_quadratic = fabs((Sp+Sm-2.0*S)-2.0*SX)/scale;
  };
  {
    RealD el;
    RealD eq;
    ForceCheck(P,el,eq);
    std::cout << GridLogMessage << " force      : global X, relative error of the linear term "<<el<<" of the quadratic term "<<eq<<std::endl;
    GRID_ASSERT(el < 1.0e-12);
    GRID_ASSERT(eq < 1.0e-12);

    int64_t osites      = VertexGrid.oSites();
    int64_t cart_osites = VertexGrid.CartesianOsites();
    RealD max_el = 0.0;
    RealD max_eq = 0.0;
    int checked  = 0;
    Field X(&VertexGrid);
    for(int64_t ss=0;ss<osites;ss++){
      for(int mu=0;mu<Nlink;mu++){
	if ( (ss >= cart_osites) && (mu<Nsphere) ) {
	  continue; // unused slot
	}
	X = Zero();
	{
	  autoView(X_v,X,CpuWrite);
	  autoView(P_v,P,CpuRead);
	  X_v[ss](mu) = P_v[ss](mu);
	}
	ForceCheck(X,el,eq);
	if ( el > max_el ) {
	  max_el = el;
	}
	if ( eq > max_eq ) {
	  max_eq = eq;
	}
	checked++;
      }
    }
    std::cout << GridLogMessage << " force      : "<<checked<<" single outer site single slot checks on all "<<osites
	      <<" outer sites, worst relative error linear "<<max_el<<" quadratic "<<max_eq<<std::endl;
    GRID_ASSERT(max_el < 1.0e-12);
    GRID_ASSERT(max_eq < 1.0e-12);
  }

  ///////////////////////////////////////////////////////////
  // Gauss law: the force is orthogonal to every gauge direction
  ///////////////////////////////////////////////////////////
  {
    LinkField lambda(&VertexGrid);
    IcosahedralGroupNonCompactU1::GaussianAlgebraMatrix(pRNG,lambda);
    SphereGaugeField Gs(&EdgeGrid);
    LinkField        Gt(&VertexGrid);
    Gs = Zero();
    Gt = Zero();
    Support.GaugeShift(lambda,Gs,Gt);
    Field G(&VertexGrid);
    Gimpl::Merge(G,Gs,Gt,0.0);
    RealD overlap = LinkTraceSum(G,dSdA);
    RealD scale   = std::sqrt(norm2(G)*norm2(dSdA));
    std::cout << GridLogMessage << " Gauss law  : overlap of the force with a gauge direction "<<overlap<<" on a scale "<<scale<<std::endl;
    GRID_ASSERT(fabs(overlap) < 1.0e-12*scale);
    GRID_ASSERT(scale > 1.0);
  }

  ///////////////////////////////////////////////////////////
  // Null space of the Hessian, by applying deriv to every unit link vector
  ///////////////////////////////////////////////////////////
  if ( used_links <= 700 ) {
    // every used link: (sphere row or pole, flat coordinate, slot)
    struct LinkLabel { int row; int t; int mu; };
    const int nc = IcosahedralPatches*L*L;
    std::vector<LinkLabel> links;
    for(int t=0;t<Lt;t++){
      for(int row=0;row<nc+2;row++){
	for(int mu=0;mu<Nlink;mu++){
	  if ( (row>=nc) && (mu<Nsphere) ) {
	    continue;
	  }
	  links.push_back({row,t,mu});
	}
      }
    }
    GRID_ASSERT((int64_t)links.size()==used_links);
    auto Poke = [&] (Field &F,const LinkLabel &l,const Field::scalar_object &s) {
      if ( l.row < nc ) {
	Coordinate site({l.row%L,(l.row/L)%L,l.t,l.row/(L*L)});
	pokeSite(s,F,site);
      } else {
	Coordinate orthog(1);
	orthog[0] = l.t;
	pokePole(s,F,orthog,(l.row==nc) ? South : North);
      }
    };
    auto Peek = [&] (const Field &F,const LinkLabel &l,Field::scalar_object &s) {
      if ( l.row < nc ) {
	Coordinate site({l.row%L,(l.row/L)%L,l.t,l.row/(L*L)});
	peekSite(s,F,site);
      } else {
	Coordinate orthog(1);
	orthog[0] = l.t;
	peekPole(s,F,orthog,(l.row==nc) ? South : North);
      }
    };
    int N = links.size();
    Eigen::MatrixXd H(N,N);
    Field X(&VertexGrid);
    Field HX(&VertexGrid);
    for(int j=0;j<N;j++){
      X = Zero();
      Field::scalar_object s;
      s = Zero();
      s(links[j].mu)()(0,0) = ComplexD(0.0,1.0); // theta = 1 on this link
      Poke(X,links[j],s);
      Action.deriv(X,HX);
      for(int i=0;i<N;i++){
	Peek(HX,links[i],s);
	H(i,j) = 2.0*imag(s(links[i].mu)()(0,0)); // slot = (i/2) dS/dtheta
      }
    }
    RealD asym = (H-H.transpose()).norm()/H.norm();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
    RealD lmax = solver.eigenvalues()(N-1);
    RealD lmin = solver.eigenvalues()(0);
    int rank = 0;
    RealD smallest_nonzero = lmax;
    for(int i=0;i<N;i++){
      RealD l = solver.eigenvalues()(i);
      if ( l > 1.0e-10*lmax ) {
	rank++;
	if ( l < smallest_nonzero ) {
	  smallest_nonzero = l;
	}
      }
    }
    int expect_rank    = 30*L*L*Lt;
    int expect_nullity = (10*L*L+2)*Lt;
    std::cout << GridLogMessage << " null space : "<<N<<" links, Hessian asymmetry "<<asym<<" eigenvalues in ["<<lmin<<","<<lmax<<"]"
	      <<" smallest non-zero "<<smallest_nonzero<<std::endl;
    std::cout << GridLogMessage << " null space : rank "<<rank<<" expect "<<expect_rank<<" ; flat directions "<<N-rank<<" expect "<<expect_nullity<<std::endl;
    GRID_ASSERT(asym < 1.0e-12);
    GRID_ASSERT(lmin > -1.0e-10*lmax);
    GRID_ASSERT(rank == expect_rank);
    GRID_ASSERT(N-rank == expect_nullity);
  } else {
    std::cout << GridLogMessage << " null space : skipped, "<<used_links<<" links"<<std::endl;
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}
