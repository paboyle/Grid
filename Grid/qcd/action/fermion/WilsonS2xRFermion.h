/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/action/fermion/WilsonS2xRFermion.h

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
#pragma once

#include <Grid/qcd/action/fermion/WilsonS2xRKernels.h>
#include <Grid/qcd/action/pseudofermion/S2xRPseudoFermionAction.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Wilson fermion operator on S2 x R, four component spinors, Wilson parameter one
//
//   (M psi)(x) = ( h_x sum_{sphere legs} kappa + kappa'_x + mass + weighted_mass w_x ) psi(x)
//              - sum_{sphere legs x->y} (kappa/2) ( 1 - cos(alpha) gamma_X - sin(alpha) gamma_Y ) Omega U psi(y)
//              - (kappa'_x/2) ( 1 - gamma_Z ) U psi(x+t) - (kappa'_x/2) ( 1 + gamma_Z ) U psi(x-t)
//
//   Omega = cos(omega/2) - sin(omega/2) gamma_X gamma_Y
//
// All geometry is supplied by the caller as fields on the vertex grid; the class computes none.
// Legs per site: 0..5 = Xp,Yp,Dp,Xm,Ym,Dm (at a pole 0..4 are the hemi-patches, 5 is missing),
// 6,7 = flat direction forward and backward.
//
//   Kappa      : hop weight per leg; 0 on a missing leg; kappa' on the flat legs
//   Tangent    : exp(i alpha) per sphere leg, the link direction in the local frame at this site
//   SpinPhase  : exp(i omega/2) per sphere leg, spin structure sign included
//   H          : Wilson diagonal coupling per site
//   MassWeight : weight of the weighted mass per site
//
// Mdag is the exact adjoint of M for any supplied fields: it uses the coefficients of the
// reverse leg, gathered once. Gamma5 M Gamma5 = Mdag is then a property of the supplied
// data, tested by CheckGeometry and at operator level, not something the code assumes.
//
// The gauge field is the field integrated by the HMC; matter links come from Gimpl::MatterLinks.
// Fermions are antiperiodic in the flat direction.
//
// The supplied fields and the support object are borrowed and must outlive the operator.
////////////////////////////////////////////////////////////////////////////////////////
template<class Gimpl>
struct WilsonS2xRGeometry {
  typedef typename Gimpl::Simd Simd;
  typedef Lattice<iVector<iScalar<iScalar<Simd> >,Gimpl::Nleg> > LegField;
  typedef typename Gimpl::ComplexField SiteField;
  LegField  *Kappa;
  LegField  *Tangent;
  LegField  *SpinPhase;
  SiteField *H;
  SiteField *MassWeight;
};

template<class Gimpl>
class WilsonS2xRFermion {
public:
  typedef typename Gimpl::Simd              Simd;
  typedef typename Gimpl::scalar_type       scalar_type;
  typedef typename Gimpl::Field             GaugeField;
  typedef typename Gimpl::SphereGaugeField  SphereGaugeField;
  typedef typename Gimpl::LinkField         LinkField;
  typedef typename Gimpl::ComplexField      ComplexField;
  typedef typename Gimpl::DoubledGaugeField DoubledGaugeField;
  typedef typename WilsonS2xRGeometry<Gimpl>::LegField LegField;
  typedef iScalar<iVector<iVector<Simd,Gimpl::Nrep>,Ns> > SiteSpinor;
  typedef Lattice<SiteSpinor> FermionField;
  typedef WilsonS2xRKernels<Gimpl> Kernels;

  static const int Nleg       = Gimpl::Nleg;
  static const int Nsphereleg = 2*Gimpl::Nsphere;
  static const int LegTp      = Nsphereleg;
  static const int LegTm      = Nsphereleg+1;

  IcosahedralSupport<Gimpl> *Support;
  GridBase *VertexGrid;
  GridBase *EdgeGrid;
  WilsonS2xRGeometry<Gimpl> Geometry;
  RealD mass;
  RealD weighted_mass;

  DoubledGaugeField Uds;       // matter links on every leg, boundary phase included
  LegField KappaReverse;       // coefficients of the reverse leg, at the neighbour
  LegField TangentReverse;
  LegField SpinPhaseReverse;
  ComplexField Diagonal;

  // Reverse leg: leg r of the neighbour y of x along leg k that returns to x. Host table, one outer site slice.
  std::vector<int> ReverseLeg;

  WilsonS2xRFermion(const GaugeField &U,
		    IcosahedralSupport<Gimpl> *Support_,
		    const WilsonS2xRGeometry<Gimpl> &Geometry_,
		    RealD mass_,
		    RealD weighted_mass_ = 0.0)
    : Support(Support_),
      VertexGrid(Support_->VertexGrid),
      EdgeGrid(Support_->EdgeGrid),
      Geometry(Geometry_),
      mass(mass_),
      weighted_mass(weighted_mass_),
      Uds(Support_->VertexGrid),
      KappaReverse(Support_->VertexGrid),
      TangentReverse(Support_->VertexGrid),
      SpinPhaseReverse(Support_->VertexGrid),
      Diagonal(Support_->VertexGrid)
  {
    GRID_ASSERT(Nleg==8);
    GRID_ASSERT(Geometry.Kappa->Grid()==VertexGrid);
    BuildReverseLegs();
    ImportGeometry();
    ImportGauge(U);
  }

  GridBase *FermionGrid(void)
  {
    return VertexGrid;
  }
  std::string Description(void)
  {
    std::stringstream sstream;
    sstream << "WilsonS2xRFermion mass " << mass << " weighted mass " << weighted_mass;
    return sstream.str();
  }

  ////////////////////////////////////////////////////////////////////////
  // For every outer site and leg, the leg of the neighbour that returns
  ////////////////////////////////////////////////////////////////////////
  void BuildReverseLegs(void)
  {
    IcosahedralStencil &st = Support->NNvv;
    int64_t osites = VertexGrid->oSites();
    ReverseLeg.resize(osites*Nleg);
    for(int64_t ss=0;ss<osites;ss++){
      for(int leg=0;leg<Nsphereleg;leg++){
	const IcosahedralStencilEntry *SE = st.GetHostEntry(leg,ss);
	int rev = -1;
	if ( !SE->_missing_link ) {
	  int64_t nbr = SE->_offset;
	  int found = 0;
	  for(int r=0;r<Nsphereleg;r++){
	    const IcosahedralStencilEntry *RE = st.GetHostEntry(r,nbr);
	    if ( (!RE->_missing_link) && ((int64_t)RE->_offset==ss) ) {
	      rev = r;
	      found++;
	    }
	  }
	  GRID_ASSERT(found==1); // every link has a unique reverse leg
	}
	ReverseLeg[ss*Nleg+leg] = rev;
      }
      ReverseLeg[ss*Nleg+LegTp] = LegTm;
      ReverseLeg[ss*Nleg+LegTm] = LegTp;
    }
  }
  // out(x)(leg) = in(neighbour of x along leg)(reverse leg); missing legs take "missing"
  void GatherReverse(const LegField &in,LegField &out,RealD missing)
  {
    IcosahedralStencil &st = Support->NNvv;
    autoView(in_v ,in ,CpuRead);
    autoView(out_v,out,CpuWrite);
    int64_t osites = VertexGrid->oSites();
    const int Nsimdm1 = Simd::Nsimd()-1;
    thread_for(ss,osites,{
      for(int leg=0;leg<Nleg;leg++){
	const IcosahedralStencilEntry *SE = st.GetHostEntry(leg,ss);
	int rev = ReverseLeg[ss*Nleg+leg];
	if ( rev < 0 ) {
	  scalar_type m(missing);
	  out_v[ss](leg) = m;
	} else {
	  auto tmp = in_v[SE->_offset](rev);
	  if ( SE->_permute ) {
	    // the neighbour across the wrap of the flat direction is the same outer site with rotated lanes
	    int rot = (leg==LegTp) ? 1 : Nsimdm1;
	    rotate(tmp,in_v[SE->_offset](rev),rot);
	  }
	  out_v[ss](leg) = tmp;
	}
      }
    });
  }
  void ImportGeometry(void)
  {
    GatherReverse(*Geometry.Kappa    ,KappaReverse    ,0.0);
    GatherReverse(*Geometry.Tangent  ,TangentReverse  ,0.0);
    GatherReverse(*Geometry.SpinPhase,SpinPhaseReverse,1.0);

    // Diagonal = h sum_{sphere legs} kappa + kappa' + mass + weighted_mass w
    ComplexField sumk(VertexGrid);
    sumk = Zero();
    for(int leg=0;leg<Nsphereleg;leg++){
      sumk = sumk + PeekIndex<LorentzIndex>(*Geometry.Kappa,leg);
    }
    ComplexField kt = PeekIndex<LorentzIndex>(*Geometry.Kappa,LegTp);
    ComplexField unit(VertexGrid);
    unit = scalar_type(1.0);
    Diagonal = (*Geometry.H)*sumk + kt + unit*mass + (*Geometry.MassWeight)*weighted_mass;
  }
  void ImportGauge(const GaugeField &U)
  {
    GaugeField Ulink(VertexGrid);
    Gimpl::MatterLinks(U,Ulink);
    SphereGaugeField Us(EdgeGrid);
    LinkField        Ut(VertexGrid);
    Gimpl::Split(Ulink,Us,Ut);
    Support->DoubleStore(Us,Ut,Uds);

    // Antiperiodic in the flat direction: -1 on the forward leg of the last slice and the backward leg of the first
    const int tdim = 2;
    int Lt = VertexGrid->GlobalDimensions()[tdim];
    ComplexField tcoor(VertexGrid);
    LatticeCoordinate(tcoor,tdim);
    autoView(t_v,tcoor,CpuRead);
    autoView(U_v,Uds,CpuWrite);
    thread_for(ss,VertexGrid->oSites(),{
      typedef typename ComplexField::vector_object vcomplex;
      typedef typename vcomplex::scalar_object     scomplex;
      vcomplex signp;
      vcomplex signm;
      for(int lane=0;lane<Simd::Nsimd();lane++){
	scomplex t = extractLane(lane,t_v[ss]);
	int it = (int)(real(t()()())+0.5);
	scomplex sp;
	scomplex sm;
	sp = scalar_type( (it==Lt-1) ? -1.0 : 1.0 );
	sm = scalar_type( (it==0   ) ? -1.0 : 1.0 );
	insertLane(lane,signp,sp);
	insertLane(lane,signm,sm);
      }
      U_v[ss](LegTp) = signp()*U_v[ss](LegTp);
      U_v[ss](LegTm) = signm()*U_v[ss](LegTm);
    });
  }

  ////////////////////////////////////////////////////////////////////////
  // The hopping term and its adjoint
  ////////////////////////////////////////////////////////////////////////
  // Fields may carry a fifth dimension (s innermost, see WilsonS2xRKernels.h); the operator acts on every s slice.
  int FifthDimension(const FermionField &f)
  {
    return Kernels::FifthDimension(VertexGrid,f.Grid());
  }
  void Apply(const FermionField &in,FermionField &out,int dag,int diag)
  {
    const LegField &Kf = dag ? KappaReverse     : *Geometry.Kappa;
    const LegField &Tf = dag ? TangentReverse   : *Geometry.Tangent;
    const LegField &Sf = dag ? SpinPhaseReverse : *Geometry.SpinPhase;
    Kernels::Dhop(Support->NNvv,Uds,Kf,Tf,Sf,Diagonal,diag,FifthDimension(in),in,out,dag);
  }
  void Dhop(const FermionField &in,FermionField &out,int dag)
  {
    Apply(in,out,dag,0);
  }
  void M(const FermionField &in,FermionField &out)
  {
    Apply(in,out,0,1);
  }
  void Mdag(const FermionField &in,FermionField &out)
  {
    Apply(in,out,1,1);
  }
  void MdagM(const FermionField &in,FermionField &out)
  {
    FermionField tmp(in.Grid());
    M(in,tmp);
    Mdag(tmp,out);
  }

  ////////////////////////////////////////////////////////////////////////
  // Derivative of the hopping term with respect to the links, in the convention of the gauge actions:
  // under U -> exp(eps P) U on every link,
  //     delta Re < Y , M X > = - eps Re tr( P dMdU )   summed over links,
  // with dMdU returned in the link slots of the HMC field (unused pole slots zero), summed over s.
  //
  // A link is stored on two legs: forward at its owner x, where M has - A U X(y), and backward at the far
  // end y, where M has - A' adj(U) X(x). Per forward leg
  //     dMdU = tr_spin[ ( A U X(y) ) Y(x)^dag ] - tr_spin[ ( A'^dag U Y(y) ) X(x)^dag ]^dag
  // and the two brackets are the leg terms of the hop and of its adjoint.
  ////////////////////////////////////////////////////////////////////////
  void DhopDeriv(const FermionField &X,const FermionField &Y,GaugeField &dMdU)
  {
    Kernels::DhopDeriv(Support->NNvv,Uds,*Geometry.Kappa,*Geometry.Tangent,*Geometry.SpinPhase,
		       KappaReverse,TangentReverse,SpinPhaseReverse,FifthDimension(X),X,Y,dMdU);
  }

  ////////////////////////////////////////////////////////////////////////
  // Consistency of the supplied geometry: the relations that define a spin connection and
  // make Gamma5 M Gamma5 = Mdag. Returns the largest defect of each; the caller asserts.
  //   symmetric    : kappa on a link equals kappa on its reverse; positive on present legs
  //   modulus      : |Tangent| = |SpinPhase| = 1 on present sphere legs
  //   transporter  : SpinPhase(reverse) = conj SpinPhase
  //   tetrad       : Tangent(reverse) = - Tangent conj(SpinPhase)^2
  //   holonomy     : per triangle theta = -2 arg( S S S ) round the triangle; one sign per triangle
  //                  type, 0 < |theta| < 1.5 x 4 pi / (number of triangles), and sum |theta| = 4 pi
  ////////////////////////////////////////////////////////////////////////
  struct GeometryDefects {
    RealD symmetric;
    RealD modulus;
    RealD transporter;
    RealD tetrad;
    RealD holonomy_sum;
    int   holonomy_bad;   // triangles with the wrong sign for their type, or out of range
    int   nonpositive;    // present legs with kappa <= 0
  };
  GeometryDefects CheckGeometry(void)
  {
    typedef typename LegField::scalar_object legobj;
    std::vector<legobj> kap;
    std::vector<legobj> tan;
    std::vector<legobj> sph;
    std::vector<legobj> kapr;
    std::vector<legobj> tanr;
    std::vector<legobj> sphr;
    GetSphereSliceLegs(*Geometry.Kappa    ,kap);
    GetSphereSliceLegs(*Geometry.Tangent  ,tan);
    GetSphereSliceLegs(*Geometry.SpinPhase,sph);
    GetSphereSliceLegs(KappaReverse       ,kapr);
    GetSphereSliceLegs(TangentReverse     ,tanr);
    GetSphereSliceLegs(SpinPhaseReverse   ,sphr);

    GeometryDefects d;
    d.symmetric    = 0.0;
    d.modulus      = 0.0;
    d.transporter  = 0.0;
    d.tetrad       = 0.0;
    d.holonomy_sum = 0.0;
    d.holonomy_bad = 0;
    d.nonpositive  = 0;

    int n = kap.size();
    for(int row=0;row<n;row++){
      for(int leg=0;leg<Nsphereleg;leg++){
	ComplexD k  = kap[row](leg)()();
	if ( real(k)==0.0 ) {
	  continue; // missing leg
	}
	ComplexD kr = kapr[row](leg)()();
	ComplexD t  = tan[row](leg)()();
	ComplexD tr = tanr[row](leg)()();
	ComplexD s  = sph[row](leg)()();
	ComplexD sr = sphr[row](leg)()();
	if ( !(real(k)>0.0) || (imag(k)!=0.0) ) {
	  d.nonpositive++;
	}
	d.symmetric   = std::max(d.symmetric  ,abs(kr-k)/abs(k));
	d.modulus     = std::max(d.modulus    ,fabs(abs(t)-1.0));
	d.modulus     = std::max(d.modulus    ,fabs(abs(s)-1.0));
	d.transporter = std::max(d.transporter,abs(sr-conj(s)));
	d.tetrad      = std::max(d.tetrad     ,abs(tr+t*conj(s)*conj(s)));
      }
    }
    // Holonomy: triangle type k of an edge site z is traversed z -> its Xp (k=0) or Yp (k=1) neighbour -> its Dp neighbour -> z.
    int nc = n-2;
    int ntri = 2*nc;
    RealD theta_max = 1.5*4.0*M_PI/ntri;
    int type_sign[2] = { 0, 0 };
    const int legXp = 0;
    const int legYp = 1;
    const int legDp = 2;
    for(int row=0;row<nc;row++){
      for(int type=0;type<2;type++){
	int first = (type==0) ? legXp : legYp;
	ComplexD p = TrianglePhase(row,first,legDp,sph);
	if ( abs(p)==0.0 ) {
	  d.holonomy_bad++;
	  continue;
	}
	RealD theta = -2.0*arg(p);
	int sgn = (theta>0.0) ? 1 : -1;
	if ( type_sign[type]==0 ) {
	  type_sign[type] = sgn;
	}
	if ( (sgn!=type_sign[type]) || !(fabs(theta)>0.0) || !(fabs(theta)<theta_max) ) {
	  d.holonomy_bad++;
	}
	d.holonomy_sum += fabs(theta);
      }
    }
    if ( type_sign[0]==type_sign[1] ) {
      d.holonomy_bad++; // the two triangle types have opposite orientation
    }
    d.holonomy_sum = fabs(d.holonomy_sum-4.0*M_PI);
    return d;
  }

private:
  // One S2 slice (flat coordinate 0) of a leg field in sphere row order: hypercuboid rows, south pole, north pole
  void GetSphereSliceLegs(const LegField &F,std::vector<typename LegField::scalar_object> &slice)
  {
    int L  = VertexGrid->GlobalDimensions()[0];
    int nc = IcosahedralPatches*L*L;
    slice.resize(nc+2);
    for(int row=0;row<nc;row++){
      Coordinate site({row%L,(row/L)%L,0,row/(L*L)});
      peekSite(slice[row],F,site);
    }
    Coordinate orthog(1);
    orthog[0] = 0;
    peekPole(slice[nc]  ,F,orthog,South);
    peekPole(slice[nc+1],F,orthog,North);
  }
  // Sphere row of an outer site in the slice of reduced flat coordinate zero, or -1
  int RowOfOsite(int64_t os)
  {
    int L  = VertexGrid->GlobalDimensions()[0];
    int nc = IcosahedralPatches*L*L;
    if ( os < VertexGrid->CartesianOsites() ) {
      Coordinate ocoor;
      VertexGrid->oCoorFromOindex(ocoor,os);
      if ( ocoor[2]!=0 ) {
	return -1;
      }
      return ocoor[0] + L*(ocoor[1] + L*ocoor[3]);
    }
    Coordinate south({0,0,0,0});
    Coordinate north({0,0,0,HemiPatches});
    if ( os == VertexGrid->PoleSiteForOcoor(south) ) {
      return nc;
    }
    if ( os == VertexGrid->PoleSiteForOcoor(north) ) {
      return nc+1;
    }
    return -1;
  }
  int64_t OsiteOfRow(int row)
  {
    int L  = VertexGrid->GlobalDimensions()[0];
    int nc = IcosahedralPatches*L*L;
    if ( row < nc ) {
      Coordinate ocoor({row%L,(row/L)%L,0,row/(L*L)});
      return VertexGrid->oIndex(ocoor);
    }
    Coordinate pole({0,0,0,(row==nc) ? 0 : HemiPatches});
    return VertexGrid->PoleSiteForOcoor(pole);
  }
  // Product of the spin phases round the triangle z -> b -> c -> z, with b the neighbour of z along
  // leg "first" and c its neighbour along leg "last"; zero if a step is not a link.
  ComplexD TrianglePhase(int row,int first,int last,std::vector<typename LegField::scalar_object> &sph)
  {
    IcosahedralStencil &st = Support->NNvv;
    int64_t z = OsiteOfRow(row);
    int64_t b = st.GetHostEntry(first,z)->_offset;
    int64_t c = st.GetHostEntry(last ,z)->_offset;
    int rowb = RowOfOsite(b);
    int rowc = RowOfOsite(c);
    if ( (rowb<0) || (rowc<0) ) {
      return ComplexD(0.0);
    }
    // the leg of b that reaches c
    int legbc = -1;
    for(int r=0;r<Nsphereleg;r++){
      const IcosahedralStencilEntry *SE = st.GetHostEntry(r,b);
      if ( (!SE->_missing_link) && ((int64_t)SE->_offset==c) ) {
	legbc = r;
      }
    }
    int legcz = ReverseLeg[z*Nleg+last];
    if ( (legbc<0) || (legcz<0) ) {
      return ComplexD(0.0);
    }
    ComplexD szb = sph[row ](first)()();
    ComplexD sbc = sph[rowb](legbc)()();
    ComplexD scz = sph[rowc](legcz)()();
    return szb*sbc*scz;
  }
};

template<class Gimpl> using WilsonS2xRMdagMOperator = S2xRMdagMOperator<WilsonS2xRFermion<Gimpl> >;
template<class Gimpl> using TwoFlavourWilsonS2xRPseudoFermionAction = TwoFlavourS2xRPseudoFermionAction<WilsonS2xRFermion<Gimpl> >;

NAMESPACE_END(Grid);
