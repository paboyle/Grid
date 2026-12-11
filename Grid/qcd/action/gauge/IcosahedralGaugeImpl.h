/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/action/gauge/IcosahedralGaugeImpl.h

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

#include <Grid/stencil/IcosahedralStencil.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Gauge field implementation policy for S2 x R
//
// Layout: the icosahedron is an L x L x <orthog> x 10 hypercuboid with the pole sites
// appended at the end of the vertex grid. Two grids share the hypercuboidal site index:
//
//   Edge grid   : hypercuboid only. Each site owns three forward in-sphere links (X,Y,D)
//                 and two forward triangles.
//   Vertex grid : hypercuboid plus poles. Each site owns one forward link per flat direction.
//
// The field integrated by the HMC is a single field on the vertex grid with
// NumIcosahedralPolarizations + Nflat link slots per site. The in-sphere slots of the pole
// sites are unused: links held at one, momenta and forces at zero.
//
// Split() and Merge() map between this unified field and the (edge grid, vertex grid) pair
// that the loop and staple kernels of IcosahedralSupport work on.
//
// The colour dimension Nrep and the group are template parameters, so that compact U(1)
// (Nrep=1) and SU(N) are available in one build whatever the configured Nc.
////////////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////////////
// Group policies
//   GaussianAlgebraMatrix : anti-Hermitian P with -tr P^2 = (1/2) sum_a c_a^2, c_a unit Gaussian
//   AlgebraProject        : projection of a matrix on the Lie algebra (site level)
//   GroupProject          : projection of a matrix on the group (site level)
//   UpdateLink            : the link after a molecular dynamics step of size ep with momentum P (site level)
//   UnusedLink            : value, times the identity, held in the unused in-sphere slots of the poles
//   MatterLink            : the group element that matter fields couple to, from the stored link
//
// For the compact groups the stored link is the group element U. For non-compact U(1) the stored
// link is the algebra element A = i theta; matter couples to exp(A).
////////////////////////////////////////////////////////////////////////////////////////
template<int Nrep>
class IcosahedralGroupSU {
public:
  static const int Dimension        = Nrep;
  static const int AlgebraDimension = Nrep*Nrep-1;

  template<class LinkField>
  static void GaussianAlgebraMatrix(GridParallelRNG &pRNG, LinkField &out)
  {
    typedef typename LinkField::vector_object vobj;
    typedef typename vobj::scalar_object      sobj;
    typedef typename vobj::vector_type        vector_type;
    typedef typename vobj::scalar_type        scalar_type;
    typedef Lattice<iScalar<iScalar<iScalar<vector_type> > > > ComplexField;

    GridBase *grid = out.Grid();
    ComplexField ca(grid);
    LinkField    la(grid);
    scalar_type  ci(0.0,1.0);
    sobj ta;

    out = Zero();
    for (int a = 0; a < AlgebraDimension; a++) {
      gaussian(pRNG, ca);
      ca = (ca + conjugate(ca)) * 0.5; // real, unit variance
      GaugeGroup<Nrep,GroupName::SU>::generator(a, ta);
      la = ca * ta;
      out += la;
    }
    out *= ci;
  }
  template<class Link>
  accelerator_inline static Link AlgebraProject(const Link &in)
  {
    return Ta(in); // anti-Hermitian traceless
  }
  template<class Link>
  accelerator_inline static Link GroupProject(const Link &in)
  {
    return ProjectOnGroup(in);
  }
  template<class Link>
  accelerator_inline static Link UpdateLink(const Link &P,const Link &U,RealD ep,int Nexp)
  {
    return GroupProject(Exponentiate(P,ep,Nexp)*U);
  }
  static RealD UnusedLink(void)
  {
    return 1.0;
  }
  template<class LinkField>
  static void MatterLink(const LinkField &in,LinkField &out)
  {
    out = in;
  }
};

class IcosahedralGroupU1 {
public:
  static const int Dimension        = 1;
  static const int AlgebraDimension = 1;

  template<class LinkField>
  static void GaussianAlgebraMatrix(GridParallelRNG &pRNG, LinkField &out)
  {
    typedef typename LinkField::vector_object vobj;
    typedef typename vobj::vector_type        vector_type;
    typedef typename vobj::scalar_type        scalar_type;
    typedef Lattice<iScalar<iScalar<iScalar<vector_type> > > > ComplexField;

    GridBase *grid = out.Grid();
    ComplexField ca(grid);
    scalar_type  ci(0.0,std::sqrt(0.5)); // -P^2 = c^2/2

    gaussian(pRNG, ca);
    ca = (ca + conjugate(ca)) * 0.5; // real, unit variance
    out = Zero();
    {
      autoView(out_v,out,CpuWrite);
      autoView(ca_v ,ca ,CpuRead);
      thread_for(ss,grid->oSites(),{
	out_v[ss]()()(0,0) = ca_v[ss]()()() * ci;
      });
    }
  }
  template<class Link>
  accelerator_inline static Link AlgebraProject(const Link &in)
  {
    return (in - adj(in))*0.5; // anti-Hermitian; the trace is kept
  }
  template<class Link>
  accelerator_inline static Link GroupProject(const Link &in)
  {
    return ProjectOnGroup(in); // unit modulus
  }
  template<class Link>
  accelerator_inline static Link UpdateLink(const Link &P,const Link &U,RealD ep,int Nexp)
  {
    return GroupProject(Exponentiate(P,ep,Nexp)*U);
  }
  static RealD UnusedLink(void)
  {
    return 1.0;
  }
  template<class LinkField>
  static void MatterLink(const LinkField &in,LinkField &out)
  {
    out = in;
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Non-compact U(1): the stored link is A = i theta, an anti-Hermitian 1x1 matrix.
// Momenta and the kinetic term are those of compact U(1); the update is additive and exact.
////////////////////////////////////////////////////////////////////////////////////////
class IcosahedralGroupNonCompactU1 {
public:
  static const int Dimension        = 1;
  static const int AlgebraDimension = 1;

  template<class LinkField>
  static void GaussianAlgebraMatrix(GridParallelRNG &pRNG, LinkField &out)
  {
    IcosahedralGroupU1::GaussianAlgebraMatrix(pRNG,out);
  }
  template<class Link>
  accelerator_inline static Link AlgebraProject(const Link &in)
  {
    return (in - adj(in))*0.5;
  }
  // The field stays in the algebra
  template<class Link>
  accelerator_inline static Link GroupProject(const Link &in)
  {
    return (in - adj(in))*0.5;
  }
  template<class Link>
  accelerator_inline static Link UpdateLink(const Link &P,const Link &A,RealD ep,int Nexp)
  {
    return A + P*ep;
  }
  static RealD UnusedLink(void)
  {
    return 0.0;
  }
  // exp(i theta), elementwise on the 1x1 matrix and exact for any theta
  template<class LinkField>
  static void MatterLink(const LinkField &in,LinkField &out)
  {
    out = exp(in);
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Rotated lane read
//
// SIMD lanes run along the first flat direction. A neighbour across the periodic wrap of
// that direction is the same outer site with the lanes rotated.
//   rot = 1         : forward wrap
//   rot = Nsimd - 1 : backward wrap
// On the host the whole vector is rotated. Inside an accelerator thread the rotated lane is read.
////////////////////////////////////////////////////////////////////////////////////////
template<class vobj>
accelerator_inline typename vobj::scalar_object rotatedLaneRead(const vobj &vec,int rot,int lane)
{
  int Nsimd = vobj::Nsimd();
  return extractLane((lane+rot)%Nsimd,vec);
}
#ifndef GRID_SIMT
template<class vobj>
accelerator_inline vobj coalescedReadRotate(const vobj &vec,int rot,int lane=0)
{
  if ( rot ) {
    vobj ret;
    rotate(ret,vec,rot);
    return ret;
  } else {
    return vec;
  }
}
#else
template<class vobj>
accelerator_inline typename vobj::scalar_object coalescedReadRotate(const vobj &vec,int rot,int lane=acceleratorSIMTlane(vobj::Nsimd()))
{
  return rotatedLaneRead(vec,rot,lane);
}
#endif

////////////////////////////////////////////////////////////////////////////////////////
// The implementation policy
////////////////////////////////////////////////////////////////////////////////////////
template <class S, int Nrepresentation, class Group, int Nexp = 12 >
class IcosahedralGaugeImplTypes {
public:
  typedef S Simd;
  typedef typename Simd::scalar_type scalar_type;
  typedef scalar_type Scalar;

  static const int Nrep    = Nrepresentation;
  static const int Nsphere = NumIcosahedralPolarizations; // X,Y,Diagonal
  static const int Nflat   = 1;                           // flat directions
  static const int Nlink   = Nsphere+Nflat;               // link slots per vertex site
  static const int Nleg    = 2*Nlink;                     // double stored legs per vertex site
  static const int Ntriangle = 2;                         // forward triangles per edge site

  template <typename vtype> using iImplScalar          = iScalar<iScalar<iScalar<vtype> > >;
  template <typename vtype> using iImplGaugeLink       = iScalar<iScalar<iMatrix<vtype, Nrepresentation> > >;
  template <typename vtype> using iImplGaugeField      = iVector<iScalar<iMatrix<vtype, Nrepresentation> >, Nlink>;
  template <typename vtype> using iImplSphereGaugeField= iVector<iScalar<iMatrix<vtype, Nrepresentation> >, Nsphere>;
  template <typename vtype> using iImplDoubledGaugeField= iVector<iScalar<iMatrix<vtype, Nrepresentation> >, Nleg>;
  template <typename vtype> using iImplTriangleWeight  = iVector<iScalar<iScalar<vtype> >, Ntriangle>;
  template <typename vtype> using iImplLinkWeight      = iVector<iScalar<iScalar<vtype> >, Nsphere>;

  typedef iImplScalar<Simd>            SiteComplex;
  typedef iImplGaugeLink<Simd>         SiteLink;
  typedef iImplGaugeField<Simd>        SiteField;
  typedef iImplSphereGaugeField<Simd>  SiteSphereField;
  typedef iImplDoubledGaugeField<Simd> SiteDoubledField;

  typedef Lattice<SiteComplex>      ComplexField;      // either grid
  typedef Lattice<SiteLink>         LinkField;         // either grid
  typedef Lattice<SiteField>        Field;             // vertex grid; the HMC field
  typedef Lattice<SiteSphereField>  SphereGaugeField;  // edge grid; three forward in-sphere links
  typedef Lattice<SiteDoubledField> DoubledGaugeField; // vertex grid; forward and backward legs

  // Loop weights, edge grid
  // Triangle k=0 : U_x(z) U_y(z+x) adj(U_d(z)) ; k=1 : U_y(z) U_x(z+y) adj(U_d(z))
  // Rectangle    : forward link (X,Y,D) of z times one step in the flat direction
  typedef Lattice<iImplTriangleWeight<Simd> > TriangleWeightField;
  typedef Lattice<iImplLinkWeight<Simd> >     RectangleWeightField;

  // Aliases used by generic Grid code
  typedef Field     GaugeField;
  typedef LinkField GaugeLinkField;

  static const int num_colours = Nrepresentation;
  static const int AlgebraDimension = Group::AlgebraDimension; // generators per link

  ////////////////////////////////////////////////////////////////////////
  // Mapping between the unified field and the (sphere, flat) pair
  ////////////////////////////////////////////////////////////////////////
  static void Split(const Field &U, SphereGaugeField &Usphere, LinkField &Uflat)
  {
    GridBase *vgrid = U.Grid();
    GridBase *egrid = Usphere.Grid();
    GRID_ASSERT(vgrid->isIcosahedralVertex());
    GRID_ASSERT(egrid->isIcosahedralEdge());
    GRID_ASSERT(Uflat.Grid()==vgrid);
    GRID_ASSERT(egrid->oSites()==vgrid->CartesianOsites());
    {
      autoView(U_v ,U      ,AcceleratorRead);
      autoView(Us_v,Usphere,AcceleratorWriteDiscard);
      accelerator_for(ss,egrid->oSites(),Simd::Nsimd(),{
	for(int mu=0;mu<Nsphere;mu++){
	  coalescedWrite(Us_v[ss](mu),U_v(ss)(mu));
	}
      });
    }
    {
      autoView(U_v ,U    ,AcceleratorRead);
      autoView(Uf_v,Uflat,AcceleratorWriteDiscard);
      accelerator_for(ss,vgrid->oSites(),Simd::Nsimd(),{
	coalescedWrite(Uf_v[ss](),U_v(ss)(Nsphere));
      });
    }
  }
  // The unused in-sphere slots on the poles are set to "fill" times the identity
  static void Merge(Field &U, const SphereGaugeField &Usphere, const LinkField &Uflat, RealD fill)
  {
    GridBase *vgrid = U.Grid();
    GridBase *egrid = Usphere.Grid();
    GRID_ASSERT(vgrid->isIcosahedralVertex());
    GRID_ASSERT(egrid->isIcosahedralEdge());
    GRID_ASSERT(Uflat.Grid()==vgrid);
    GRID_ASSERT(egrid->oSites()==vgrid->CartesianOsites());
    {
      autoView(U_v ,U      ,AcceleratorWrite);
      autoView(Us_v,Usphere,AcceleratorRead);
      accelerator_for(ss,egrid->oSites(),Simd::Nsimd(),{
	for(int mu=0;mu<Nsphere;mu++){
	  coalescedWrite(U_v[ss](mu),Us_v(ss)(mu));
	}
      });
    }
    {
      autoView(U_v ,U    ,AcceleratorWrite);
      autoView(Uf_v,Uflat,AcceleratorRead);
      accelerator_for(ss,vgrid->oSites(),Simd::Nsimd(),{
	coalescedWrite(U_v[ss](Nsphere),Uf_v(ss)());
      });
    }
    FillUnusedLinks(U,fill);
  }
  static void FillUnusedLinks(Field &U, RealD fill)
  {
    GridBase *vgrid = U.Grid();
    GRID_ASSERT(vgrid->isIcosahedralVertex());
    uint64_t pole_offset = vgrid->CartesianOsites();
    uint64_t pole_sites  = vgrid->oSites() - pole_offset;
    autoView(U_v,U,AcceleratorWrite);
    accelerator_for(ss,pole_sites,Simd::Nsimd(),{
      auto link = U_v(pole_offset+ss)(Nsphere);
      link = Zero();
      for(int c=0;c<Nrepresentation;c++){
	link()(c,c) = fill;
      }
      for(int mu=0;mu<Nsphere;mu++){
	coalescedWrite(U_v[pole_offset+ss](mu),link);
      }
    });
  }

  ////////////////////////////////////////////////////////////////////////
  // HMC auxiliary functions
  ////////////////////////////////////////////////////////////////////////
  // P = sqrt(HMC_MOMENTUM_DENOMINATOR) x algebra element, so that
  // -tr P^2 / HMC_MOMENTUM_DENOMINATOR = (1/2) sum_a c_a^2 on every used link.
  // The parallel RNG lives on the edge grid.
  static inline void generate_momenta(Field &P, GridSerialRNG &sRNG, GridParallelRNG &pRNG)
  {
    LinkField Pmu(P.Grid());
    RealD scale = ::sqrt(HMC_MOMENTUM_DENOMINATOR);
    for (int mu = 0; mu < Nlink; mu++) {
      Group::GaussianAlgebraMatrix(pRNG, Pmu);
      Pmu = Pmu*scale;
      PokeIndex<LorentzIndex>(P, Pmu, mu);
    }
    FillUnusedLinks(P,0.0);
  }
  static inline Field projectForce(Field &P)
  {
    Field ret(P.Grid());
    {
      autoView(P_v  ,P  ,AcceleratorRead);
      autoView(ret_v,ret,AcceleratorWriteDiscard);
      accelerator_for(ss,P.Grid()->oSites(),Simd::Nsimd(),{
	for (int mu = 0; mu < Nlink; mu++) {
	  auto tmp = Group::AlgebraProject(P_v(ss)(mu));
	  coalescedWrite(ret_v[ss](mu),tmp);
	}
      });
    }
    FillUnusedLinks(ret,0.0);
    return ret;
  }
  static inline void update_field(Field &P, Field &U, double ep)
  {
    {
      autoView(U_v,U,AcceleratorWrite);
      autoView(P_v,P,AcceleratorRead);
      accelerator_for(ss,P.Grid()->oSites(),Simd::Nsimd(),{
	for (int mu = 0; mu < Nlink; mu++) {
	  auto tmp = Group::UpdateLink(P_v(ss)(mu),U_v(ss)(mu),ep,Nexp);
	  coalescedWrite(U_v[ss](mu),tmp);
	}
      });
    }
    FillUnusedLinks(U,Group::UnusedLink());
  }
  static inline RealD FieldSquareNorm(Field &U)
  {
    ComplexField Hloc(U.Grid());
    Hloc = Zero();
    for (int mu = 0; mu < Nlink; mu++) {
      auto Umu = PeekIndex<LorentzIndex>(U, mu);
      Hloc += trace(Umu * Umu);
    }
    auto Hsum = TensorRemove(sum(Hloc));
    return Hsum.real();
  }
  static inline void Project(Field &U)
  {
    {
      autoView(U_v,U,AcceleratorWrite);
      accelerator_for(ss,U.Grid()->oSites(),Simd::Nsimd(),{
	for (int mu = 0; mu < Nlink; mu++) {
	  auto tmp = Group::GroupProject(U_v(ss)(mu));
	  coalescedWrite(U_v[ss](mu),tmp);
	}
      });
    }
    FillUnusedLinks(U,Group::UnusedLink());
  }
  // A random walk of nstep steps exp( scale x Gaussian algebra element ) on every used link.
  // Steps are kept small so that the truncated exponential stays accurate.
  static inline void RandomConfiguration(GridParallelRNG &pRNG, Field &U, RealD scale, int nstep)
  {
    LinkField Pmu(U.Grid());
    Field P(U.Grid());
    ColdConfiguration(pRNG,U);
    for(int step=0;step<nstep;step++){
      for (int mu = 0; mu < Nlink; mu++) {
	Group::GaussianAlgebraMatrix(pRNG, Pmu);
	PokeIndex<LorentzIndex>(P, Pmu, mu);
      }
      update_field(P,U,scale);
    }
  }
  // A widely spread start, far from the unit field. For U(1) it is not uniform on the group.
  static inline void HotConfiguration(GridParallelRNG &pRNG, Field &U)
  {
    RandomConfiguration(pRNG,U,0.5,32);
  }
  static inline void TepidConfiguration(GridParallelRNG &pRNG, Field &U)
  {
    RandomConfiguration(pRNG,U,0.1,1);
  }
  // The unit group element, or the zero algebra element for a non-compact field
  static inline void ColdConfiguration(GridParallelRNG &pRNG, Field &U)
  {
    scalar_type start(Group::UnusedLink());
    U = start;
  }
  static RealD UnusedLink(void)
  {
    return Group::UnusedLink();
  }
  ////////////////////////////////////////////////////////////////////////
  // The links that matter fields couple to, from the field integrated by the HMC.
  // Identity for the compact groups; exp(i theta) for non-compact U(1).
  // The unused in-sphere slots of the poles are set to one.
  ////////////////////////////////////////////////////////////////////////
  static void MatterLinks(const Field &U, Field &Ulink)
  {
    LinkField in(U.Grid());
    LinkField out(U.Grid());
    for (int mu = 0; mu < Nlink; mu++) {
      in = PeekIndex<LorentzIndex>(U, mu);
      Group::MatterLink(in,out);
      PokeIndex<LorentzIndex>(Ulink, out, mu);
    }
    FillUnusedLinks(Ulink,1.0);
  }
};

template<int Nrep> using IcosahedralSUGimpl  = IcosahedralGaugeImplTypes<vComplex ,Nrep,IcosahedralGroupSU<Nrep> >;
template<int Nrep> using IcosahedralSUGimplF = IcosahedralGaugeImplTypes<vComplexF,Nrep,IcosahedralGroupSU<Nrep> >;
template<int Nrep> using IcosahedralSUGimplD = IcosahedralGaugeImplTypes<vComplexD,Nrep,IcosahedralGroupSU<Nrep> >;

typedef IcosahedralGaugeImplTypes<vComplex ,1,IcosahedralGroupU1> IcosahedralU1Gimpl;
typedef IcosahedralGaugeImplTypes<vComplexF,1,IcosahedralGroupU1> IcosahedralU1GimplF;
typedef IcosahedralGaugeImplTypes<vComplexD,1,IcosahedralGroupU1> IcosahedralU1GimplD;

typedef IcosahedralGaugeImplTypes<vComplex ,1,IcosahedralGroupNonCompactU1> IcosahedralNonCompactU1Gimpl;
typedef IcosahedralGaugeImplTypes<vComplexF,1,IcosahedralGroupNonCompactU1> IcosahedralNonCompactU1GimplF;
typedef IcosahedralGaugeImplTypes<vComplexD,1,IcosahedralGroupNonCompactU1> IcosahedralNonCompactU1GimplD;

typedef IcosahedralSUGimpl<3>  IcosahedralSU3Gimpl;
typedef IcosahedralSUGimplF<3> IcosahedralSU3GimplF;
typedef IcosahedralSUGimplD<3> IcosahedralSU3GimplD;

NAMESPACE_END(Grid);
