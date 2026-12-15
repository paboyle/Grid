/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/action/fermion/CayleyS2xRFermion.h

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

#include <Grid/qcd/action/fermion/WilsonS2xRFermion.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Cayley (domain wall, Mobius) fermion on S2 x R, unpreconditioned.
//
//   M    = D_W ( b + c S ) + 1 - S
//   Mdag = ( b + c S )^dag D_W^dag + 1 - S^dag
//
//   ( S psi )(s) = P_- psi(s+1) + P_+ psi(s-1) ,   P_+- = ( 1 +- Gamma5 ) / 2
//   across the wall:  psi(Ls) -> - m(x) psi(0) ,  psi(-1) -> - m(x) psi(Ls-1)
//
// D_W is the supplied WilsonS2xRFermion acting on every s slice; its mass is minus the domain
// wall height, and its diagonal comes from the supplied geometry. b and c may depend on s.
// The wall mass m(x) is a site field on the vertex grid.
//
// Storage: the fermion lives on the vertex grid with a leading dimension Ls, s innermost
// (IcosahedralFiveD.h): fermion site = Ls * vertex site + s, poles included.
//
// There is no red-black preconditioning on this geometry. The same operator structure is
// CayleyFermion5D::M for the flat lattice; nothing is shared with it because of the wall mass field.
//
// The Wilson operator and the grids are borrowed and must outlive this object.
////////////////////////////////////////////////////////////////////////////////////////
template<class Gimpl>
class CayleyS2xRFermion {
public:
  typedef typename Gimpl::Simd              Simd;
  typedef typename Gimpl::scalar_type       scalar_type;
  typedef typename Gimpl::Field             GaugeField;
  typedef typename Gimpl::ComplexField      ComplexField;
  typedef WilsonS2xRFermion<Gimpl>          WilsonOperator;
  typedef typename WilsonOperator::FermionField FermionField;

  WilsonOperator *Dw;
  GridBase *VertexGrid;   // gauge, geometry and wall mass
  GridBase *FermionGrid5; // fermions
  int Ls;
  std::vector<ComplexD> bs;
  std::vector<ComplexD> cs;
  ComplexField WallMass;

  // Coefficients of one fifth dimension kernel call, host and device
  std::vector<scalar_type>  h_diag;
  std::vector<scalar_type>  h_upper;
  std::vector<scalar_type>  h_lower;
  deviceVector<scalar_type> d_diag;
  deviceVector<scalar_type> d_upper;
  deviceVector<scalar_type> d_lower;

  // s dependent b, c and a wall mass field
  CayleyS2xRFermion(WilsonOperator *Dw_,
		    GridBase *FermionGrid5_,
		    const std::vector<ComplexD> &bs_,
		    const std::vector<ComplexD> &cs_,
		    const ComplexField &WallMass_)
    : Dw(Dw_),
      VertexGrid(Dw_->VertexGrid),
      FermionGrid5(FermionGrid5_),
      bs(bs_),
      cs(cs_),
      WallMass(WallMass_)
  {
    Ls = IcosahedralFiveDimLs(VertexGrid,FermionGrid5);
    GRID_ASSERT((int)bs.size()==Ls);
    GRID_ASSERT((int)cs.size()==Ls);
    GRID_ASSERT(WallMass.Grid()==VertexGrid);
    h_diag.resize(Ls);
    h_upper.resize(Ls);
    h_lower.resize(Ls);
    d_diag.resize(Ls);
    d_upper.resize(Ls);
    d_lower.resize(Ls);
  }
  // Uniform b, c and a uniform wall mass
  CayleyS2xRFermion(WilsonOperator *Dw_,
		    GridBase *FermionGrid5_,
		    RealD b,RealD c,RealD mass)
    : CayleyS2xRFermion(Dw_,FermionGrid5_,
			std::vector<ComplexD>(IcosahedralFiveDimLs(Dw_->VertexGrid,FermionGrid5_),ComplexD(b)),
			std::vector<ComplexD>(IcosahedralFiveDimLs(Dw_->VertexGrid,FermionGrid5_),ComplexD(c)),
			UniformField(Dw_->VertexGrid,mass))
  {
  }
  static ComplexField UniformField(GridBase *grid,RealD value)
  {
    ComplexField f(grid);
    f = scalar_type(value);
    return f;
  }

  GridBase *FermionGrid(void)
  {
    return FermionGrid5;
  }
  std::string Description(void)
  {
    std::stringstream sstream;
    sstream << "CayleyS2xRFermion Ls " << Ls << " b_0 " << bs[0] << " c_0 " << cs[0]
	    << " wall mass norm2 " << norm2(WallMass) << " ; kernel " << Dw->Description();
    return sstream.str();
  }
  void ImportGauge(const GaugeField &U)
  {
    Dw->ImportGauge(U);
  }

  ////////////////////////////////////////////////////////////////////////
  // Fifth dimension kernel, with the coefficients in h_diag, h_upper, h_lower:
  //
  //   out(s) = diag[s] phi(s) + upper[s] w_u Pa in(s+1) + lower[s] w_l Pb in(s-1)
  //
  //   dag = 0 : Pa = P_- , Pb = P_+ , wall factor -m(x)
  //   dag = 1 : Pa = P_+ , Pb = P_- , wall factor -conj(m(x))
  //
  // w_u is the wall factor at s = Ls-1 and w_l at s = 0; both are one elsewhere.
  // out may be the same field as phi.
  ////////////////////////////////////////////////////////////////////////
  void FifthDimensionKernel(const FermionField &in,const FermionField &phi,FermionField &out,int dag)
  {
    GRID_ASSERT(in.Grid()==FermionGrid5);
    GRID_ASSERT(phi.Grid()==FermionGrid5);
    GRID_ASSERT(out.Grid()==FermionGrid5);

    acceleratorCopyToDevice(&h_diag[0] ,&d_diag[0] ,Ls*sizeof(scalar_type));
    acceleratorCopyToDevice(&h_upper[0],&d_upper[0],Ls*sizeof(scalar_type));
    acceleratorCopyToDevice(&h_lower[0],&d_lower[0],Ls*sizeof(scalar_type));
    auto pdiag  = &d_diag[0];
    auto pupper = &d_upper[0];
    auto plower = &d_lower[0];

    autoView(in_v ,in ,AcceleratorRead);
    autoView(phi_v,phi,AcceleratorRead);
    autoView(out_v,out,AcceleratorWrite);
    autoView(m_v  ,WallMass,AcceleratorRead);

    const int ls = Ls;
    accelerator_for(sF,FermionGrid5->oSites(),Simd::Nsimd(),{
      int s  = sF%ls;
      int ss = sF-s;
      int sU = sF/ls;
      int su = ss+((s+1)%ls);
      int sl = ss+((s+ls-1)%ls);

      typedef decltype(coalescedRead(in_v[0]())) calcSpinor;
      calcSpinor up;
      calcSpinor lo;
      calcSpinor phi;
      calcSpinor tmp;

      tmp = coalescedRead(in_v[su]());
      if ( dag ) {
	spProj5p(up,tmp);
      } else {
	spProj5m(up,tmp);
      }
      tmp = coalescedRead(in_v[sl]());
      if ( dag ) {
	spProj5m(lo,tmp);
      } else {
	spProj5p(lo,tmp);
      }
      phi = coalescedRead(phi_v[sF]());
      acceleratorSynchronise();
      auto wall = coalescedRead(m_v[sU]());
      if ( dag ) {
	wall = conjugate(wall);
      }
      if ( s==ls-1 ) {
	up = wall*up;
	up = up*(-1.0);
      }
      if ( s==0 ) {
	lo = wall*lo;
	lo = lo*(-1.0);
      }
      tmp = pdiag[s]*phi + pupper[s]*up + plower[s]*lo;
      coalescedWrite(out_v[sF](),tmp);
    });
  }

  // out = ( b + c S ) in ; its adjoint for dag = 1
  void BplusCS(const FermionField &in,FermionField &out,int dag)
  {
    for(int s=0;s<Ls;s++){
      if ( dag ) {
	h_diag[s]  = scalar_type(conj(bs[s]));
	h_upper[s] = scalar_type(conj(cs[(s+1)%Ls]));
	h_lower[s] = scalar_type(conj(cs[(s+Ls-1)%Ls]));
      } else {
	h_diag[s]  = scalar_type(bs[s]);
	h_upper[s] = scalar_type(cs[s]);
	h_lower[s] = scalar_type(cs[s]);
      }
    }
    FifthDimensionKernel(in,in,out,dag);
  }
  // out = out - S in ; with the adjoint of S for dag = 1
  void SubtractS(const FermionField &in,FermionField &out,int dag)
  {
    for(int s=0;s<Ls;s++){
      h_diag[s]  = scalar_type(1.0);
      h_upper[s] = scalar_type(-1.0);
      h_lower[s] = scalar_type(-1.0);
    }
    FifthDimensionKernel(in,out,out,dag);
  }

  ////////////////////////////////////////////////////////////////////////
  // The operator
  ////////////////////////////////////////////////////////////////////////
  void M(const FermionField &in,FermionField &out)
  {
    FermionField tmp(FermionGrid5);
    BplusCS(in,tmp,0);
    Dw->M(tmp,out);
    out = out + in;
    SubtractS(in,out,0);
  }
  void Mdag(const FermionField &in,FermionField &out)
  {
    FermionField tmp(FermionGrid5);
    Dw->Mdag(in,tmp);
    BplusCS(tmp,out,1);
    out = out + in;
    SubtractS(in,out,1);
  }
  void MdagM(const FermionField &in,FermionField &out)
  {
    FermionField tmp(FermionGrid5);
    M(in,tmp);
    Mdag(tmp,out);
  }

  ////////////////////////////////////////////////////////////////////////
  // D_- = 1 - c_s D_W on every slice, and its adjoint.
  // For real uniform b, c and a real wall mass, with R the reflection s -> Ls-1-s,
  //   ( Gamma5 R ) M ( Gamma5 R ) D_-^dag = D_-^dag Mdag
  // i.e. D_-^-1 M is Gamma5 R hermitian; M itself is only for c = 0.
  ////////////////////////////////////////////////////////////////////////
  void Dminus(const FermionField &in,FermionField &out,int dag)
  {
    FermionField tmp(FermionGrid5);
    if ( dag ) {
      Dw->Mdag(in,tmp);
    } else {
      Dw->M(in,tmp);
    }
    // out(s) = in(s) - c_s tmp(s): the fifth dimension kernel with no hop, applied to tmp, then added
    for(int s=0;s<Ls;s++){
      h_diag[s]  = dag ? scalar_type(-conj(cs[s])) : scalar_type(-cs[s]);
      h_upper[s] = scalar_type(0.0);
      h_lower[s] = scalar_type(0.0);
    }
    FifthDimensionKernel(tmp,tmp,out,dag);
    out = out + in;
  }

  ////////////////////////////////////////////////////////////////////////
  // Physical 4D fields, in the convention of CayleyFermion5D:
  //   source   : D_- applied to  P_+ eta at s = 0 ,  P_- eta at s = Ls-1
  //   solution : q = P_- psi(0) + P_+ psi(Ls-1)
  // For a uniform wall mass m, solving M psi = source gives
  //   q = ( D_ov(m)^-1 - 1 ) eta / ( 1 - m ) ,   D_ov(m) = (1+m)/2 + (1-m)/2 Gamma5 eps_Ls(H)
  // with H = Gamma5 (b+c) D_W ( 2 + (b-c) D_W )^-1 and eps_Ls the tanh approximation to the sign function.
  ////////////////////////////////////////////////////////////////////////
  void ImportPhysicalSource(const FermionField &eta4,FermionField &src5)
  {
    GRID_ASSERT(eta4.Grid()==VertexGrid);
    Gamma G5(Gamma::Algebra::Gamma5);
    FermionField g5eta(VertexGrid);
    FermionField proj(VertexGrid);
    FermionField tmp(FermionGrid5);
    g5eta = G5*eta4;
    tmp = Zero();
    proj = (eta4 + g5eta)*0.5;
    IcosahedralInsertSlice(proj,tmp,0);
    proj = (eta4 - g5eta)*0.5;
    IcosahedralInsertSlice(proj,tmp,Ls-1);
    Dminus(tmp,src5,0);
  }
  void ExportPhysicalSolution(const FermionField &psi5,FermionField &q4)
  {
    GRID_ASSERT(q4.Grid()==VertexGrid);
    Gamma G5(Gamma::Algebra::Gamma5);
    FermionField a(VertexGrid);
    FermionField b(VertexGrid);
    FermionField g5(VertexGrid);
    IcosahedralExtractSlice(a,psi5,0);
    IcosahedralExtractSlice(b,psi5,Ls-1);
    g5 = G5*a;
    q4 = (a - g5)*0.5;
    g5 = G5*b;
    q4 = q4 + (b + g5)*0.5;
  }

  ////////////////////////////////////////////////////////////////////////
  // Link derivative in the convention of WilsonS2xRFermion::DhopDeriv, summed over s:
  //   delta Re < Y , M X > = - eps Re tr( P dMdU )
  // Only D_W depends on the links: < Y , D_W ( b + c S ) X >.
  ////////////////////////////////////////////////////////////////////////
  void DhopDeriv(const FermionField &X,const FermionField &Y,GaugeField &dMdU)
  {
    FermionField tmp(FermionGrid5);
    BplusCS(X,tmp,0);
    Dw->DhopDeriv(tmp,Y,dMdU);
  }
};

NAMESPACE_END(Grid);
