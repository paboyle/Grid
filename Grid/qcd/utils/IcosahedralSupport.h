/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./Grid/qcd/utils/IcosahedralSupport.h

    Copyright (C) 2025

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

#include <Grid/qcd/action/gauge/IcosahedralGaugeImpl.h>

NAMESPACE_BEGIN(Grid);

///////////////////////////////////////////////////////////
// Loops, staples, double storing and gauge transforms on S2 x R
//
// 3 links per edge site in icos-plane; 3.10.L^2xLt
// 1 temporal per vertex perp to plane; (10.L^2+2)xLt
//
// The kernels work on the pair (sphere links on the edge grid, flat links on the vertex grid).
// Gimpl::Split and Gimpl::Merge map to and from the unified field integrated by the HMC.
///////////////////////////////////////////////////////////
template< class Gimpl>
class IcosahedralSupport {
public:
  typedef typename Gimpl::Simd Simd;
  typedef typename Gimpl::scalar_type scalar_type;
  typedef typename Gimpl::SphereGaugeField GaugeField;    // edge grid, three forward in-sphere links
  typedef typename Gimpl::LinkField GaugeLinkField;
  typedef typename Gimpl::ComplexField ComplexField;
  typedef typename Gimpl::DoubledGaugeField DoubledGaugeField;
  typedef typename Gimpl::TriangleWeightField TriangleWeightField;
  typedef typename Gimpl::RectangleWeightField RectangleWeightField;
  //
  GridBase *VertexGrid;
  GridBase *EdgeGrid;

  IcosahedralStencil FaceStencil;
  IcosahedralStencil NNee; // edge neighbours with edge domain
  IcosahedralStencil NNev; // vertex neighbours but in edge domain
  IcosahedralStencil NNvv; // vertex neighbours with vertex domain
  IcosahedralStencil NNve; // edge neighbours with vertex domain

  IcosahedralStencil TimePlaqStencil;
  IcosahedralStencil TimeStapleStencil;
  
  IcosahedralSupport(GridBase *_VertexGrid,GridBase *_EdgeGrid)
    : FaceStencil (_EdgeGrid,_VertexGrid),
      NNee(_EdgeGrid,_VertexGrid),
      NNev(_EdgeGrid,_VertexGrid),
      NNve(_EdgeGrid,_VertexGrid),
      NNvv(_EdgeGrid,_VertexGrid),
      TimePlaqStencil(_EdgeGrid,_VertexGrid),
      TimeStapleStencil(_EdgeGrid,_VertexGrid),
      VertexGrid(_VertexGrid), EdgeGrid(_EdgeGrid)
  {
    FaceStencil.FaceStencil();

    // true/false is "vertexInput, VertexOutput"
    NNee.NearestNeighbourStencil(false,false);// edge input + output      ; used by face stencil
    NNev.NearestNeighbourStencil(true,false); // vertex input, edge ouput ; used by gauge transform
    NNvv.NearestNeighbourStencil(true,true);  // vertex input + output    ; used by Laplacian
    NNve.NearestNeighbourStencil(false,true); // edge input, vertex output; used by double store
    TimePlaqStencil.TemporalPlaquetteStencil();
    TimeStapleStencil.TemporalStapleStencil();
  }

  ////////////////////////////////////////////////////////////////////////////////////
  // Traces of the two forward triangles of each edge site
  //   plaq1 : U_x(z) U_y(z+x) adj(U_d(z))
  //   plaq2 : U_y(z) U_x(z+y) adj(U_d(z))
  ////////////////////////////////////////////////////////////////////////////////////
  void ForwardTriangles(GaugeField &Umu,ComplexField &plaq1,ComplexField &plaq2)
  {
    {
      autoView(Umu_v,Umu,AcceleratorRead);
      autoView(plaq1_v,plaq1,AcceleratorWriteDiscard);
      autoView(plaq2_v,plaq2,AcceleratorWriteDiscard);
      autoView(stencil_v,FaceStencil,AcceleratorRead);

      accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{
	
	auto Lx = Umu_v(ss)(IcosahedronPatchX);
	auto Ly = Umu_v(ss)(IcosahedronPatchY);
	auto Ld = Umu_v(ss)(IcosahedronPatchDiagonal);

	// for trace [ U_x(z) U_y(z+\hat x) adj(U_d(z)) ]
	{
	  auto SE1 = stencil_v.GetEntry(0,ss);
	  auto doAdj = SE1->_adjoint;
	  auto pol   = SE1->_polarisation;
	  auto s1    = SE1->_offset;
	  auto L1 = Umu_v(s1)(pol);
	  if(doAdj) {
	    L1 = adj(L1);
	  }

	  coalescedWrite(plaq1_v[ss](),trace(Lx*L1*adj(Ld) ) );
	}

	// for trace [  U_y(z) U_x(z+\hat y) adj(U_d(z))   ]
	{
	  auto SE2 = stencil_v.GetEntry(1,ss);
	  auto doAdj = SE2->_adjoint;
	  auto pol   = SE2->_polarisation;
	  auto s2    = SE2->_offset;
	  auto L2 = Umu_v(s2)(pol);
	  if(doAdj) {
	    L2 = adj(L2);
	  }
	  coalescedWrite(plaq2_v[ss](),trace(Ly*L2*adj(Ld) ) );
	}
      });
    }
  }

  // Staples for gauge force
  void IcosahedralStaples(GaugeField &Umu,
			  GaugeLinkField &stapleXY,
			  GaugeLinkField &stapleYX,
			  GaugeLinkField &stapleXD,
			  GaugeLinkField &stapleDX,
			  GaugeLinkField &stapleYD,
			  GaugeLinkField &stapleDY)
  {
      autoView(Umu_v,Umu,AcceleratorRead);
      autoView(stapleXY_v,stapleXY,AcceleratorWriteDiscard);
      autoView(stapleYX_v,stapleYX,AcceleratorWriteDiscard);
      autoView(stapleXD_v,stapleXD,AcceleratorWriteDiscard);
      autoView(stapleDX_v,stapleDX,AcceleratorWriteDiscard);
      autoView(stapleYD_v,stapleYD,AcceleratorWriteDiscard);
      autoView(stapleDY_v,stapleDY,AcceleratorWriteDiscard);
      autoView(stencil_v,NNee,AcceleratorRead);

      
      const int ent_Xp = 0;
      const int ent_Yp = 1;
      const int ent_Xm = 3;
      const int ent_Ym = 4;

      accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

	  // Three forward links from this site
	auto Lx = Umu_v(ss)(IcosahedronPatchX);
	auto Ly = Umu_v(ss)(IcosahedronPatchY);
	auto Ld = Umu_v(ss)(IcosahedronPatchDiagonal);

	///////////////////////////////////////////////////////////////////
	// Terms for the staple orthog to PlusDiagonal
	///////////////////////////////////////////////////////////////////
	// adj( U_y(z+\hat x)) adj(U_x(z)) 
	{
	  auto SE1 = stencil_v.GetEntry(ent_Xp,ss);
	  auto doAdj = SE1->_adjoint;
	  auto pol   = SE1->_polarisation;
	  auto s1    = SE1->_offset;
	  auto Ly_at_xp = Umu_v(s1)(pol);
	  if(doAdj) {
	    Ly_at_xp = adj(Ly_at_xp);
	  }
	  coalescedWrite(stapleXY_v[ss](),adj(Ly_at_xp)*adj(Lx)  );
	}
	// adj( U_y(z) )  adj(U_x(z+\hat y))
	{
	  auto SE2 = stencil_v.GetEntry(ent_Yp,ss);
	  auto doAdj = SE2->_adjoint;
	  auto pol   = SE2->_polarisation;
	  auto s2    = SE2->_offset;
	  auto Lx_at_yp = Umu_v(s2)(pol);
	  if(doAdj) {
	    Lx_at_yp = adj(Lx_at_yp);
	  }

	  coalescedWrite(stapleYX_v[ss](),adj(Lx_at_yp)*adj(Ly) );
	}
	///////////////////////////////////////////////////////////////////
	// Terms for the staple covering Xp : Dp Yp(x++) and Yp(y--) Dp(y--)
	///////////////////////////////////////////////////////////////////
	// U_y(z+\hat x)*adj(U_d(z)) 
	{
	  auto SE1 = stencil_v.GetEntry(ent_Xp,ss);
	  auto doAdj = SE1->_adjoint;
	  auto pol   = SE1->_polarisation;
	  auto s1    = SE1->_offset;
	  auto Ly_at_xp = Umu_v(s1)(pol);
	  if(doAdj) {
	    Ly_at_xp = adj(Ly_at_xp);
	  }
	  coalescedWrite(stapleDY_v[ss](), Ly_at_xp *adj(Ld));
	}
	//  adj(U_d(z-\hat y)) U_y(z-\hat y)
	{
	  auto SE2 = stencil_v.GetEntry(ent_Ym,ss);
	  auto doAdj = SE2->_adjoint;
	  auto pol   = SE2->_polarisation;
	  auto s2    = SE2->_offset;
	  int pol1 = IcosahedronPatchY;
	  int pol2 = IcosahedronPatchDiagonal;
	  if ( pol != IcosahedronPatchDiagonal ) {
	    pol1 = IcosahedronPatchDiagonal;
	    pol2 = IcosahedronPatchX;
	  }
	  auto Ly_at_ym = Umu_v(s2)(pol1);
	  auto Ld_at_ym = Umu_v(s2)(pol2);
	  coalescedWrite(stapleYD_v[ss](),adj(Ld_at_ym)*Ly_at_ym );
	}
	///////////////////////////////////////////////////////////////////
	// Terms for the staple covering Yp : Dp Xp(y++) and Xp(x--) Dp(x--)
	///////////////////////////////////////////////////////////////////
	//  U_x(z+\hat y)adj(U_d(z))
	{
	  auto SE1 = stencil_v.GetEntry(ent_Yp,ss);
	  auto doAdj = SE1->_adjoint;
	  auto pol   = SE1->_polarisation;
	  auto s1    = SE1->_offset;
	  auto Lx_at_yp = Umu_v(s1)(pol);
	  if(doAdj) {
	    Lx_at_yp = adj(Lx_at_yp);
	  }
	  coalescedWrite(stapleDX_v[ss](),Lx_at_yp*adj(Ld) );
	}

	//  adj(U_d(z-\hat x))U_x(z-\hat x)
	{
	  auto SE2 = stencil_v.GetEntry(ent_Xm,ss);
	  auto doAdj = SE2->_adjoint;
	  auto pol   = SE2->_polarisation;
	  auto s2    = SE2->_offset;
	  int pol1 = IcosahedronPatchX;
	  int pol2 = IcosahedronPatchDiagonal;
	  if ( pol != IcosahedronPatchDiagonal ) {
	    pol1 = IcosahedronPatchDiagonal;
	    pol2 = IcosahedronPatchY;
	  }
	  auto Lx_at_xm = Umu_v(s2)(pol1);
	  auto Ld_at_xm = Umu_v(s2)(pol2);
	  coalescedWrite(stapleXD_v[ss](),adj(Ld_at_xm)*Lx_at_xm );
	}
      });
  }
  
  ////////////////////////////////////////////////////////////////////////////////////
  // Staples of the in-sphere triangles, summed per link, each multiplied by the weight
  // of its triangle. W(z)(k) is the weight of forward triangle k of edge site z:
  //   k=0 : U_x(z) U_y(z+x) adj(U_d(z))
  //   k=1 : U_y(z) U_x(z+y) adj(U_d(z))
  // Every link lies in two triangles. link x staple is a closed loop.
  ////////////////////////////////////////////////////////////////////////////////////
  void SphereStaples(GaugeField &Umu,
		     TriangleWeightField &W,
		     GaugeLinkField &stapleX,
		     GaugeLinkField &stapleY,
		     GaugeLinkField &stapleD)
  {
      autoView(Umu_v,Umu,AcceleratorRead);
      autoView(W_v,W,AcceleratorRead);
      autoView(stapleX_v,stapleX,AcceleratorWriteDiscard);
      autoView(stapleY_v,stapleY,AcceleratorWriteDiscard);
      autoView(stapleD_v,stapleD,AcceleratorWriteDiscard);
      autoView(stencil_v,NNee,AcceleratorRead);

      const int ent_Xp = 0;
      const int ent_Yp = 1;
      const int ent_Xm = 3;
      const int ent_Ym = 4;

      accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

	// Three forward links from this site and the weights of its two forward triangles
	auto Lx = Umu_v(ss)(IcosahedronPatchX);
	auto Ly = Umu_v(ss)(IcosahedronPatchY);
	auto Ld = Umu_v(ss)(IcosahedronPatchDiagonal);
	auto W0 = W_v(ss)(0);
	auto W1 = W_v(ss)(1);

	// U_y(z+\hat x)
	auto SE = stencil_v.GetEntry(ent_Xp,ss);
	auto Ly_at_xp = Umu_v(SE->_offset)(SE->_polarisation);
	if(SE->_adjoint) {
	  Ly_at_xp = adj(Ly_at_xp);
	}
	// U_x(z+\hat y)
	SE = stencil_v.GetEntry(ent_Yp,ss);
	auto Lx_at_yp = Umu_v(SE->_offset)(SE->_polarisation);
	if(SE->_adjoint) {
	  Lx_at_yp = adj(Lx_at_yp);
	}
	///////////////////////////////////////////////////////////////////
	// Diagonal link: the two forward triangles of this site
	///////////////////////////////////////////////////////////////////
	coalescedWrite(stapleD_v[ss](),W0*(adj(Ly_at_xp)*adj(Lx)) + W1*(adj(Lx_at_yp)*adj(Ly)));

	///////////////////////////////////////////////////////////////////
	// X link: forward triangle 0 of this site, and the triangle below owned by the Ym neighbour.
	// Within a patch that is its triangle 1; across a patch seam the basis rotates and it is triangle 0.
	///////////////////////////////////////////////////////////////////
	{
	  SE = stencil_v.GetEntry(ent_Ym,ss);
	  uint64_t s2 = SE->_offset;
	  int pol1 = IcosahedronPatchY;
	  int pol2 = IcosahedronPatchDiagonal;
	  int tri  = 1;
	  if ( SE->_polarisation != IcosahedronPatchDiagonal ) {
	    pol1 = IcosahedronPatchDiagonal;
	    pol2 = IcosahedronPatchX;
	    tri  = 0;
	  }
	  auto Ly_at_ym = Umu_v(s2)(pol1);
	  auto Ld_at_ym = Umu_v(s2)(pol2);
	  auto W_at_ym  = W_v(s2)(tri);
	  coalescedWrite(stapleX_v[ss](),W0*(Ly_at_xp*adj(Ld)) + W_at_ym*(adj(Ld_at_ym)*Ly_at_ym));
	}
	///////////////////////////////////////////////////////////////////
	// Y link: forward triangle 1 of this site, and the triangle owned by the Xm neighbour.
	// Within a patch that is its triangle 0; across a patch seam it is triangle 1.
	///////////////////////////////////////////////////////////////////
	{
	  SE = stencil_v.GetEntry(ent_Xm,ss);
	  uint64_t s2 = SE->_offset;
	  int pol1 = IcosahedronPatchX;
	  int pol2 = IcosahedronPatchDiagonal;
	  int tri  = 0;
	  if ( SE->_polarisation != IcosahedronPatchDiagonal ) {
	    pol1 = IcosahedronPatchDiagonal;
	    pol2 = IcosahedronPatchY;
	    tri  = 1;
	  }
	  auto Lx_at_xm = Umu_v(s2)(pol1);
	  auto Ld_at_xm = Umu_v(s2)(pol2);
	  auto W_at_xm  = W_v(s2)(tri);
	  coalescedWrite(stapleY_v[ss](),W1*(Lx_at_yp*adj(Ld)) + W_at_xm*(adj(Ld_at_xm)*Lx_at_xm));
	}
      });
  }

  ////////////////////////////////////////////////////////////////////////////////////
  // Additive kernels for non-compact U(1)
  //
  // The links are algebra elements A = i theta (anti-Hermitian 1x1), so that adj(A) = -A
  // supplies the orientation sign of a link traversed backwards. Each kernel below is the
  // multiplicative kernel of the same loop with products of links replaced by sums.
  //
  // Loop angles are returned as real numbers in complex fields. Loop sums are returned as
  // i x angle, per link, with every loop oriented so that the link itself is positive.
  ////////////////////////////////////////////////////////////////////////////////////

  // Angles of the two forward triangles of each edge site; mirrors ForwardTriangles
  void ForwardTriangleAngles(GaugeField &Amu,ComplexField &ang0,ComplexField &ang1)
  {
    autoView(Amu_v,Amu,AcceleratorRead);
    autoView(ang0_v,ang0,AcceleratorWriteDiscard);
    autoView(ang1_v,ang1,AcceleratorWriteDiscard);
    autoView(stencil_v,FaceStencil,AcceleratorRead);

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      auto Lx = Amu_v(ss)(IcosahedronPatchX);
      auto Ly = Amu_v(ss)(IcosahedronPatchY);
      auto Ld = Amu_v(ss)(IcosahedronPatchDiagonal);

      // A_x(z) + A_y(z+\hat x) - A_d(z)
      {
	auto SE = stencil_v.GetEntry(0,ss);
	auto L1 = Amu_v(SE->_offset)(SE->_polarisation);
	if(SE->_adjoint) {
	  L1 = adj(L1);
	}
	coalescedWrite(ang0_v[ss](),timesMinusI(trace(Lx+L1+adj(Ld))));
      }
      // A_y(z) + A_x(z+\hat y) - A_d(z)
      {
	auto SE = stencil_v.GetEntry(1,ss);
	auto L2 = Amu_v(SE->_offset)(SE->_polarisation);
	if(SE->_adjoint) {
	  L2 = adj(L2);
	}
	coalescedWrite(ang1_v[ss](),timesMinusI(trace(Ly+L2+adj(Ld))));
      }
    });
  }

  // Angles of the three sphere-flat rectangles of each edge site; mirrors TemporalPlaquette
  void TemporalPlaquetteAngles(GaugeLinkField &At,GaugeField &Amu,ComplexField &angX,ComplexField &angY,ComplexField &angD)
  {
    autoView(Amu_v,Amu,AcceleratorRead);
    autoView(At_v,At,AcceleratorRead);
    autoView(angX_v,angX,AcceleratorWriteDiscard);
    autoView(angY_v,angY,AcceleratorWriteDiscard);
    autoView(angD_v,angD,AcceleratorWriteDiscard);
    autoView(stencil_v,TimePlaqStencil,AcceleratorRead);

    const int ent_Tp = 0;
    const int ent_Xp = 1;
    const int ent_Yp = 2;
    const int ent_Dp = 3;

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      auto Lx = Amu_v(ss)(IcosahedronPatchX);
      auto Ly = Amu_v(ss)(IcosahedronPatchY);
      auto Ld = Amu_v(ss)(IcosahedronPatchDiagonal);
      auto Lt = At_v(ss)();

      auto SE = stencil_v.GetEntry(ent_Tp,ss);
      uint64_t tp_idx = SE->_offset;
      int rot = SE->_permute ? 1 : 0;
      auto Ltp_x = coalescedReadRotate(Amu_v[tp_idx](IcosahedronPatchX),rot);
      auto Ltp_y = coalescedReadRotate(Amu_v[tp_idx](IcosahedronPatchY),rot);
      auto Ltp_d = coalescedReadRotate(Amu_v[tp_idx](IcosahedronPatchDiagonal),rot);

      SE = stencil_v.GetEntry(ent_Xp,ss);
      auto Lxp_t = At_v(SE->_offset)();
      SE = stencil_v.GetEntry(ent_Yp,ss);
      auto Lyp_t = At_v(SE->_offset)();
      SE = stencil_v.GetEntry(ent_Dp,ss);
      auto Ldp_t = At_v(SE->_offset)();

      coalescedWrite(angX_v[ss](),timesMinusI(trace(Lx+Lxp_t+adj(Ltp_x)+adj(Lt))));
      coalescedWrite(angY_v[ss](),timesMinusI(trace(Ly+Lyp_t+adj(Ltp_y)+adj(Lt))));
      coalescedWrite(angD_v[ss](),timesMinusI(trace(Ld+Ldp_t+adj(Ltp_d)+adj(Lt))));
    });
  }

  // Per in-sphere link, the sum over its two triangles of weight x (i x triangle angle); mirrors SphereStaples
  void SphereLoopSums(GaugeField &Amu,
		      TriangleWeightField &W,
		      GaugeLinkField &sumX,
		      GaugeLinkField &sumY,
		      GaugeLinkField &sumD)
  {
    autoView(Amu_v,Amu,AcceleratorRead);
    autoView(W_v,W,AcceleratorRead);
    autoView(sumX_v,sumX,AcceleratorWriteDiscard);
    autoView(sumY_v,sumY,AcceleratorWriteDiscard);
    autoView(sumD_v,sumD,AcceleratorWriteDiscard);
    autoView(stencil_v,NNee,AcceleratorRead);

    const int ent_Xp = 0;
    const int ent_Yp = 1;
    const int ent_Xm = 3;
    const int ent_Ym = 4;

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      auto Lx = Amu_v(ss)(IcosahedronPatchX);
      auto Ly = Amu_v(ss)(IcosahedronPatchY);
      auto Ld = Amu_v(ss)(IcosahedronPatchDiagonal);
      auto W0 = W_v(ss)(0);
      auto W1 = W_v(ss)(1);

      // A_y(z+\hat x)
      auto SE = stencil_v.GetEntry(ent_Xp,ss);
      auto Ly_at_xp = Amu_v(SE->_offset)(SE->_polarisation);
      if(SE->_adjoint) {
	Ly_at_xp = adj(Ly_at_xp);
      }
      // A_x(z+\hat y)
      SE = stencil_v.GetEntry(ent_Yp,ss);
      auto Lx_at_yp = Amu_v(SE->_offset)(SE->_polarisation);
      if(SE->_adjoint) {
	Lx_at_yp = adj(Lx_at_yp);
      }
      // Diagonal link: the two forward triangles of this site
      coalescedWrite(sumD_v[ss](),W0*(Ld+adj(Ly_at_xp)+adj(Lx)) + W1*(Ld+adj(Lx_at_yp)+adj(Ly)));

      // X link: forward triangle 0 of this site and the triangle owned by the Ym neighbour (seam rule as SphereStaples)
      {
	SE = stencil_v.GetEntry(ent_Ym,ss);
	uint64_t s2 = SE->_offset;
	int pol1 = IcosahedronPatchY;
	int pol2 = IcosahedronPatchDiagonal;
	int tri  = 1;
	if ( SE->_polarisation != IcosahedronPatchDiagonal ) {
	  pol1 = IcosahedronPatchDiagonal;
	  pol2 = IcosahedronPatchX;
	  tri  = 0;
	}
	auto Ly_at_ym = Amu_v(s2)(pol1);
	auto Ld_at_ym = Amu_v(s2)(pol2);
	auto W_at_ym  = W_v(s2)(tri);
	coalescedWrite(sumX_v[ss](),W0*(Lx+Ly_at_xp+adj(Ld)) + W_at_ym*(Lx+adj(Ld_at_ym)+Ly_at_ym));
      }
      // Y link: forward triangle 1 of this site and the triangle owned by the Xm neighbour
      {
	SE = stencil_v.GetEntry(ent_Xm,ss);
	uint64_t s2 = SE->_offset;
	int pol1 = IcosahedronPatchX;
	int pol2 = IcosahedronPatchDiagonal;
	int tri  = 0;
	if ( SE->_polarisation != IcosahedronPatchDiagonal ) {
	  pol1 = IcosahedronPatchDiagonal;
	  pol2 = IcosahedronPatchY;
	  tri  = 1;
	}
	auto Lx_at_xm = Amu_v(s2)(pol1);
	auto Ld_at_xm = Amu_v(s2)(pol2);
	auto W_at_xm  = W_v(s2)(tri);
	coalescedWrite(sumY_v[ss](),W1*(Ly+Lx_at_yp+adj(Ld)) + W_at_xm*(Ly+adj(Ld_at_xm)+Lx_at_xm));
      }
    });
  }

  // Per link, the sum over its sphere-flat rectangles of weight x (i x rectangle angle); mirrors TemporalStaples
  void TemporalLoopSums(GaugeLinkField &At,
			GaugeField &Amu,
			RectangleWeightField &W,
			GaugeLinkField &sumX,
			GaugeLinkField &sumY,
			GaugeLinkField &sumD,
			GaugeLinkField &sumT)
  {
    autoView(Amu_v,Amu,AcceleratorRead);
    autoView(At_v,At,AcceleratorRead);
    autoView(W_v,W,AcceleratorRead);

    autoView(sumX_v,sumX,AcceleratorWriteDiscard);
    autoView(sumY_v,sumY,AcceleratorWriteDiscard);
    autoView(sumD_v,sumD,AcceleratorWriteDiscard);
    autoView(sumT_v,sumT,AcceleratorWriteDiscard);

    autoView(stencil_v,TimeStapleStencil,AcceleratorRead);

    const int ent_Tp   = 0;
    const int ent_Xp   = 1;
    const int ent_Yp   = 2;
    const int ent_Dp   = 3;
    const int ent_Tm   = 4;
    const int ent_TmXp = 5;
    const int ent_TmYp = 6;
    const int ent_TmDp = 7;
    const int ent_Xm   = 8;
    const int ent_Ym   = 9;
    const int ent_Dm   = 10;
    const int ent_XmTp = 11;
    const int ent_YmTp = 12;
    const int ent_DmTp = 13;

    const int Nsimdm1 = Simd::Nsimd()-1;

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      auto Lx = Amu_v(ss)(IcosahedronPatchX);
      auto Ly = Amu_v(ss)(IcosahedronPatchY);
      auto Ld = Amu_v(ss)(IcosahedronPatchDiagonal);
      auto Lt = At_v(ss)();
      auto Wx = W_v(ss)(IcosahedronPatchX);
      auto Wy = W_v(ss)(IcosahedronPatchY);
      auto Wd = W_v(ss)(IcosahedronPatchDiagonal);

      // Forward in the flat direction
      auto SE = stencil_v.GetEntry(ent_Tp,ss);
      uint64_t s = SE->_offset;
      int rot    = SE->_permute ? 1 : 0;
      auto Lx_at_tp = coalescedReadRotate(Amu_v[s](IcosahedronPatchX),rot);
      auto Ly_at_tp = coalescedReadRotate(Amu_v[s](IcosahedronPatchY),rot);
      auto Ld_at_tp = coalescedReadRotate(Amu_v[s](IcosahedronPatchDiagonal),rot);

      SE = stencil_v.GetEntry(ent_Xp,ss);
      auto Lt_at_xp = At_v(SE->_offset)();
      SE = stencil_v.GetEntry(ent_Yp,ss);
      auto Lt_at_yp = At_v(SE->_offset)();
      SE = stencil_v.GetEntry(ent_Dp,ss);
      auto Lt_at_dp = At_v(SE->_offset)();

      // Backward in the flat direction
      SE  = stencil_v.GetEntry(ent_Tm,ss);
      s   = SE->_offset;
      rot = SE->_permute ? Nsimdm1 : 0;
      auto Lt_at_tm = coalescedReadRotate(At_v[s](),rot);
      auto Lx_at_tm = coalescedReadRotate(Amu_v[s](IcosahedronPatchX),rot);
      auto Ly_at_tm = coalescedReadRotate(Amu_v[s](IcosahedronPatchY),rot);
      auto Ld_at_tm = coalescedReadRotate(Amu_v[s](IcosahedronPatchDiagonal),rot);
      auto Wx_at_tm = coalescedReadRotate(W_v[s](IcosahedronPatchX),rot);
      auto Wy_at_tm = coalescedReadRotate(W_v[s](IcosahedronPatchY),rot);
      auto Wd_at_tm = coalescedReadRotate(W_v[s](IcosahedronPatchDiagonal),rot);

      SE  = stencil_v.GetEntry(ent_TmXp,ss);
      rot = SE->_permute ? Nsimdm1 : 0;
      auto Lt_at_tmxp = coalescedReadRotate(At_v[SE->_offset](),rot);
      SE  = stencil_v.GetEntry(ent_TmYp,ss);
      rot = SE->_permute ? Nsimdm1 : 0;
      auto Lt_at_tmyp = coalescedReadRotate(At_v[SE->_offset](),rot);
      SE  = stencil_v.GetEntry(ent_TmDp,ss);
      rot = SE->_permute ? Nsimdm1 : 0;
      auto Lt_at_tmdp = coalescedReadRotate(At_v[SE->_offset](),rot);

      coalescedWrite(sumX_v[ss](),Wx*(Lx+Lt_at_xp+adj(Lx_at_tp)+adj(Lt)) + Wx_at_tm*(Lx+adj(Lt_at_tmxp)+adj(Lx_at_tm)+Lt_at_tm));
      coalescedWrite(sumY_v[ss](),Wy*(Ly+Lt_at_yp+adj(Ly_at_tp)+adj(Lt)) + Wy_at_tm*(Ly+adj(Lt_at_tmyp)+adj(Ly_at_tm)+Lt_at_tm));
      coalescedWrite(sumD_v[ss](),Wd*(Ld+Lt_at_dp+adj(Ld_at_tp)+adj(Lt)) + Wd_at_tm*(Ld+adj(Lt_at_tmdp)+adj(Ld_at_tm)+Lt_at_tm));

      // Flat link: rectangles on the three forward sphere links
      auto sT = Wx*(Lt+Lx_at_tp+adj(Lt_at_xp)+adj(Lx));
      sT = sT + Wy*(Lt+Ly_at_tp+adj(Lt_at_yp)+adj(Ly));
      sT = sT + Wd*(Lt+Ld_at_tp+adj(Lt_at_dp)+adj(Ld));

      // Flat link: rectangles on the backward sphere links, owned by the neighbour
      {
	SE = stencil_v.GetEntry(ent_Xm,ss);
	s  = SE->_offset;
	int pol = SE->_polarisation;
	auto Lt_at_xm = At_v(s)();
	auto Lx_at_xm = Amu_v(s)(pol);
	auto Wx_at_xm = W_v(s)(pol);
	SE  = stencil_v.GetEntry(ent_XmTp,ss);
	rot = SE->_permute ? 1 : 0;
	auto Lx_at_xmtp = coalescedReadRotate(Amu_v[SE->_offset](pol),rot);
	sT = sT + Wx_at_xm*(Lt+adj(Lx_at_xmtp)+adj(Lt_at_xm)+Lx_at_xm);
      }
      {
	SE = stencil_v.GetEntry(ent_Ym,ss);
	s  = SE->_offset;
	int pol = SE->_polarisation;
	auto Lt_at_ym = At_v(s)();
	auto Ly_at_ym = Amu_v(s)(pol);
	auto Wy_at_ym = W_v(s)(pol);
	SE  = stencil_v.GetEntry(ent_YmTp,ss);
	rot = SE->_permute ? 1 : 0;
	auto Ly_at_ymtp = coalescedReadRotate(Amu_v[SE->_offset](pol),rot);
	sT = sT + Wy_at_ym*(Lt+adj(Ly_at_ymtp)+adj(Lt_at_ym)+Ly_at_ym);
      }
      SE = stencil_v.GetEntry(ent_Dm,ss);
      if ( !SE->_missing_link ) {
	s  = SE->_offset;
	int pol = SE->_polarisation;
	auto Lt_at_dm = At_v(s)();
	auto Ld_at_dm = Amu_v(s)(pol);
	auto Wd_at_dm = W_v(s)(pol);
	SE  = stencil_v.GetEntry(ent_DmTp,ss);
	rot = SE->_permute ? 1 : 0;
	auto Ld_at_dmtp = coalescedReadRotate(Amu_v[SE->_offset](pol),rot);
	sT = sT + Wd_at_dm*(Lt+adj(Ld_at_dmtp)+adj(Lt_at_dm)+Ld_at_dm);
      }
      coalescedWrite(sumT_v[ss](),sT);
    });

    // Flat links on the poles: one rectangle per hemi-patch
    uint64_t cart_sites = VertexGrid->CartesianOsites();
    uint64_t pole_sites = VertexGrid->oSites() - cart_sites;

    accelerator_for(sss,pole_sites,Simd::Nsimd(),{

      uint64_t ss = sss+cart_sites;

      auto Lt = At_v(ss)();
      auto sT = Lt;
      sT = Zero();

      for(int h=0;h<HemiPatches;h++){
	auto SE = stencil_v.GetEntry(2*h,ss);
	uint64_t s = SE->_offset;
	int pol    = SE->_polarisation;
	auto Li  = Amu_v(s)(pol);
	auto Lth = At_v(s)();
	auto Wi  = W_v(s)(pol);

	SE = stencil_v.GetEntry(2*h+1,ss);
	int rot = SE->_permute ? 1 : 0;
	auto Litp = coalescedReadRotate(Amu_v[SE->_offset](pol),rot);

	sT = sT + Wi*(Lt+adj(Litp)+adj(Lth)+Li);
      }
      coalescedWrite(sumT_v[ss](),sT);
    });
  }

  // A -> A + d(lambda): A_mu(z) -> A_mu(z) + lambda(z) - lambda(z+mu), lambda = i x real on the vertex grid.
  // Mirrors GaugeTransform with g = exp(lambda).
  void GaugeShift(GaugeLinkField &lambda, GaugeField &Amu, GaugeLinkField &At)
  {
    autoView(Amu_v,Amu,AcceleratorWrite); // updated in place
    autoView(At_v,At,AcceleratorWrite);
    autoView(l_v,lambda,AcceleratorRead);
    autoView(stencil_v ,NNev,AcceleratorRead);
    autoView(stencil_vv,NNvv,AcceleratorRead);

    const int ent_Xp = 0;
    const int ent_Yp = 1;
    const int ent_Dp = 2;

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      auto SE = stencil_v.GetEntry(ent_Xp,ss);
      uint64_t xp_idx = SE->_offset;
      SE = stencil_v.GetEntry(ent_Yp,ss);
      uint64_t yp_idx = SE->_offset;
      SE = stencil_v.GetEntry(ent_Dp,ss);
      uint64_t dp_idx = SE->_offset;

      auto l  = l_v(ss)();
      auto lx = l_v(xp_idx)();
      auto ly = l_v(yp_idx)();
      auto ld = l_v(dp_idx)();

      auto ax = Amu_v(ss)(IcosahedronPatchX);
      auto ay = Amu_v(ss)(IcosahedronPatchY);
      auto ad = Amu_v(ss)(IcosahedronPatchDiagonal);

      ax = l+ax+adj(lx);
      ay = l+ay+adj(ly);
      ad = l+ad+adj(ld);

      coalescedWrite(Amu_v[ss](IcosahedronPatchX),ax);
      coalescedWrite(Amu_v[ss](IcosahedronPatchY),ay);
      coalescedWrite(Amu_v[ss](IcosahedronPatchDiagonal),ad);
    });

    const int ent_Tp = 6;
    accelerator_for(ss,VertexGrid->oSites(),Simd::Nsimd(),{
      auto at = At_v(ss)();
      auto l  = l_v(ss)();
      auto SE = stencil_vv.GetEntry(ent_Tp,ss);
      auto ltp = coalescedReadRotate(l_v[SE->_offset](),SE->_permute ? 1 : 0);
      at = l+at+adj(ltp);
      coalescedWrite(At_v[ss](),at);
    });
  }

  template<class MatterField>
  void Laplacian(MatterField &in,MatterField &out)
  {
    autoView(out_v,out,AcceleratorWriteDiscard);
    autoView(in_v,in,AcceleratorRead);
    autoView(stencil_v,NNvv,AcceleratorRead);


    const int ent_Xp = 0;
    const int ent_Yp = 1;
    const int ent_Dp = 2;
    const int ent_Xm = 3;
    const int ent_Ym = 4;
    const int ent_Dm = 5;
    const int ent_Tp = 6;
    const int ent_Tm = 7;
    
    accelerator_for(ss,VertexGrid->oSites(),Simd::Nsimd(),{
	  
      auto SE = stencil_v.GetEntry(ent_Xp,ss);
      uint64_t xp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Yp,ss);
      uint64_t yp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Dp,ss);
      uint64_t dp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Xm,ss);
      uint64_t xm_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Ym,ss);
      uint64_t ym_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Dm,ss);
      uint64_t dm_idx = SE->_offset;
      int missingLink = SE->_missing_link;

      SE = stencil_v.GetEntry(ent_Tm,ss);
      uint64_t tm_idx = SE->_offset;
      int permuteTm   = SE->_permute;
      
      SE = stencil_v.GetEntry(ent_Tp,ss);
      uint64_t tp_idx = SE->_offset;
      int permuteTp   = SE->_permute;
      
      auto i    = in_v(ss)();
      auto inxp = in_v(xp_idx)();
      auto inyp = in_v(yp_idx)();
      auto indp = in_v(dp_idx)();
      auto inxm = in_v(xm_idx)();
      auto inym = in_v(ym_idx)();
      auto indm = in_v(dm_idx)();

      const int Nsimdm1 = Simd::Nsimd()-1;
      auto intm = coalescedReadRotate(in_v[tm_idx](),permuteTm ? Nsimdm1 : 0);
      auto intp = coalescedReadRotate(in_v[tp_idx](),permuteTp ? 1 : 0);

      auto o    = i;

      if ( missingLink ) {
	o = (1.0/5.0)*(inxp+inyp+indp+inxm+inym)-i;
      } else {
	o = (1.0/6.0)*(inxp+inyp+indp+inxm+inym+indm)-i;
      }
      o = o + (1.0/2.0)*(intp+intm)-i; // Coefficients need to be supplied; relative time/space weight
      coalescedWrite(out_v[ss](),o);
    });
  }


  ////////////////////////////////////////////////////////////////////////////////////
  // Staples of the sphere-flat rectangles, each multiplied by the weight of its rectangle.
  // W(z)(pol) is the weight of the rectangle built on forward link pol of edge site z.
  //
  // Sphere links : the rectangles forward and backward in the flat direction.
  // Flat links   : the rectangles on every sphere link touching the vertex, poles included.
  //
  // Lines start at the far end of the link and return to its origin, so that
  // link x staple is a closed loop.
  ////////////////////////////////////////////////////////////////////////////////////
  void TemporalStaples(GaugeLinkField &Ut,
		       GaugeField &Umu,
		       RectangleWeightField &W,
		       GaugeLinkField &stapleX,
		       GaugeLinkField &stapleY,
		       GaugeLinkField &stapleD,
		       GaugeLinkField &stapleT)
  {
      autoView(Umu_v,Umu,AcceleratorRead);
      autoView(Ut_v,Ut,AcceleratorRead);
      autoView(W_v,W,AcceleratorRead);

      autoView(stapleX_v,stapleX,AcceleratorWriteDiscard);
      autoView(stapleY_v,stapleY,AcceleratorWriteDiscard);
      autoView(stapleD_v,stapleD,AcceleratorWriteDiscard);
      autoView(stapleT_v,stapleT,AcceleratorWriteDiscard);

      autoView(stencil_v,TimeStapleStencil,AcceleratorRead);

      const int ent_Tp   = 0;
      const int ent_Xp   = 1;
      const int ent_Yp   = 2;
      const int ent_Dp   = 3;
      const int ent_Tm   = 4;
      const int ent_TmXp = 5;
      const int ent_TmYp = 6;
      const int ent_TmDp = 7;
      const int ent_Xm   = 8;
      const int ent_Ym   = 9;
      const int ent_Dm   = 10;
      const int ent_XmTp = 11;
      const int ent_YmTp = 12;
      const int ent_DmTp = 13; 

      const int Nsimdm1 = Simd::Nsimd()-1;

      accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{
	
	// Four forward links from this site and the weights of their rectangles
	auto Lx = Umu_v(ss)(IcosahedronPatchX);
	auto Ly = Umu_v(ss)(IcosahedronPatchY);
	auto Ld = Umu_v(ss)(IcosahedronPatchDiagonal);
	auto Lt = Ut_v(ss)();
	auto Wx = W_v(ss)(IcosahedronPatchX);
	auto Wy = W_v(ss)(IcosahedronPatchY);
	auto Wd = W_v(ss)(IcosahedronPatchDiagonal);

	///////////////////////////////////////////////////////////////////
	// Forward in the flat direction
	///////////////////////////////////////////////////////////////////
	auto SE = stencil_v.GetEntry(ent_Tp,ss);
	uint64_t s = SE->_offset;
	int rot    = SE->_permute ? 1 : 0;
	auto Lx_at_tp = coalescedReadRotate(Umu_v[s](IcosahedronPatchX),rot);
	auto Ly_at_tp = coalescedReadRotate(Umu_v[s](IcosahedronPatchY),rot);
	auto Ld_at_tp = coalescedReadRotate(Umu_v[s](IcosahedronPatchDiagonal),rot);

	SE = stencil_v.GetEntry(ent_Xp,ss);
	s  = SE->_offset;
	auto Lt_at_xp = Ut_v(s)();

	SE = stencil_v.GetEntry(ent_Yp,ss);
	s  = SE->_offset;
	auto Lt_at_yp = Ut_v(s)();

	SE = stencil_v.GetEntry(ent_Dp,ss);
	s  = SE->_offset;
	auto Lt_at_dp = Ut_v(s)();

	///////////////////////////////////////////////////////////////////
	// Backward in the flat direction
	///////////////////////////////////////////////////////////////////
	SE  = stencil_v.GetEntry(ent_Tm,ss);
	s   = SE->_offset;
	rot = SE->_permute ? Nsimdm1 : 0;
	auto Lt_at_tm = coalescedReadRotate(Ut_v[s](),rot);
	auto Lx_at_tm = coalescedReadRotate(Umu_v[s](IcosahedronPatchX),rot);
	auto Ly_at_tm = coalescedReadRotate(Umu_v[s](IcosahedronPatchY),rot);
	auto Ld_at_tm = coalescedReadRotate(Umu_v[s](IcosahedronPatchDiagonal),rot);
	auto Wx_at_tm = coalescedReadRotate(W_v[s](IcosahedronPatchX),rot);
	auto Wy_at_tm = coalescedReadRotate(W_v[s](IcosahedronPatchY),rot);
	auto Wd_at_tm = coalescedReadRotate(W_v[s](IcosahedronPatchDiagonal),rot);

	SE  = stencil_v.GetEntry(ent_TmXp,ss);
	s   = SE->_offset;
	rot = SE->_permute ? Nsimdm1 : 0;
	auto Lt_at_tmxp = coalescedReadRotate(Ut_v[s](),rot);
		
	SE  = stencil_v.GetEntry(ent_TmYp,ss);
	s   = SE->_offset;
	rot = SE->_permute ? Nsimdm1 : 0;
	auto Lt_at_tmyp = coalescedReadRotate(Ut_v[s](),rot);
	
	SE  = stencil_v.GetEntry(ent_TmDp,ss);
	s   = SE->_offset;
	rot = SE->_permute ? Nsimdm1 : 0;
	auto Lt_at_tmdp = coalescedReadRotate(Ut_v[s](),rot);

	coalescedWrite(stapleX_v[ss](),Wx*(Lt_at_xp*adj(Lx_at_tp)*adj(Lt)) + Wx_at_tm*(adj(Lt_at_tmxp)*adj(Lx_at_tm)*Lt_at_tm));
	coalescedWrite(stapleY_v[ss](),Wy*(Lt_at_yp*adj(Ly_at_tp)*adj(Lt)) + Wy_at_tm*(adj(Lt_at_tmyp)*adj(Ly_at_tm)*Lt_at_tm));
	coalescedWrite(stapleD_v[ss](),Wd*(Lt_at_dp*adj(Ld_at_tp)*adj(Lt)) + Wd_at_tm*(adj(Lt_at_tmdp)*adj(Ld_at_tm)*Lt_at_tm));

	///////////////////////////////////////////////////////////////////
	// Flat link: rectangles on the three forward sphere links
	///////////////////////////////////////////////////////////////////
	auto stapT = Wx*(Lx_at_tp*adj(Lt_at_xp)*adj(Lx));
	stapT= stapT + Wy*(Ly_at_tp*adj(Lt_at_yp)*adj(Ly));
	stapT= stapT + Wd*(Ld_at_tp*adj(Lt_at_dp)*adj(Ld));

	///////////////////////////////////////////////////////////////////
	// Flat link: rectangles on the backward sphere links, owned by the neighbour
	///////////////////////////////////////////////////////////////////
	{
	  SE = stencil_v.GetEntry(ent_Xm,ss);
	  s  = SE->_offset;
	  int pol = SE->_polarisation;
	  auto Lt_at_xm = Ut_v(s)();
	  auto Lx_at_xm = Umu_v(s)(pol);
	  auto Wx_at_xm = W_v(s)(pol);

	  SE  = stencil_v.GetEntry(ent_XmTp,ss);
	  s   = SE->_offset;
	  rot = SE->_permute ? 1 : 0;
	  auto Lx_at_xmtp = coalescedReadRotate(Umu_v[s](pol),rot);
	  stapT= stapT + Wx_at_xm*(adj(Lx_at_xmtp)*adj(Lt_at_xm)*Lx_at_xm);
	}
	{
	  SE = stencil_v.GetEntry(ent_Ym,ss);
	  s  = SE->_offset;
	  int pol = SE->_polarisation;
	  auto Lt_at_ym = Ut_v(s)();
	  auto Ly_at_ym = Umu_v(s)(pol);
	  auto Wy_at_ym = W_v(s)(pol);

	  SE  = stencil_v.GetEntry(ent_YmTp,ss);
	  s   = SE->_offset;
	  rot = SE->_permute ? 1 : 0;
	  auto Ly_at_ymtp = coalescedReadRotate(Umu_v[s](pol),rot);
	  stapT= stapT + Wy_at_ym*(adj(Ly_at_ymtp)*adj(Lt_at_ym)*Ly_at_ym);
	}
	SE = stencil_v.GetEntry(ent_Dm,ss);
	if ( !SE->_missing_link ) {
	  s  = SE->_offset;
	  int pol = SE->_polarisation;
	  auto Lt_at_dm = Ut_v(s)();
	  auto Ld_at_dm = Umu_v(s)(pol);
	  auto Wd_at_dm = W_v(s)(pol);

	  SE  = stencil_v.GetEntry(ent_DmTp,ss);
	  s   = SE->_offset;
	  rot = SE->_permute ? 1 : 0;
	  auto Ld_at_dmtp = coalescedReadRotate(Umu_v[s](pol),rot);
	  stapT = stapT + Wd_at_dm*(adj(Ld_at_dmtp)*adj(Lt_at_dm)*Ld_at_dm);
	}

        coalescedWrite(stapleT_v[ss](),stapT);
      });

      ///////////////////////////////////////////////////////////////////
      // Flat links on the poles: one rectangle per hemi-patch
      // Stencil entries 2h and 2h+1 are the sphere link into the pole and its flat-forward image
      ///////////////////////////////////////////////////////////////////
      uint64_t cart_sites = VertexGrid->CartesianOsites();
      uint64_t pole_sites = VertexGrid->oSites() - cart_sites;

      accelerator_for(sss,pole_sites,Simd::Nsimd(),{

	uint64_t ss = sss+cart_sites;

	auto stapT = Ut_v(ss)();
	stapT = Zero();

	for(int h=0;h<HemiPatches;h++){
	  auto SE = stencil_v.GetEntry(2*h,ss);
	  uint64_t s = SE->_offset;
	  int pol    = SE->_polarisation;
	  auto Li  = Umu_v(s)(pol);
	  auto Lth = Ut_v(s)();
	  auto Wi  = W_v(s)(pol);

	  SE = stencil_v.GetEntry(2*h+1,ss);
	  s  = SE->_offset;
	  int rot = SE->_permute ? 1 : 0;
	  auto Litp = coalescedReadRotate(Umu_v[s](pol),rot);

	  stapT = stapT + Wi*(adj(Litp)*adj(Lth)*Li);
	}
	coalescedWrite(stapleT_v[ss](),stapT);
      });
  }
  // Unit weights
  void TemporalStaples(GaugeLinkField &Ut,
		       GaugeField &Umu,
		       GaugeLinkField &stapleX,
		       GaugeLinkField &stapleY,
		       GaugeLinkField &stapleD,
		       GaugeLinkField &stapleT)
  {
    RectangleWeightField W(EdgeGrid);
    scalar_type one(1.0);
    W = one;
    TemporalStaples(Ut,Umu,W,stapleX,stapleY,stapleD,stapleT);
  }

  template<class MatterField>
  void CovariantLaplacian(MatterField &in,MatterField &out,DoubledGaugeField &Uds)
  {
    autoView(out_v,out,AcceleratorWriteDiscard);
    autoView(in_v,in,AcceleratorRead);
    autoView(U_v,Uds,AcceleratorRead);
    autoView(stencil_v,NNvv,AcceleratorRead);


    const int ent_Xp = 0;
    const int ent_Yp = 1;
    const int ent_Dp = 2;
    const int ent_Xm = 3;
    const int ent_Ym = 4;
    const int ent_Dm = 5;
    const int ent_Tp = 6;
    const int ent_Tm = 7;

    
    accelerator_for(ss,VertexGrid->oSites(),Simd::Nsimd(),{
	  
      auto SE = stencil_v.GetEntry(ent_Xp,ss);
      uint64_t xp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Yp,ss);
      uint64_t yp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Dp,ss);
      uint64_t dp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Xm,ss);
      uint64_t xm_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Ym,ss);
      uint64_t ym_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Dm,ss);
      uint64_t dm_idx = SE->_offset;
      int missingLink = SE->_missing_link;
      
      auto i    = in_v(ss)();
      auto inxp = in_v(xp_idx)();
      auto inyp = in_v(yp_idx)();
      auto indp = in_v(dp_idx)();
      auto inxm = in_v(xm_idx)();
      auto inym = in_v(ym_idx)();
      auto indm = in_v(dm_idx)();

      inxp = U_v(ss)(0)*inxp;
      inyp = U_v(ss)(1)*inyp;
      indp = U_v(ss)(2)*indp;
      inxm = U_v(ss)(3)*inxm;
      inym = U_v(ss)(4)*inym;

      const int Nsimdm1 = Simd::Nsimd()-1;

      SE = stencil_v.GetEntry(ent_Tp,ss);
      uint64_t tp_idx = SE->_offset;
      auto permuteTp  = SE->_permute;

      SE = stencil_v.GetEntry(ent_Tm,ss);
      uint64_t tm_idx = SE->_offset;
      auto permuteTm  = SE->_permute;
      
      auto intm = coalescedReadRotate(in_v[tm_idx](),permuteTm ? Nsimdm1 : 0);
      auto intp = coalescedReadRotate(in_v[tp_idx](),permuteTp ? 1 : 0);
      intp = U_v(ss)(6)*intp;
      intm = U_v(ss)(7)*intm;
      
      auto o  = i;

      if ( missingLink ) {
	o = (1.0/5.0)*(inxp+inyp+indp+inxm+inym)-i;
      } else {
	indm = U_v(ss)(5)*indm;
	o = (1.0/6.0)*(inxp+inyp+indp+inxm+inym+indm)-i;
      }
      o = o + (1.0/2.0)*(intp+intm)-i; // Coefficients need to be supplied; relative time/space weight
      
      coalescedWrite(out_v[ss](),o);
      });
  }
  
  void DoubleStore(GaugeField &U,GaugeLinkField &Ut,DoubledGaugeField &Uds)
  {
    GRID_ASSERT(U.Grid()==EdgeGrid);
    GRID_ASSERT(Uds.Grid()==VertexGrid);
    autoView(Uds_v,Uds,AcceleratorWriteDiscard);
    autoView(U_v,U,AcceleratorRead);
    autoView(Ut_v,Ut,AcceleratorRead);
    autoView(stencil_v,NNvv,AcceleratorRead);

    // Vertex result, edge valued input

    const int ent_Xm = 3;
    const int ent_Ym = 4;
    const int ent_Dm = 5;
    
    const int ent_Tp = 6;
    const int ent_Tm = 7;
    
    accelerator_for(ss,VertexGrid->CartesianOsites(),Simd::Nsimd(),{
	
      // Three local links
      {
	auto Lx = U_v(ss)(IcosahedronPatchX);
	auto Ly = U_v(ss)(IcosahedronPatchY);
	auto Ld = U_v(ss)(IcosahedronPatchDiagonal);
	coalescedWrite(Uds_v[ss](IcosahedronPatchX),Lx);
	coalescedWrite(Uds_v[ss](IcosahedronPatchY),Ly);
	coalescedWrite(Uds_v[ss](IcosahedronPatchDiagonal),Ld);
      }	
      // Three backwards links
      {
	auto SE = stencil_v.GetEntry(ent_Xm,ss);
	auto pol = SE->_polarisation;
	auto s   = SE->_offset;
	int pol1 = IcosahedronPatchX;
	//
	// Xm link is given diagonal unless HemiPatch changes in Northern hemisphere
	// But here for double storing we need the reverse link so
	// return either the Xplus or Diag plus direction
	//
	if ( pol != IcosahedronPatchDiagonal ) {
	  pol1 = IcosahedronPatchDiagonal;
	}
	auto Lx_at_xm = U_v(s)(pol1);
	Lx_at_xm = adj(Lx_at_xm);
	coalescedWrite(Uds_v[ss](3),Lx_at_xm );
      }
      {
	auto SE   = stencil_v.GetEntry(ent_Ym,ss);
	auto pol  = SE->_polarisation;
	auto s    = SE->_offset;
	//
	// Ym link is given diagonal unless HemiPatch changes in the Southern hemisphere
	// But here for double storing we need the reverse link so
	// return either the Yplus or Diag plus direction
	// 
	int pol1 = IcosahedronPatchY;
	if ( pol != IcosahedronPatchDiagonal ) {
	  pol1 = IcosahedronPatchDiagonal;
	}
	auto Ly_at_ym = U_v(s)(pol1);
	Ly_at_ym = adj(Ly_at_ym);
	coalescedWrite(Uds_v[ss](4),Ly_at_ym );
      }
      int missingLink;
      auto Link =  adj(U_v(ss)(0));
      Link=Zero();
      {      
	auto SE = stencil_v.GetEntry(ent_Dm,ss);
	auto s  = SE->_offset;
	// Dm link given the correct value for this use case
	auto pol= SE->_polarisation;
	missingLink = SE->_missing_link;
	if ( ! missingLink ) {
	  auto Ld_at_dm  =  U_v(s)(pol);
	  Ld_at_dm = adj(Ld_at_dm);
	  coalescedWrite(Uds_v[ss](5),Ld_at_dm );
	} else {
	  coalescedWrite(Uds_v[ss](5),Link);
	}
      }
      { 
	auto Lt = Ut_v(ss)();
	coalescedWrite(Uds_v[ss](6),Lt);
      }
      { 
	const int Nsimdm1 = Simd::Nsimd()-1;
	auto SE = stencil_v.GetEntry(ent_Tm,ss);
	auto s  = SE->_offset;
	auto p  = SE->_permute;
	auto Lt_at_tm = coalescedReadRotate(Ut_v[s](),p ? Nsimdm1 : 0);
	Lt_at_tm  = adj(Lt_at_tm);
	coalescedWrite(Uds_v[ss](7),Lt_at_tm);
      }
    });
    auto pole_sites = VertexGrid->oSites() - VertexGrid->CartesianOsites();
    auto pole_offset= VertexGrid->CartesianOsites();
    
    accelerator_for(ss,pole_sites,Simd::Nsimd(),{
	for(int p=0;p<HemiPatches;p++){ // Neighbours of each pole
	auto SE = stencil_v.GetEntry(p,pole_offset+ss);
	auto s  = SE->_offset;
	auto pol= SE->_polarisation;
	auto Link =  adj(U_v(s)(pol));
	coalescedWrite(Uds_v[pole_offset+ss](p),Link);
	}
	auto Link =  adj(U_v(0)(0));
	Link=Zero();
	coalescedWrite(Uds_v[pole_offset+ss](5),Link);
	{
	  auto Lt = Ut_v(pole_offset+ss)();
	  coalescedWrite(Uds_v[pole_offset+ss](6),Lt);
	}
	{
	  const int Nsimdm1 = Simd::Nsimd()-1;
	  auto SE = stencil_v.GetEntry(ent_Tm,pole_offset+ss);
	  auto s  = SE->_offset;
	  auto p  = SE->_permute;
	  auto Link = coalescedReadRotate(Ut_v[s](),p ? Nsimdm1 : 0);
	  Link = adj(Link);
	  coalescedWrite(Uds_v[pole_offset+ss](7),Link);
	}
    });
  }
  void  GaugeTransform(GaugeLinkField &gt, GaugeField &Umu, GaugeLinkField &Ut)
  {
    autoView(Umu_v,Umu,AcceleratorWrite); // updated in place
    autoView(Ut_v,Ut,AcceleratorWrite);
    autoView(g_v,gt,AcceleratorRead);
    autoView(stencil_v ,NNev,AcceleratorRead);
    autoView(stencil_vv,NNvv,AcceleratorRead);
    
    const int ent_Xp = 0;
    const int ent_Yp = 1;
    const int ent_Dp = 2;

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      auto SE = stencil_v.GetEntry(ent_Xp,ss);
      uint64_t xp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Yp,ss);
      uint64_t yp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Dp,ss);
      uint64_t dp_idx = SE->_offset;

      auto g  = g_v(ss)();
      auto gx = g_v(xp_idx)();
      auto gy = g_v(yp_idx)();
      auto gd = g_v(dp_idx)();

      // Three forward links from this site
      auto lx = Umu_v(ss)(IcosahedronPatchX);
      auto ly = Umu_v(ss)(IcosahedronPatchY);
      auto ld = Umu_v(ss)(IcosahedronPatchDiagonal);

      lx = g*lx*adj(gx);
      ly = g*ly*adj(gy);
      ld = g*ld*adj(gd);

      coalescedWrite(Umu_v[ss](IcosahedronPatchX),lx);
      coalescedWrite(Umu_v[ss](IcosahedronPatchY),ly);
      coalescedWrite(Umu_v[ss](IcosahedronPatchDiagonal),ld);
      });

    const int ent_Tp = 6;
    accelerator_for(ss,VertexGrid->oSites(),Simd::Nsimd(),{
      auto lt = Ut_v(ss)();
      auto g  = g_v(ss)();
      auto SE = stencil_vv.GetEntry(ent_Tp,ss);
      uint64_t tp_idx = SE->_offset;
      auto permute    = SE->_permute;
      auto gtp = coalescedReadRotate(g_v[tp_idx](),permute ? 1 : 0);
      lt = g*lt*adj(gtp);
      coalescedWrite(Ut_v[ss](),lt);
    });    
  }
  void  TemporalPlaquette(GaugeLinkField &Ut, GaugeField &Uj,ComplexField &plaq1,ComplexField &plaq2,ComplexField &plaq3)
  {
    autoView(Uj_v,Uj,AcceleratorRead);
    autoView(Ut_v,Ut,AcceleratorRead);
    autoView(plaq1_v,plaq1,AcceleratorWriteDiscard);
    autoView(plaq2_v,plaq2,AcceleratorWriteDiscard);
    autoView(plaq3_v,plaq3,AcceleratorWriteDiscard);
    autoView(stencil_v,TimePlaqStencil,AcceleratorRead);

    
    const int ent_Tp = 0;
    const int ent_Xp = 1;
    const int ent_Yp = 2;
    const int ent_Dp = 3;

    accelerator_for(ss,EdgeGrid->oSites(),Simd::Nsimd(),{

      // Three forward links from this site
      auto Lx = Uj_v(ss)(IcosahedronPatchX);
      auto Ly = Uj_v(ss)(IcosahedronPatchY);
      auto Ld = Uj_v(ss)(IcosahedronPatchDiagonal);
      auto Lt = Ut_v(ss)();

      // Three forward links from this site at Tp
      auto SE = stencil_v.GetEntry(ent_Tp,ss);
      uint64_t tp_idx = SE->_offset;
      uint64_t permute= SE->_permute;

      int rot = permute ? 1 : 0;
      auto Ltp_x = coalescedReadRotate(Uj_v[tp_idx](IcosahedronPatchX),rot);
      auto Ltp_y = coalescedReadRotate(Uj_v[tp_idx](IcosahedronPatchY),rot);
      auto Ltp_d = coalescedReadRotate(Uj_v[tp_idx](IcosahedronPatchDiagonal),rot);
      
      SE = stencil_v.GetEntry(ent_Xp,ss);
      uint64_t xp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Yp,ss);
      uint64_t yp_idx = SE->_offset;

      SE = stencil_v.GetEntry(ent_Dp,ss);
      uint64_t dp_idx = SE->_offset;

      auto Lxp_t = Ut_v(xp_idx)();
      auto Lyp_t = Ut_v(yp_idx)();
      auto Ldp_t = Ut_v(dp_idx)();
      
      coalescedWrite(plaq1_v[ss](),trace(Lx*Lxp_t*adj(Ltp_x)*adj(Lt)));
      coalescedWrite(plaq2_v[ss](),trace(Ly*Lyp_t*adj(Ltp_y)*adj(Lt)));
      coalescedWrite(plaq3_v[ss](),trace(Ld*Ldp_t*adj(Ltp_d)*adj(Lt)));

      });
  }
};

NAMESPACE_END(Grid);
