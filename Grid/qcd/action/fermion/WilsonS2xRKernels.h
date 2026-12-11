/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/action/fermion/WilsonS2xRKernels.h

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

#include <Grid/qcd/utils/IcosahedralSupport.h>
#include <Grid/qcd/utils/IcosahedralFiveD.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Site kernels of the Wilson operator on S2 x R, shared by the operator on the vertex grid
// (Ls = 1) and by operators with a fifth dimension.
//
// The stencil, links and leg coefficients live on the vertex grid without the fifth dimension
// and are read at the coefficient site; the fermion has Ls copies per coefficient site with s
// innermost:
//
//   fermion site = Ls * coefficient site + s ,   neighbour = Ls * neighbour coefficient site + s
//
// There is no hop in s here. Conventions of the hop are documented in WilsonS2xRFermion.h.
////////////////////////////////////////////////////////////////////////////////////////
template<class Gimpl>
class WilsonS2xRKernels {
public:
  typedef typename Gimpl::Simd              Simd;
  typedef typename Gimpl::Field             GaugeField;
  typedef typename Gimpl::ComplexField      ComplexField;
  typedef typename Gimpl::DoubledGaugeField DoubledGaugeField;
  typedef Lattice<iVector<iScalar<iScalar<Simd> >,Gimpl::Nleg> > LegField;
  typedef iScalar<iVector<iVector<Simd,Gimpl::Nrep>,Ns> > SiteSpinor;
  typedef Lattice<SiteSpinor> FermionField;

  static const int Nsphereleg = 2*Gimpl::Nsphere;
  static const int LegTp      = Nsphereleg;
  static const int LegTm      = Nsphereleg+1;

  // Ls of a fermion field relative to the coefficient grid
  static int FifthDimension(GridBase *grid4,GridBase *fermion_grid)
  {
    if ( fermion_grid == grid4 ) {
      return 1;
    }
    return IcosahedralFiveDimLs(grid4,fermion_grid);
  }

  // out = hop in, plus Diagonal in (conj(Diagonal) in for the adjoint) when diag is set.
  // Kf, Tf, Sf are the leg coefficients: forward for dag = 0, those of the reverse leg for dag = 1.
  static void Dhop(IcosahedralStencil &stencil,
		   const DoubledGaugeField &Uds,
		   const LegField &Kf,const LegField &Tf,const LegField &Sf,
		   const ComplexField &Diagonal,int diag,
		   int Ls,
		   const FermionField &in,FermionField &out,int dag)
  {
    GridBase *grid4 = Uds.Grid();
    GRID_ASSERT(in.Grid()->oSites()==Ls*grid4->oSites());
    GRID_ASSERT(out.Grid()==in.Grid());

    autoView(in_v ,in ,AcceleratorRead);
    autoView(out_v,out,AcceleratorWriteDiscard);
    autoView(U_v  ,Uds,AcceleratorRead);
    autoView(K_v  ,Kf ,AcceleratorRead);
    autoView(T_v  ,Tf ,AcceleratorRead);
    autoView(S_v  ,Sf ,AcceleratorRead);
    autoView(st_v ,stencil,AcceleratorRead);
    autoView(D_v  ,Diagonal,AcceleratorRead);

    const int Nsimdm1 = Simd::Nsimd()-1;
    const int nsphere = Nsphereleg;
    const int legTp   = LegTp;
    const int legTm   = LegTm;

    accelerator_for(sF,in.Grid()->oSites(),Simd::Nsimd(),{

      int ss = sF/Ls; // coefficient site
      int s5 = sF%Ls;

      auto res = in_v(sF)();
      res = Zero();
      auto t1 = res;
      auto t2 = res;

      // Sphere legs
      for(int leg=0;leg<nsphere;leg++){
	auto SE  = st_v.GetEntry(leg,ss);
	auto chi = U_v(ss)(leg)*in_v(Ls*SE->_offset+s5)();

	auto k   = K_v(ss)(leg);
	auto e   = T_v(ss)(leg);
	auto s   = S_v(ss)(leg);
	auto ere = (e+conjugate(e))*0.5;
	auto eim = timesMinusI(e-conjugate(e))*0.5;
	auto sre = (s+conjugate(s))*0.5;
	auto sim = timesMinusI(s-conjugate(s))*0.5;

	if ( dag ) {
	  // adjoint of the reverse hop: Omega^dag ( 1 - e.gamma ), with the reverse leg's coefficients
	  multGammaX(t1,chi);
	  multGammaY(t2,chi);
	  auto w = chi - ere*t1 - eim*t2;
	  multGammaY(t1,w);
	  multGammaX(t2,t1);
	  res = res + k*(sre*w + sim*t2);
	} else {
	  // ( 1 - e.gamma ) Omega
	  multGammaY(t1,chi);
	  multGammaX(t2,t1);
	  auto w = sre*chi - sim*t2;
	  multGammaX(t1,w);
	  multGammaY(t2,w);
	  res = res + k*(w - ere*t1 - eim*t2);
	}
      }
      // Flat legs: ( 1 - gamma_Z ) forward and ( 1 + gamma_Z ) backward; exchanged in the adjoint
      {
	auto SE  = st_v.GetEntry(legTp,ss);
	auto chi = U_v(ss)(legTp)*coalescedReadRotate(in_v[Ls*SE->_offset+s5](),SE->_permute ? 1 : 0);
	auto k   = K_v(ss)(legTp);
	multGammaZ(t1,chi);
	if ( dag ) {
	  res = res + k*(chi + t1);
	} else {
	  res = res + k*(chi - t1);
	}
      }
      {
	auto SE  = st_v.GetEntry(legTm,ss);
	auto chi = U_v(ss)(legTm)*coalescedReadRotate(in_v[Ls*SE->_offset+s5](),SE->_permute ? Nsimdm1 : 0);
	auto k   = K_v(ss)(legTm);
	multGammaZ(t1,chi);
	if ( dag ) {
	  res = res + k*(chi - t1);
	} else {
	  res = res + k*(chi + t1);
	}
      }
      res = res*(-0.5);
      if ( diag ) {
	auto d = D_v(ss)();
	if ( dag ) {
	  res = res + conjugate(d)*in_v(sF)();
	} else {
	  res = res + d*in_v(sF)();
	}
      }
      coalescedWrite(out_v[sF](),res);
    });
  }

  // Sum over s of the link derivative; dMdU is on the gauge (4D) grid
  static void DhopDeriv(IcosahedralStencil &stencil,
			const DoubledGaugeField &Uds,
			const LegField &Kf,const LegField &Tf,const LegField &Sf,
			const LegField &KappaReverse,const LegField &TangentReverse,const LegField &SpinPhaseReverse,
			int Ls,
			const FermionField &X,const FermionField &Y,GaugeField &dMdU)
  {
    GridBase *grid4 = Uds.Grid();
    GRID_ASSERT(X.Grid()->oSites()==Ls*grid4->oSites());
    GRID_ASSERT(Y.Grid()==X.Grid());
    GRID_ASSERT(dMdU.Grid()==grid4);
    autoView(X_v ,X  ,AcceleratorRead);
    autoView(Y_v ,Y  ,AcceleratorRead);
    autoView(F_v ,dMdU,AcceleratorWriteDiscard);
    autoView(U_v ,Uds,AcceleratorRead);
    autoView(K_v ,Kf,AcceleratorRead);
    autoView(T_v ,Tf,AcceleratorRead);
    autoView(S_v ,Sf,AcceleratorRead);
    autoView(Kr_v,KappaReverse       ,AcceleratorRead);
    autoView(Tr_v,TangentReverse     ,AcceleratorRead);
    autoView(Sr_v,SpinPhaseReverse   ,AcceleratorRead);
    autoView(st_v,stencil,AcceleratorRead);

    const int nforward = Gimpl::Nsphere;   // forward sphere legs 0..2 are link slots 0..2
    const int legTp    = LegTp;
    const int slotT    = Gimpl::Nsphere;   // the flat link slot
    const int nrep     = Gimpl::Nrep;
    uint64_t cart_sites = grid4->CartesianOsites();

    accelerator_for(ss,grid4->oSites(),Simd::Nsimd(),{

      auto x  = X_v(Ls*ss)();
      auto y  = x;
      auto t1 = x;
      auto t2 = x;
      auto link = U_v(ss)(0);

      // Sphere links: owned by the hypercuboid sites only
      for(int leg=0;leg<nforward;leg++){
	link = Zero();
	if ( ss < cart_sites ) {
	  auto SE = st_v.GetEntry(leg,ss);
	  for(int s5=0;s5<Ls;s5++){
	    x = X_v(Ls*ss+s5)();
	    y = Y_v(Ls*ss+s5)();
	    auto chiX = U_v(ss)(leg)*X_v(Ls*SE->_offset+s5)();
	    auto chiY = U_v(ss)(leg)*Y_v(Ls*SE->_offset+s5)();

	    // A U X(y), forward coefficients: (kappa/2) ( 1 - e.gamma ) Omega
	    auto k   = K_v(ss)(leg);
	    auto e   = T_v(ss)(leg);
	    auto s   = S_v(ss)(leg);
	    auto ere = (e+conjugate(e))*0.5;
	    auto eim = timesMinusI(e-conjugate(e))*0.5;
	    auto sre = (s+conjugate(s))*0.5;
	    auto sim = timesMinusI(s-conjugate(s))*0.5;
	    multGammaY(t1,chiX);
	    multGammaX(t2,t1);
	    auto w = sre*chiX - sim*t2;
	    multGammaX(t1,w);
	    multGammaY(t2,w);
	    auto hopX = k*(w - ere*t1 - eim*t2)*0.5;

	    // A'^dag U Y(y), reverse coefficients: (kappa/2) Omega^dag ( 1 - e.gamma )
	    k   = Kr_v(ss)(leg);
	    e   = Tr_v(ss)(leg);
	    s   = Sr_v(ss)(leg);
	    ere = (e+conjugate(e))*0.5;
	    eim = timesMinusI(e-conjugate(e))*0.5;
	    sre = (s+conjugate(s))*0.5;
	    sim = timesMinusI(s-conjugate(s))*0.5;
	    multGammaX(t1,chiY);
	    multGammaY(t2,chiY);
	    auto v = chiY - ere*t1 - eim*t2;
	    multGammaY(t1,v);
	    multGammaX(t2,t1);
	    auto hopY = k*(sre*v + sim*t2)*0.5;

	    for(int sp=0;sp<Ns;sp++){
	      for(int c1=0;c1<nrep;c1++){
		for(int c2=0;c2<nrep;c2++){
		  link()(c1,c2) = link()(c1,c2) + hopX(sp)(c1)*conjugate(y(sp)(c2)) - conjugate(hopY(sp)(c2))*x(sp)(c1);
		}
	      }
	    }
	  }
	}
	coalescedWrite(F_v[ss](leg),link);
      }
      // Flat link: (kappa'/2)( 1 - gamma_Z ) forward; its adjoint partner (kappa'/2)( 1 + gamma_Z ) with the neighbour's kappa'
      {
	link = Zero();
	auto SE = st_v.GetEntry(legTp,ss);
	int rot = SE->_permute ? 1 : 0;
	for(int s5=0;s5<Ls;s5++){
	  x = X_v(Ls*ss+s5)();
	  y = Y_v(Ls*ss+s5)();
	  auto chiX = U_v(ss)(legTp)*coalescedReadRotate(X_v[Ls*SE->_offset+s5](),rot);
	  auto chiY = U_v(ss)(legTp)*coalescedReadRotate(Y_v[Ls*SE->_offset+s5](),rot);
	  multGammaZ(t1,chiX);
	  auto hopX = K_v(ss)(legTp)*(chiX - t1)*0.5;
	  multGammaZ(t1,chiY);
	  auto hopY = Kr_v(ss)(legTp)*(chiY + t1)*0.5;
	  for(int sp=0;sp<Ns;sp++){
	    for(int c1=0;c1<nrep;c1++){
	      for(int c2=0;c2<nrep;c2++){
		link()(c1,c2) = link()(c1,c2) + hopX(sp)(c1)*conjugate(y(sp)(c2)) - conjugate(hopY(sp)(c2))*x(sp)(c1);
	      }
	    }
	  }
	}
	coalescedWrite(F_v[ss](slotT),link);
      }
    });
  }
};

NAMESPACE_END(Grid);
