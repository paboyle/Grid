/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./Grid/qcd/action/gauge/NonCompactU1S2xRGaugeAction.h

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

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Non-compact U(1) gauge action on S2 x R
//
//   S = (beta/2) sum_loops w_loop Theta_loop^2 ,  Theta_loop = sum_{links in loop} eta theta
//
// over the in-sphere triangles and the sphere-flat rectangles. The field holds A = i theta.
// The weights are supplied by the caller as fields on the edge grid, as for the Wilson
// action, and must be real and non-negative; beta is an overall multiplier.
//
// The weight fields and the support object are borrowed and must outlive the action.
////////////////////////////////////////////////////////////////////////////////////////
template <class Gimpl>
class NonCompactU1S2xRGaugeAction : public Action<typename Gimpl::Field> {
public:
  typedef typename Gimpl::Field                Field;
  typedef typename Gimpl::SphereGaugeField     SphereGaugeField;
  typedef typename Gimpl::LinkField            LinkField;
  typedef typename Gimpl::ComplexField         ComplexField;
  typedef typename Gimpl::TriangleWeightField  TriangleWeightField;
  typedef typename Gimpl::RectangleWeightField RectangleWeightField;

  static const int Norientation = 5; // tri0, tri1, rectX, rectY, rectD

private:
  RealD beta;
  TriangleWeightField  *TriangleWeight;
  RectangleWeightField *RectangleWeight;
  IcosahedralSupport<Gimpl> *Support;

  // A negative weight is an unstable direction of the action
  template<class WeightField>
  void AssertRealNonNegative(const WeightField &W)
  {
    typedef typename WeightField::vector_object vobj;
    typedef typename vobj::scalar_object        sobj;
    const int Ncomp = sizeof(sobj)/sizeof(typename vobj::scalar_type);
    autoView(W_v,W,CpuRead);
    int64_t bad = 0;
    for(int64_t ss=0;ss<W.Grid()->oSites();ss++){
      for(int lane=0;lane<vobj::Nsimd();lane++){
	sobj s = extractLane(lane,W_v[ss]);
	for(int k=0;k<Ncomp;k++){
	  auto w = s(k)()();
	  if ( (imag(w)!=0.0) || !(real(w)>=0.0) ) {
	    bad++;
	  }
	}
      }
    }
    GRID_ASSERT(bad==0);
  }
  // The five loop angle fields
  void LoopAngles(const Field &A, std::vector<ComplexField> &ang)
  {
    GridBase *EdgeGrid   = Support->EdgeGrid;
    GridBase *VertexGrid = Support->VertexGrid;
    SphereGaugeField Asphere(EdgeGrid);
    LinkField        Aflat(VertexGrid);
    Gimpl::Split(A,Asphere,Aflat);
    ang.resize(Norientation,EdgeGrid);
    Support->ForwardTriangleAngles(Asphere,ang[0],ang[1]);
    Support->TemporalPlaquetteAngles(Aflat,Asphere,ang[2],ang[3],ang[4]);
  }
  ComplexField Weight(int orientation)
  {
    if ( orientation < 2 ) {
      return PeekIndex<LorentzIndex>(*TriangleWeight,orientation);
    }
    return PeekIndex<LorentzIndex>(*RectangleWeight,orientation-2);
  }

public:
  NonCompactU1S2xRGaugeAction(RealD beta_,
			      TriangleWeightField  *TriangleWeight_,
			      RectangleWeightField *RectangleWeight_,
			      IcosahedralSupport<Gimpl> *Support_)
    : beta(beta_),
      TriangleWeight(TriangleWeight_),
      RectangleWeight(RectangleWeight_),
      Support(Support_)
  {
    GRID_ASSERT(Gimpl::Nrep==1);
    GRID_ASSERT(Gimpl::UnusedLink()==0.0); // the field must be the algebra element
    GRID_ASSERT(TriangleWeight->Grid() ==Support->EdgeGrid);
    GRID_ASSERT(RectangleWeight->Grid()==Support->EdgeGrid);
    AssertRealNonNegative(*TriangleWeight);
    AssertRealNonNegative(*RectangleWeight);
  }

  virtual std::string action_name()
  {
    return "NonCompactU1S2xRGaugeAction";
  }
  virtual std::string LogParameters()
  {
    std::stringstream sstream;
    sstream << GridLogMessage << "[NonCompactU1S2xRGaugeAction] Beta: " << beta << std::endl;
    return sstream.str();
  }
  // No pseudofermions
  virtual void refresh(const Field &A, GridSerialRNG &sRNG, GridParallelRNG &pRNG)
  {
  }

  // Per orientation: the mean of Theta^2 over loops, and the action (beta/2) sum w Theta^2
  void OrientationMoments(const Field &A, std::vector<RealD> &theta2, std::vector<RealD> &action)
  {
    std::vector<ComplexField> ang;
    LoopAngles(A,ang);
    RealD loops = (RealD)Support->EdgeGrid->gSites(); // one loop of each orientation per edge site
    theta2.resize(Norientation);
    action.resize(Norientation);
    for(int o=0;o<Norientation;o++){
      ComplexField sq = ang[o]*ang[o];
      ComplexField w  = Weight(o);
      theta2[o] = real(TensorRemove(sum(sq)))/loops;
      action[o] = 0.5*beta*real(TensorRemove(sum(w*sq)));
    }
  }
  void LoopAction(const Field &A, RealD &Striangle, RealD &Srectangle)
  {
    std::vector<RealD> theta2;
    std::vector<RealD> action;
    OrientationMoments(A,theta2,action);
    Striangle  = action[0]+action[1];
    Srectangle = action[2]+action[3]+action[4];
  }
  virtual RealD S(const Field &A)
  {
    RealD Striangle;
    RealD Srectangle;
    LoopAction(A,Striangle,Srectangle);
    return Striangle+Srectangle;
  }

  // Slot = (beta/2) sum_loops w (i Theta_loop), each loop oriented with the link positive.
  // Its anti-Hermitian part is (i/2) dS/dtheta, the convention the integrator requires.
  virtual void deriv(const Field &A, Field &dSdA)
  {
    GridBase *EdgeGrid   = Support->EdgeGrid;
    GridBase *VertexGrid = Support->VertexGrid;

    SphereGaugeField Asphere(EdgeGrid);
    LinkField        Aflat(VertexGrid);
    Gimpl::Split(A,Asphere,Aflat);

    LinkField triX(EdgeGrid);
    LinkField triY(EdgeGrid);
    LinkField triD(EdgeGrid);
    Support->SphereLoopSums(Asphere,*TriangleWeight,triX,triY,triD);

    LinkField rectX(EdgeGrid);
    LinkField rectY(EdgeGrid);
    LinkField rectD(EdgeGrid);
    LinkField rectT(VertexGrid);
    Support->TemporalLoopSums(Aflat,Asphere,*RectangleWeight,rectX,rectY,rectD,rectT);

    RealD factor = 0.5*beta;

    SphereGaugeField dSsphere(EdgeGrid);
    LinkField dSlink(EdgeGrid);

    dSlink = (triX+rectX)*factor;
    PokeIndex<LorentzIndex>(dSsphere,dSlink,IcosahedronPatchX);
    dSlink = (triY+rectY)*factor;
    PokeIndex<LorentzIndex>(dSsphere,dSlink,IcosahedronPatchY);
    dSlink = (triD+rectD)*factor;
    PokeIndex<LorentzIndex>(dSsphere,dSlink,IcosahedronPatchDiagonal);

    LinkField dSflat(VertexGrid);
    dSflat = rectT*factor;

    Gimpl::Merge(dSdA,dSsphere,dSflat,0.0);
  }

  ////////////////////////////////////////////////////////////////////////
  // Monitors of the flat directions of the action, which drift freely under the HMC
  ////////////////////////////////////////////////////////////////////////
  // Largest over sites of the root sum of squares of the angles on the site
  RealD MaxAngle(const Field &A)
  {
    return std::sqrt(maxLocalNorm2(A));
  }
  // Mean over sphere sites of the sum over the flat direction of the flat angle
  RealD PolyakovAngle(const Field &A)
  {
    GridBase *VertexGrid = Support->VertexGrid;
    LinkField Aflat = PeekIndex<LorentzIndex>(A,Gimpl::Nsphere);
    ComplexField ang = timesMinusI(trace(Aflat));
    const int tdim = 2;
    RealD sphere_sites = (RealD)VertexGrid->gSites()/VertexGrid->GlobalDimensions()[tdim];
    return real(TensorRemove(sum(ang)))/sphere_sites;
  }
};

NAMESPACE_END(Grid);
