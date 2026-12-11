/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/action/gauge/WilsonS2xRGaugeAction.h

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
// Wilson gauge action on S2 x R
//
//   S = beta sum_loops w_loop ( 1 - Re tr U_loop / Nrep )
//
// The loops are the in-sphere triangles and the sphere-flat rectangles. The weights are
// supplied by the caller as fields on the edge grid and carry all of the geometry and the
// coupling; beta is an overall multiplier.
//
//   TriangleWeight(z)(k)    : forward triangle k=0,1 of edge site z
//   RectangleWeight(z)(pol) : rectangle on forward link pol=X,Y,D of edge site z
//
// The weight fields and the support object are borrowed and must outlive the action.
////////////////////////////////////////////////////////////////////////////////////////
template <class Gimpl>
class WilsonS2xRGaugeAction : public Action<typename Gimpl::Field> {
public:
  typedef typename Gimpl::Field                Field;
  typedef typename Gimpl::SphereGaugeField     SphereGaugeField;
  typedef typename Gimpl::LinkField            LinkField;
  typedef typename Gimpl::ComplexField         ComplexField;
  typedef typename Gimpl::TriangleWeightField  TriangleWeightField;
  typedef typename Gimpl::RectangleWeightField RectangleWeightField;

private:
  RealD beta;
  TriangleWeightField  *TriangleWeight;
  RectangleWeightField *RectangleWeight;
  IcosahedralSupport<Gimpl> *Support;

public:
  WilsonS2xRGaugeAction(RealD beta_,
			TriangleWeightField  *TriangleWeight_,
			RectangleWeightField *RectangleWeight_,
			IcosahedralSupport<Gimpl> *Support_)
    : beta(beta_),
      TriangleWeight(TriangleWeight_),
      RectangleWeight(RectangleWeight_),
      Support(Support_)
  {
    GRID_ASSERT(TriangleWeight->Grid() ==Support->EdgeGrid);
    GRID_ASSERT(RectangleWeight->Grid()==Support->EdgeGrid);
  }

  virtual std::string action_name()
  {
    return "WilsonS2xRGaugeAction";
  }
  virtual std::string LogParameters()
  {
    std::stringstream sstream;
    sstream << GridLogMessage << "[WilsonS2xRGaugeAction] Beta: " << beta << std::endl;
    return sstream.str();
  }
  // No pseudofermions
  virtual void refresh(const Field &U, GridSerialRNG &sRNG, GridParallelRNG &pRNG)
  {
  }

  ////////////////////////////////////////////////////////////////////////
  // Weighted sums of Re tr U_loop, and of the weights, for each loop class
  ////////////////////////////////////////////////////////////////////////
  void TriangleSums(SphereGaugeField &Usphere, RealD &sumW, RealD &sumWtr)
  {
    GridBase *EdgeGrid = Support->EdgeGrid;

    ComplexField plaq0(EdgeGrid);
    ComplexField plaq1(EdgeGrid);
    Support->ForwardTriangles(Usphere,plaq0,plaq1);

    ComplexField w0 = PeekIndex<LorentzIndex>(*TriangleWeight,0);
    ComplexField w1 = PeekIndex<LorentzIndex>(*TriangleWeight,1);

    ComplexD sw  = TensorRemove(sum(w0)) + TensorRemove(sum(w1));
    ComplexD swt = TensorRemove(sum(w0*plaq0)) + TensorRemove(sum(w1*plaq1));
    sumW   = real(sw);
    sumWtr = real(swt);
  }
  void RectangleSums(SphereGaugeField &Usphere, LinkField &Uflat, RealD &sumW, RealD &sumWtr)
  {
    GridBase *EdgeGrid = Support->EdgeGrid;

    ComplexField plaqX(EdgeGrid);
    ComplexField plaqY(EdgeGrid);
    ComplexField plaqD(EdgeGrid);
    Support->TemporalPlaquette(Uflat,Usphere,plaqX,plaqY,plaqD);

    ComplexField wX = PeekIndex<LorentzIndex>(*RectangleWeight,IcosahedronPatchX);
    ComplexField wY = PeekIndex<LorentzIndex>(*RectangleWeight,IcosahedronPatchY);
    ComplexField wD = PeekIndex<LorentzIndex>(*RectangleWeight,IcosahedronPatchDiagonal);

    ComplexD sw  = TensorRemove(sum(wX)) + TensorRemove(sum(wY)) + TensorRemove(sum(wD));
    ComplexD swt = TensorRemove(sum(wX*plaqX)) + TensorRemove(sum(wY*plaqY)) + TensorRemove(sum(wD*plaqD));
    sumW   = real(sw);
    sumWtr = real(swt);
  }
  void TriangleSums(const Field &U, RealD &sumW, RealD &sumWtr)
  {
    SphereGaugeField Usphere(Support->EdgeGrid);
    LinkField        Uflat(Support->VertexGrid);
    Gimpl::Split(U,Usphere,Uflat);
    TriangleSums(Usphere,sumW,sumWtr);
  }
  void RectangleSums(const Field &U, RealD &sumW, RealD &sumWtr)
  {
    SphereGaugeField Usphere(Support->EdgeGrid);
    LinkField        Uflat(Support->VertexGrid);
    Gimpl::Split(U,Usphere,Uflat);
    RectangleSums(Usphere,Uflat,sumW,sumWtr);
  }
  // Weighted averages of Re tr U_loop / Nrep : one on a unit gauge field, zero if the loop class has no weight
  RealD TriangleAverage(const Field &U)
  {
    RealD sumW;
    RealD sumWtr;
    TriangleSums(U,sumW,sumWtr);
    if ( sumW == 0.0 ) {
      return 0.0;
    }
    return sumWtr/(sumW*Gimpl::Nrep);
  }
  RealD RectangleAverage(const Field &U)
  {
    RealD sumW;
    RealD sumWtr;
    RectangleSums(U,sumW,sumWtr);
    if ( sumW == 0.0 ) {
      return 0.0;
    }
    return sumWtr/(sumW*Gimpl::Nrep);
  }

  // Unweighted averages of Re tr U_loop / Nrep for each loop orientation:
  //   0,1   : triangles k=0 and k=1
  //   2,3,4 : rectangles on the X, Y and Diagonal links
  static const int Norientation = 5;
  void OrientationAverages(const Field &U, std::vector<RealD> &avg)
  {
    GridBase *EdgeGrid   = Support->EdgeGrid;
    GridBase *VertexGrid = Support->VertexGrid;

    SphereGaugeField Usphere(EdgeGrid);
    LinkField        Uflat(VertexGrid);
    Gimpl::Split(U,Usphere,Uflat);

    ComplexField plaq0(EdgeGrid);
    ComplexField plaq1(EdgeGrid);
    ComplexField plaqX(EdgeGrid);
    ComplexField plaqY(EdgeGrid);
    ComplexField plaqD(EdgeGrid);
    Support->ForwardTriangles(Usphere,plaq0,plaq1);
    Support->TemporalPlaquette(Uflat,Usphere,plaqX,plaqY,plaqD);

    RealD norm = 1.0/(Gimpl::Nrep*(RealD)EdgeGrid->gSites()); // one loop of each orientation per edge site
    avg.resize(Norientation);
    avg[0] = real(TensorRemove(sum(plaq0)))*norm;
    avg[1] = real(TensorRemove(sum(plaq1)))*norm;
    avg[2] = real(TensorRemove(sum(plaqX)))*norm;
    avg[3] = real(TensorRemove(sum(plaqY)))*norm;
    avg[4] = real(TensorRemove(sum(plaqD)))*norm;
  }

  virtual RealD S(const Field &U)
  {
    RealD sumWtri;
    RealD sumWtrtri;
    RealD sumWrect;
    RealD sumWtrrect;
    SphereGaugeField Usphere(Support->EdgeGrid);
    LinkField        Uflat(Support->VertexGrid);
    Gimpl::Split(U,Usphere,Uflat);
    TriangleSums (Usphere,sumWtri ,sumWtrtri);
    RectangleSums(Usphere,Uflat,sumWrect,sumWtrrect);
    RealD ooNrep = 1.0/Gimpl::Nrep;
    return beta*( (sumWtri  - sumWtrtri *ooNrep)
		 +(sumWrect - sumWtrrect*ooNrep) );
  }

  // dS/dU = (beta/2Nrep) U x sum_loops w_loop staple_loop ; the algebra projection is applied by the integrator
  virtual void deriv(const Field &U, Field &dSdU)
  {
    GridBase *EdgeGrid   = Support->EdgeGrid;
    GridBase *VertexGrid = Support->VertexGrid;

    SphereGaugeField Usphere(EdgeGrid);
    LinkField        Uflat(VertexGrid);
    Gimpl::Split(U,Usphere,Uflat);

    // Triangles
    LinkField triX(EdgeGrid);
    LinkField triY(EdgeGrid);
    LinkField triD(EdgeGrid);
    Support->SphereStaples(Usphere,*TriangleWeight,triX,triY,triD);

    // Rectangles
    LinkField rectX(EdgeGrid);
    LinkField rectY(EdgeGrid);
    LinkField rectD(EdgeGrid);
    LinkField rectT(VertexGrid);
    Support->TemporalStaples(Uflat,Usphere,*RectangleWeight,rectX,rectY,rectD,rectT);

    RealD factor = 0.5*beta/Gimpl::Nrep;

    SphereGaugeField dSsphere(EdgeGrid);
    LinkField link(EdgeGrid);
    LinkField dSlink(EdgeGrid);

    link   = PeekIndex<LorentzIndex>(Usphere,IcosahedronPatchX);
    dSlink = link*(triX+rectX)*factor;
    PokeIndex<LorentzIndex>(dSsphere,dSlink,IcosahedronPatchX);

    link   = PeekIndex<LorentzIndex>(Usphere,IcosahedronPatchY);
    dSlink = link*(triY+rectY)*factor;
    PokeIndex<LorentzIndex>(dSsphere,dSlink,IcosahedronPatchY);

    link   = PeekIndex<LorentzIndex>(Usphere,IcosahedronPatchDiagonal);
    dSlink = link*(triD+rectD)*factor;
    PokeIndex<LorentzIndex>(dSsphere,dSlink,IcosahedronPatchDiagonal);

    LinkField dSflat(VertexGrid);
    dSflat = Uflat*rectT*factor;

    Gimpl::Merge(dSdU,dSsphere,dSflat,0.0);
  }
};

NAMESPACE_END(Grid);
