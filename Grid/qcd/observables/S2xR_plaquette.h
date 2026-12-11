/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./Grid/qcd/observables/S2xR_plaquette.h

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

#include <Grid/qcd/action/gauge/WilsonS2xRGaugeAction.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Logs the weighted averages of Re tr U_loop / Nrep over the triangles and over the
// sphere-flat rectangles after every trajectory, and keeps their history.
// The action is borrowed; its weights define the averages.
////////////////////////////////////////////////////////////////////////////////////////
template <class Gimpl>
class S2xRPlaquetteLogger : public HmcObservable<typename Gimpl::Field> {
public:
  typedef typename Gimpl::Field Field;

  WilsonS2xRGaugeAction<Gimpl> *Action;
  std::vector<RealD> TriangleHistory;                  // weighted average over triangles
  std::vector<RealD> RectangleHistory;                 // weighted average over rectangles
  std::vector<std::vector<RealD> > OrientationHistory; // unweighted, per orientation

  S2xRPlaquetteLogger(WilsonS2xRGaugeAction<Gimpl> *Action_) : Action(Action_)
  {
  }

  void TrajectoryComplete(int traj,
                          Field &U,
                          GridSerialRNG &sRNG,
                          GridParallelRNG &pRNG)
  {
    RealD tri  = Action->TriangleAverage(U);
    RealD rect = Action->RectangleAverage(U);
    std::vector<RealD> orient;
    Action->OrientationAverages(U,orient);
    TriangleHistory.push_back(tri);
    RectangleHistory.push_back(rect);
    OrientationHistory.push_back(orient);

    int def_prec = std::cout.precision();
    std::cout << GridLogMessage
	      << std::setprecision(std::numeric_limits<Real>::digits10 + 1)
	      << "S2xR plaquette: [ " << traj << " ] triangle " << tri << " rectangle " << rect << std::endl;
    std::cout << GridLogMessage
	      << std::setprecision(std::numeric_limits<Real>::digits10 + 1)
	      << "S2xR orientation: [ " << traj << " ]"
	      << " tri0 "  << orient[0]
	      << " tri1 "  << orient[1]
	      << " rectX " << orient[2]
	      << " rectY " << orient[3]
	      << " rectD " << orient[4] << std::endl;
    std::cout.precision(def_prec);
  }
};

NAMESPACE_END(Grid);
