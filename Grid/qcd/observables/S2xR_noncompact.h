/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./Grid/qcd/observables/S2xR_noncompact.h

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

#include <Grid/qcd/action/gauge/NonCompactU1S2xRGaugeAction.h>

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Logs the action by loop class, the mean square loop angle by orientation, and the
// monitors of the flat directions, after every trajectory; keeps their history.
// The action is borrowed; its weights define the averages.
////////////////////////////////////////////////////////////////////////////////////////
template <class Gimpl>
class S2xRNonCompactLogger : public HmcObservable<typename Gimpl::Field> {
public:
  typedef typename Gimpl::Field Field;

  NonCompactU1S2xRGaugeAction<Gimpl> *Action;
  std::vector<std::vector<RealD> > Theta2History; // per orientation
  std::vector<std::vector<RealD> > ActionHistory; // per orientation

  S2xRNonCompactLogger(NonCompactU1S2xRGaugeAction<Gimpl> *Action_) : Action(Action_)
  {
  }

  void TrajectoryComplete(int traj,
                          Field &A,
                          GridSerialRNG &sRNG,
                          GridParallelRNG &pRNG)
  {
    std::vector<RealD> theta2;
    std::vector<RealD> action;
    Action->OrientationMoments(A,theta2,action);
    Theta2History.push_back(theta2);
    ActionHistory.push_back(action);

    int def_prec = std::cout.precision();
    std::cout << GridLogMessage
	      << std::setprecision(std::numeric_limits<Real>::digits10 + 1)
	      << "S2xR noncompact action: [ " << Theta2History.size() << " ]"
	      << " triangle "  << action[0]+action[1]
	      << " rectangle " << action[2]+action[3]+action[4]
	      << " max angle " << Action->MaxAngle(A)
	      << " Polyakov angle " << Action->PolyakovAngle(A) << std::endl;
    std::cout << GridLogMessage
	      << std::setprecision(std::numeric_limits<Real>::digits10 + 1)
	      << "S2xR noncompact theta2: [ " << Theta2History.size() << " ]"
	      << " tri0 "  << theta2[0]
	      << " tri1 "  << theta2[1]
	      << " rectX " << theta2[2]
	      << " rectY " << theta2[3]
	      << " rectD " << theta2[4] << std::endl;
    std::cout.precision(def_prec);
  }
};

NAMESPACE_END(Grid);
