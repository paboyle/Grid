/*************************************************************************************

Grid physics library, www.github.com/paboyle/Grid

Source file: ./lib/qcd/action/gauge/Gauge_aggregate.h

Copyright (C) 2015

Author: paboyle <paboyle@ph.ed.ac.uk>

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

See the full license in the file "LICENSE" in the top level distribution
directory
*************************************************************************************/
			   /*  END LEGAL */
#ifndef GRID_QCD_GAUGE_H
#define GRID_QCD_GAUGE_H

/*! \dir
 * This directory contains implementations of a variety of discretisations of a non-Abelian gauge field.
 * To get started,
 * see Gauge.h.
 */

/*! \file
 * # Lattice gauge fields
 *
 * This header `#include`s all relevant headers for gauge actions.
 */

#include <Grid/qcd/action/gauge/GaugeImplementations.h>
#include <Grid/qcd/utils/WilsonLoops.h>
#include <Grid/qcd/action/gauge/WilsonGaugeAction.h>
#include <Grid/qcd/action/gauge/PlaqPlusRectangleAction.h>

/// \cond DO_NOT_DOCUMENT
NAMESPACE_BEGIN(Grid);
/// \endcond

/*! \name Wilson gauge action
* See WilsonGaugeAction.h for more details. */
/*! @{ */
/*! \typedef Wilson gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision */
typedef WilsonGaugeAction<PeriodicGimplR>          WilsonGaugeActionR;
/*! \typedef Single-precision Wilson gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef WilsonGaugeAction<PeriodicGimplF>          WilsonGaugeActionF;
/*! \typedef Double-precision Wilson gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef WilsonGaugeAction<PeriodicGimplD>          WilsonGaugeActionD;
/*! \typedef Wilson gauge action for \f$Sp(2n)\f$, in default precision */
typedef WilsonGaugeAction<SpPeriodicGimplR>        SpWilsonGaugeActionR;
/*! \typedef Single-precision Wilson gauge action for \f$Sp(2n)\f$ */
typedef WilsonGaugeAction<SpPeriodicGimplF>        SpWilsonGaugeActionF;
/*! \typedef Double-precision Wilson gauge action for \f$Sp(2n)\f$ */
typedef WilsonGaugeAction<SpPeriodicGimplD>        SpWilsonGaugeActionD;
/*! @} */

/*! \name Improved gauge actions
 * See PlaqPlusRectangleAction.h for more details. */
/*! @{ */
/*! \typedef General plaquette plus rectangle gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision */
typedef PlaqPlusRectangleAction<PeriodicGimplR>    PlaqPlusRectangleActionR;
/*! \typedef Single-precision, general plaquette plus rectangle gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef PlaqPlusRectangleAction<PeriodicGimplF>    PlaqPlusRectangleActionF;
/*! \typedef Double-precision, general plaquette plus rectangle gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef PlaqPlusRectangleAction<PeriodicGimplD>    PlaqPlusRectangleActionD;
/*! \typedef Iwasaki gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision */
typedef IwasakiGaugeAction<PeriodicGimplR>         IwasakiGaugeActionR;
/*! \typedef Single-precision Iwasaki gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef IwasakiGaugeAction<PeriodicGimplF>         IwasakiGaugeActionF;
/*! \typedef Double-precision Iwasaki gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef IwasakiGaugeAction<PeriodicGimplD>         IwasakiGaugeActionD;
/*! \typedef Symanzik gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision */
typedef SymanzikGaugeAction<PeriodicGimplR>        SymanzikGaugeActionR;
/*! \typedef Single-precision Symanzik gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef SymanzikGaugeAction<PeriodicGimplF>        SymanzikGaugeActionF;
/*! \typedef Double-precision Symanzik gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef SymanzikGaugeAction<PeriodicGimplD>        SymanzikGaugeActionD;
/*! \typedef DBW2 gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision */
typedef DBW2GaugeAction<PeriodicGimplR>            DBW2GaugeActionR;
/*! \typedef Single-precision DBW2 gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef DBW2GaugeAction<PeriodicGimplF>            DBW2GaugeActionF;
/*! \typedef Double-precision DBW2 gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$ */
typedef DBW2GaugeAction<PeriodicGimplD>            DBW2GaugeActionD;
/*! @} */

/*! \name Gauge actions with conjugated boundary conditions */
/*! @{ */
/*! \typedef Wilson gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision, with conjugated boundary conditions */
typedef WilsonGaugeAction<ConjugateGimplR>          ConjugateWilsonGaugeActionR;
/*! \typedef Single-precision Wilson gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef WilsonGaugeAction<ConjugateGimplF>          ConjugateWilsonGaugeActionF;
/*! \typedef Double-precision Wilson gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef WilsonGaugeAction<ConjugateGimplD>          ConjugateWilsonGaugeActionD;

/*! \typedef General plaquette plus rectangle gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision, with conjugated boundary conditions */
typedef PlaqPlusRectangleAction<ConjugateGimplR>    ConjugatePlaqPlusRectangleActionR;
/*! \typedef Single-precision, general plaquette plus rectangle gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef PlaqPlusRectangleAction<ConjugateGimplF>    ConjugatePlaqPlusRectangleActionF;
/*! \typedef Double-precision, general plaquette plus rectangle gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef PlaqPlusRectangleAction<ConjugateGimplD>    ConjugatePlaqPlusRectangleActionD;
/*! \typedef Iwasaki gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision, with conjugated boundary conditions */
typedef IwasakiGaugeAction<ConjugateGimplR>         ConjugateIwasakiGaugeActionR;
/*! \typedef Single-precision Iwasaki gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef IwasakiGaugeAction<ConjugateGimplF>         ConjugateIwasakiGaugeActionF;
/*! \typedef Double-precision Iwasaki gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef IwasakiGaugeAction<ConjugateGimplD>         ConjugateIwasakiGaugeActionD;
/*! \typedef Symanzik gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, in default precision, with conjugated boundary conditions */
typedef SymanzikGaugeAction<ConjugateGimplR>        ConjugateSymanzikGaugeActionR;
/*! \typedef Single-precision Symanzik gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef SymanzikGaugeAction<ConjugateGimplF>        ConjugateSymanzikGaugeActionF;
/*! \typedef Double-precision Symanzik gauge action for \f$SU(N)\f$ or \f$Sp(2n)\f$, with conjugated boundary conditions */
typedef SymanzikGaugeAction<ConjugateGimplD>        ConjugateSymanzikGaugeActionD;
/*! @} */

/// \cond DO_NOT_DOCUMENT
NAMESPACE_END(Grid);
/// \endcond

#endif
