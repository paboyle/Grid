/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./tests/forces/Test_wilsonclover_csw_force.cc

    Copyright (C) 2026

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
/////////////////////////////////////////////////////////////////////////////////////////////
// Finite-difference test of the Wilson-clover force with separate spatial and temporal
// clover coefficients.
//
// The clover term multiplies the three spatial planes (XY, XZ, YZ) by csw_r and the three
// planes that contain the temporal direction (XT, YT, ZT) by csw_t, so its derivative must
// use the same coefficient on each plane. The action is the unpreconditioned two-flavour
// pseudofermion action S = phi^dag (M^dag M)^{-1} phi, whose force goes through MDeriv
// (hopping and clover terms). ForceTest (ForceTest.h) compares dS = S(U'') - S(U) with the
// force prediction at eps = 0.02, 0.01 and 0.005. A correct force leaves a discrepancy of
// order eps^3, a wrong coefficient on some planes one of order eps, a sizeable fraction of
// dS. A case passes if |discrepancy / dS| at the smallest eps is below 1e-2: here a correct
// force gives below 1e-4, and csw_r on the temporal planes about 0.3. The ratios of
// successive discrepancies are printed for information only: they lose their meaning once
// the discrepancy reaches the rounding level.
//
// Cases: WilsonCloverFermionD and CompactWilsonCloverFermionD, each with
// (csw_r, csw_t) = (1.0, 2.0), which needs the temporal planes to carry csw_t, and
// (1.0, 1.0).
/////////////////////////////////////////////////////////////////////////////////////////////
#include <Grid/Grid.h>

using namespace std;
using namespace Grid;

#include "ForceTest.h"

bool CheckForce(Action<LatticeGaugeField> &action, LatticeGaugeField &U, const std::string &label,
                RealD csw_r, RealD csw_t)
{
  std::stringstream name;
  name << label << " csw_r " << csw_r << " csw_t " << csw_t;
  MomentumFilterNone<LatticeGaugeField> FilterNone;
  const int neps = 3;
  RealD eps = 0.02, d[neps], dS[neps];
  for (int i = 0; i < neps; i++, eps *= 0.5) {
    d[i] = ForceTest<GimplTypesR>(action, U, FilterNone, eps, &dS[i]);
    std::cout << GridLogMessage << name.str() << ": eps " << eps << " dS " << dS[i] << " discrepancy " << d[i];
    if (i > 0) std::cout << "  ratio to previous " << d[i-1] / d[i];
    std::cout << std::endl;
  }
  RealD rel = std::fabs(d[neps-1] / dS[neps-1]);
  bool ok = rel < 1.0e-2;
  std::cout << GridLogMessage << "CSWFORCE " << name.str() << " rel " << rel
            << " ratio " << d[neps-2] / d[neps-1] << (ok ? " PASS" : " FAIL") << std::endl;
  return ok;
}

template<class FermionOp>
bool CheckTwoFlavour(GridCartesian &UGrid, GridRedBlackCartesian &UrbGrid, LatticeGaugeField &U,
                     RealD mass, RealD csw_r, RealD csw_t, const std::string &label)
{
  FermionOp Dw(U, UGrid, UrbGrid, mass, csw_r, csw_t);
  ConjugateGradient<LatticeFermion> CG(1.0e-12, 10000);
  TwoFlavourPseudoFermionAction<WilsonImplD> Nf2(Dw, CG, CG);
  return CheckForce(Nf2, U, label, csw_r, csw_t);
}

int main(int argc, char **argv)
{
  Grid_init(&argc, &argv);
  std::cout << std::setprecision(14);

  GridCartesian         *UGrid   = SpaceTimeGrid::makeFourDimGrid(GridDefaultLatt(), GridDefaultSimd(Nd, vComplex::Nsimd()), GridDefaultMpi());
  GridRedBlackCartesian *UrbGrid = SpaceTimeGrid::makeFourDimRedBlackGrid(UGrid);

  std::vector<int> seeds({11, 12, 13, 14});
  GridParallelRNG RNG4(UGrid);
  RNG4.SeedFixedIntegers(seeds);

  LatticeGaugeField U(UGrid);
  SU<Nc>::HotConfiguration(RNG4, U);

  const RealD mass = 0.1;
  const std::vector<std::vector<RealD>> csw({{1.0, 2.0}, {1.0, 1.0}});

  bool pass = true;
  for (auto &c : csw) {
    pass = CheckTwoFlavour<WilsonCloverFermionD>(*UGrid, *UrbGrid, U, mass, c[0], c[1], "TwoFlavour_WilsonClover") && pass;
    pass = CheckTwoFlavour<CompactWilsonCloverFermionD>(*UGrid, *UrbGrid, U, mass, c[0], c[1], "TwoFlavour_CompactWilsonClover") && pass;
  }

  std::cout << GridLogMessage << "TEST RESULT: " << (pass ? "PASS" : "FAIL") << std::endl;
  GRID_ASSERT(pass);
  Grid_finalize();
}
