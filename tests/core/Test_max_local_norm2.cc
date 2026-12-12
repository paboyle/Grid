/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./tests/core/Test_max_local_norm2.cc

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
// maxLocalNorm2 against a host loop over every local site followed by GlobalMax, on fields
// of several types, precisions and checkerboards, and on fields whose maximum is planted at
// the first or the last site. A maximum does not depend on the order in which the sites are
// compared, so the two must agree exactly.
//
//   mpirun -n 1 ./Test_max_local_norm2 --grid 16.16.16.48 --mpi 1.1.1.1
/////////////////////////////////////////////////////////////////////////////////////////////
#include <Grid/Grid.h>

using namespace Grid;

static int failures = 0;

// The host loop runs over the local coordinates of a full grid. On a red-black grid
// LocalIndexToLocalCoor gives coordinates in the halved local box, which peekLocalSite would
// halve again in the checkerboarded dimension, reading half of the sites twice and the other
// half never. A checkerboarded field is therefore placed in a zeroed field on the full grid
// first: norms are non-negative, so the zero sites cannot raise the maximum.
template<class vobj> RealD maxLocalNorm2HostLoop(const Lattice<vobj> &arg, GridBase *full)
{
  typedef typename vobj::tensor_reduced vscalar;
  typedef typename vscalar::scalar_object scalar;

  if ( arg.Grid()->_isCheckerBoarded ) {
    Lattice<vobj> f(full);
    f = Zero();
    setCheckerboard(f, arg);
    return maxLocalNorm2HostLoop(f, full);
  }

  Lattice<vscalar> inner = localNorm2(arg);
  GridBase *grid = arg.Grid();

  RealD max = 0.0;
  autoView(inner_v, inner, CpuRead);
  for(int l=0;l<grid->lSites();l++){
    Coordinate coor;
    scalar val;
    grid->LocalIndexToLocalCoor(l,coor);
    peekLocalSite(val,inner_v,coor);
    RealD r = real(TensorRemove(val));
    if ( (l==0) || (r>max) ) max = r;
  }
  grid->GlobalMax(max);
  return max;
}

template<class Field> void Check(const std::string &name, const Field &f, GridBase *full)
{
  RealD dev = maxLocalNorm2(f);
  RealD ref = maxLocalNorm2HostLoop(f, full);
  bool pass = (dev == ref);
  std::cout << GridLogMessage << std::setprecision(17) << name
            << " maxLocalNorm2 " << dev << " host loop " << ref
            << (pass ? "  PASS" : "  ** FAIL **") << std::endl;
  if ( !pass ) failures++;
}

// Scale the field at one global site so that it holds the maximum
template<class Field> void Plant(Field &f, const Coordinate &site)
{
  typename Field::scalar_object s;
  peekSite(s, f, site);
  s = s * ComplexD(10.0);
  pokeSite(s, f, site);
}

int main(int argc, char **argv)
{
  Grid_init(&argc, &argv);

  Coordinate latt = GridDefaultLatt();
  GridCartesian         *UGrid   = SpaceTimeGrid::makeFourDimGrid(latt, GridDefaultSimd(Nd,vComplexD::Nsimd()), GridDefaultMpi());
  GridRedBlackCartesian *UrbGrid = SpaceTimeGrid::makeFourDimRedBlackGrid(UGrid);
  GridCartesian         *UGridF  = SpaceTimeGrid::makeFourDimGrid(latt, GridDefaultSimd(Nd,vComplexF::Nsimd()), GridDefaultMpi());

  GridParallelRNG RNG (UGrid ); RNG.SeedFixedIntegers(std::vector<int>({1,2,3,4}));
  GridParallelRNG RNGF(UGridF); RNGF.SeedFixedIntegers(std::vector<int>({5,6,7,8}));

  LatticeComplexD      c(UGrid);     gaussian(RNG,c);     Check("LatticeComplexD          ",c,UGrid);
  LatticeColourMatrixD m(UGrid);     gaussian(RNG,m);     Check("LatticeColourMatrixD     ",m,UGrid);
  LatticeGaugeFieldD   U(UGrid);     gaussian(RNG,U);     Check("LatticeGaugeFieldD       ",U,UGrid);
  LatticeFermionD      psi(UGrid);   gaussian(RNG,psi);   Check("LatticeFermionD          ",psi,UGrid);
  LatticePropagatorD   prop(UGrid);  gaussian(RNG,prop);  Check("LatticePropagatorD       ",prop,UGrid);
  LatticeFermionF      psiF(UGridF); gaussian(RNGF,psiF); Check("LatticeFermionF          ",psiF,UGridF);
  LatticeFermionD      psiO(UrbGrid); pickCheckerboard(Odd,psiO,psi);
  Check("LatticeFermionD odd      ",psiO,UGrid);
  LatticeComplexD      z(UGrid);     z = Zero();          Check("LatticeComplexD zero     ",z,UGrid);

  Coordinate first(Nd,0);
  Coordinate last(Nd);
  for(int mu=0;mu<Nd;mu++) last[mu] = latt[mu]-1;
  Plant(psi,first); Check("LatticeFermionD first max",psi,UGrid);
  Plant(m,last);    Check("LatticeColourMatrixD last",m,UGrid);

  // Checkerboarded, maximum at the last site: outside the half of a red-black field that a
  // loop over LocalIndexToLocalCoor with peekLocalSite reads
  LatticeFermionD psiL(UGrid);  gaussian(RNG,psiL);
  Plant(psiL,last);
  LatticeFermionD psiLcb(UrbGrid); pickCheckerboard(UrbGrid->CheckerBoard(last),psiLcb,psiL);
  Check("LatticeFermionD cb last  ",psiLcb,UGrid);

  // Cost per call
  const int ncall = 20;
  maxLocalNorm2(U);
  RealD t0 = usecond();
  for(int i=0;i<ncall;i++) maxLocalNorm2(U);
  RealD t1 = usecond();
  std::cout << GridLogMessage << "maxLocalNorm2 of a LatticeGaugeFieldD: "
            << (t1-t0)/ncall/1000.0 << " ms per call" << std::endl;

  std::cout << GridLogMessage << (failures ? "Test_max_local_norm2: FAILURES"
                                           : "Test_max_local_norm2: ALL PASS") << std::endl;
  Grid_finalize();
  return failures ? 1 : 0;
}
