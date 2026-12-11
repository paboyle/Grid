/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./Grid/qcd/utils/IcosahedralFiveD.h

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

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// Fields with a fifth dimension on the icosahedral grids.
//
// The five dimensional grid is the four dimensional one with a leading dimension of extent Ls
// and no SIMD in it:
//
//   4D  ( L, L, flat..., 10 )        5D  ( Ls, L, L, flat..., 10 ),  leading flat dimensions = 1
//
// Storage is then Ls copies with s running fastest, for every outer site and SIMD lane,
// pole sites included:
//
//   osite5 = Ls * osite4 + s
//
// so that fields without s dependence (links, geometry) stay on the 4D grid and are read at
// osite5 / Ls, and the 4D stencil serves the 5D field: the neighbour of (osite4,s) is (neighbour4,s),
// with the 4D permute flag.
////////////////////////////////////////////////////////////////////////////////////////

// Checks that grid5 is grid4 with a leading dimension; returns Ls
inline int IcosahedralFiveDimLs(GridBase *grid4,GridBase *grid5)
{
  GRID_ASSERT(grid4->isIcosahedral());
  GRID_ASSERT(grid5->isIcosahedral());
  GRID_ASSERT(grid4->isIcosahedralVertex()==grid5->isIcosahedralVertex());
  GRID_ASSERT(grid4->IcosahedralLeadingFlatDimensions()==0);
  GRID_ASSERT(grid5->IcosahedralLeadingFlatDimensions()==1);
  GRID_ASSERT(grid5->Nd()==grid4->Nd()+1);
  GRID_ASSERT(grid5->_simd_layout[0]==1);
  GRID_ASSERT(grid5->_processors[0]==1);
  for(int d=0;d<grid4->Nd();d++){
    GRID_ASSERT(grid5->_fdimensions[d+1]==grid4->_fdimensions[d]);
    GRID_ASSERT(grid5->_simd_layout[d+1]==grid4->_simd_layout[d]);
    GRID_ASSERT(grid5->_processors[d+1]==grid4->_processors[d]);
  }
  int Ls = grid5->_fdimensions[0];
  GRID_ASSERT(grid5->oSites()==Ls*grid4->oSites());
  GRID_ASSERT(grid5->CartesianOsites()==Ls*grid4->CartesianOsites());
  if ( grid4->isIcosahedralVertex() ) {
    GRID_ASSERT(grid5->SouthPoleOsites()==Ls*grid4->SouthPoleOsites());
    GRID_ASSERT(grid5->NorthPoleOsites()==Ls*grid4->NorthPoleOsites());
    if ( grid4->ownsSouthPole() ) {
      GRID_ASSERT(grid5->SouthPoleOsite()==Ls*grid4->SouthPoleOsite());
    }
    if ( grid4->ownsNorthPole() ) {
      GRID_ASSERT(grid5->NorthPoleOsite()==Ls*grid4->NorthPoleOsite());
    }
  }
  return Ls;
}

template<class vobj>
void IcosahedralInsertSlice(const Lattice<vobj> &in4,Lattice<vobj> &out5,int s)
{
  GridBase *grid4 = in4.Grid();
  GridBase *grid5 = out5.Grid();
  const int Ls = IcosahedralFiveDimLs(grid4,grid5);
  GRID_ASSERT(s>=0);
  GRID_ASSERT(s<Ls);
  autoView(in_v ,in4 ,AcceleratorRead);
  autoView(out_v,out5,AcceleratorWrite);
  accelerator_for(ss,grid4->oSites(),vobj::Nsimd(),{
    coalescedWrite(out_v[Ls*ss+s],in_v(ss));
  });
}

template<class vobj>
void IcosahedralExtractSlice(Lattice<vobj> &out4,const Lattice<vobj> &in5,int s)
{
  GridBase *grid4 = out4.Grid();
  GridBase *grid5 = in5.Grid();
  const int Ls = IcosahedralFiveDimLs(grid4,grid5);
  GRID_ASSERT(s>=0);
  GRID_ASSERT(s<Ls);
  autoView(in_v ,in5 ,AcceleratorRead);
  autoView(out_v,out4,AcceleratorWriteDiscard);
  accelerator_for(ss,grid4->oSites(),vobj::Nsimd(),{
    coalescedWrite(out_v[ss],in_v(Ls*ss+s));
  });
}

NAMESPACE_END(Grid);
