/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./lib/cartesian/CartesianCrossIcosahedron.h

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

NAMESPACE_BEGIN(Grid);
    
/////////////////////////////////////////////////////////////////////////////////////////
// Grid Support.
/////////////////////////////////////////////////////////////////////////////////////////

enum IcosahedralMeshType {
  IcosahedralVertices,
  IcosahedralEdges
} ;
enum NorthSouth {
  North = 1,
  South = 0
};
enum IcoshedralDirections {
  IcosahedronPatchX = 0,
  IcosahedronPatchY = 1,
  IcosahedronPatchDiagonal=2,
  NumIcosahedralPolarizations
};

const int IcosahedralPatches = 10;
const int HemiPatches=IcosahedralPatches/2;
const int NorthernHemisphere = HemiPatches;
const int SouthernHemisphere = 0;

class GridCartesianCrossIcosahedron: public GridCartesian {

public:

  IcosahedralMeshType meshType;

  // Number of flat dimensions placed before the two sphere dimensions (default none).
  // Dimension order: leading flat dims, L, L, trailing flat dims, patch.
  // A leading dimension of extent Ls with no SIMD gives a field of Ls copies with the copy index
  // running fastest: for every outer site, poles included, osite = Ls * (osite without it) + s.
  int leadingFlat;
  virtual int IcosahedralLeadingFlatDimensions(void) const override { return leadingFlat; };
  bool isFlatDimension(int d) const {
    return (d!=leadingFlat) && (d!=leadingFlat+1) && (d!=_ndimension-1);
  }

  IcosahedralMeshType MeshType(void) { return meshType; };
  
  /////////////////////////////////////////////////////////////////////////
  // Constructor takes a parent grid and possibly subdivides communicator.
  /////////////////////////////////////////////////////////////////////////
  /*
  GridCartesian(const Coordinate &dimensions,
		const Coordinate &simd_layout,
		const Coordinate &processor_grid,
		const GridCartesian &parent) : GridBase(processor_grid,parent,dummy)
  {
    GRID_ASSERT(0); // No subdivision
  }
  GridCartesian(const Coordinate &dimensions,
		const Coordinate &simd_layout,
		const Coordinate &processor_grid,
		const GridCartesian &parent,int &split_rank) : GridBase(processor_grid,parent,split_rank)
  {
    GRID_ASSERT(0); // No subdivision
  }
  */
  /////////////////////////////////////////////////////////////////////////
  // Construct from comm world
  /////////////////////////////////////////////////////////////////////////
  GridCartesianCrossIcosahedron(const Coordinate &dimensions,
				const Coordinate &simd_layout,
				const Coordinate &processor_grid,
				IcosahedralMeshType _meshType,
				int _leadingFlat=0) : GridCartesian(dimensions,simd_layout,processor_grid)
  {
    meshType = _meshType;
    leadingFlat = _leadingFlat;
    GRID_ASSERT(leadingFlat>=0);
    GRID_ASSERT(leadingFlat+3<=_ndimension);
    GRID_ASSERT(dimensions[leadingFlat]==dimensions[leadingFlat+1]);
    Coordinate S2dimensions=dimensions;
    Coordinate S2simd      =simd_layout;
    Coordinate S2procs     =processor_grid;

    GRID_ASSERT(simd_layout[leadingFlat]==1);   // Force simd into perpendicular dimensions
    GRID_ASSERT(simd_layout[leadingFlat+1]==1); // to avoid pole storage complexity interacting with SIMD.
    GRID_ASSERT(simd_layout[_ndimension-1]==1); // The patch index selects the connectivity and cannot be a SIMD lane
    GRID_ASSERT(dimensions[_ndimension-1]==IcosahedralPatches);
    GRID_ASSERT(processor_grid[_ndimension-1]<=2); // Keeps the patches that need a pole on the same node

    // Save a copy of the basic cartesian initialisation volume
    cartesianOsites = this->_osites;

    // allocate the pole storage if we are seeking vertex domain data
    if ( meshType == IcosahedralVertices ) {
      InitPoles();
    } else {
      // The edge mesh has no pole storage
      hasNorthPole   =0;
      hasSouthPole   =0;
      northPoleOsite =0;
      southPoleOsite =0;
      northPoleOsites=0;
      southPoleOsites=0;
    }
  }

  virtual ~GridCartesianCrossIcosahedron() = default;

  ////////////////////////////////////////////////
  // Use to decide if a given grid is icosahedral
  ////////////////////////////////////////////////
  int hasNorthPole;
  int hasSouthPole;
  int northPoleOsite;
  int southPoleOsite;
  int northPoleOsites;
  int southPoleOsites;
  int cartesianOsites;

  virtual int isIcosahedral(void)           override { return 1;}
  virtual int isIcosahedralVertex(void)     override { return meshType==IcosahedralVertices;}
  virtual int isIcosahedralEdge  (void)     override { return meshType==IcosahedralEdges;}
  virtual int NorthPoleOsite(void)  const override { return northPoleOsite; };
  virtual int NorthPoleOsites(void) const override { return northPoleOsites; };
  virtual int SouthPoleOsite(void)  const override { return southPoleOsite; };
  virtual int SouthPoleOsites(void) const override { return southPoleOsites; };
  virtual int ownsNorthPole(void)   const override { return hasNorthPole; };
  virtual int ownsSouthPole(void)   const override { return hasSouthPole; };
  virtual int CartesianOsites(void) const override { return cartesianOsites; };
  virtual int64_t PoleIdxForOcoor(Coordinate &Coor) override
  {
    // Work out the pole_osite. Pick the higher dims
    Coordinate rdims;
    Coordinate ocoor;
    int64_t pole_idx;
    int Ndm1 = this->Nd()-1;
    for(int d=0;d<Ndm1;d++){
      if ( isFlatDimension(d) ) {
	rdims.push_back(this->_rdimensions[d]);
	ocoor.push_back(Coor[d]%this->_rdimensions[d]);
      }
    }
    Lexicographic::IndexFromCoor(ocoor,pole_idx,rdims);
    return pole_idx;
  }
  virtual int64_t PoleSiteForOcoor(Coordinate &Coor) override
  {
    int Ndm1 = this->Nd()-1;
    int64_t pole_idx = this->PoleIdxForOcoor(Coor);
    int64_t pole_osite;
    if ( Coor[Ndm1] >= HemiPatches ) {
      pole_osite = pole_idx + this->NorthPoleOsite();
    } else {
      pole_osite = pole_idx + this->SouthPoleOsite();
    }
    return pole_osite;
  }


  void InitPoles(void)
  {
    int Ndm1 = _ndimension-1;
    ///////////////////////
    // Add the extra pole storage
    ///////////////////////
    // Vertices = 1x LxLx D1...Dn + 2.D1...Dn
    // All the flat dimensions: not the LxL and not the 10 patch dim
    int OrthogSize = 1;
    for (int d = 0; d < Ndm1; d++) {
      if ( isFlatDimension(d) ) {
	OrthogSize *= _gdimensions[d];
      }
    }
    _fsites += OrthogSize*2;
    _gsites += OrthogSize*2;

    // Simd reduced sizes are multiplied up.
    // If the leading LxL are simd-ized, the vector objects will contain "redundant" lanes
    // which should contain identical north (south) pole data
    OrthogSize = 1;
    for (int d = 0; d < Ndm1; d++) {
      if ( isFlatDimension(d) ) {
	OrthogSize *= _rdimensions[d];
      }
    }

    // Grow the local volume to hold pole data
    // on rank (0,0) in the LxL planes
    // since SIMD must be placed in the orthogonal directions
    Coordinate pcoor = this->ThisProcessorCoor();
    Coordinate pgrid = this->ProcessorGrid();

    const int xdim=leadingFlat;
    const int ydim=leadingFlat+1;
    /*
     *
     *  /\/\/\/\/\
     * /\/\/\/\/\/
     * \/\/\/\/\/
     *
     *  y
     * /
     * \x
     *
     * Labelling patches as 5 6 7 8 9
     *                      0 1 2 3 4
     *
     * Will ban distribution of the patch dimension by more than 2.
     *
     * Hence all 5 patches associated with the pole must have the
     * appropriate "corner" of the patch L^2 located on the SAME rank.
     */ 
    
    if( (pcoor[xdim]==pgrid[xdim]-1) && (pcoor[ydim]==0) && (pcoor[Ndm1]==0) ){
      hasSouthPole   =1;
      southPoleOsite=this->_osites; 
      southPoleOsites=OrthogSize;
      this->_osites += OrthogSize;
    } else {
      hasSouthPole   =0;
      southPoleOsites=0;
      southPoleOsite=0;
    }
    if( (pcoor[xdim]==0) && (pcoor[ydim]==pgrid[ydim]-1) && (pcoor[Ndm1]==pgrid[Ndm1]-1) ){
      hasNorthPole   =1;
      northPoleOsite=this->_osites;
      northPoleOsites=OrthogSize;
      this->_osites += OrthogSize;
    } else {
      hasNorthPole   =0;
      northPoleOsites=0;
      northPoleOsite=0;
    }
    std::cout << GridLogDebug<<"Icosahedral vertex field volume " << this->_osites<<std::endl;
    std::cout << GridLogDebug<<"Icosahedral south pole offset   " << this->southPoleOsite<<std::endl;
    std::cout << GridLogDebug<<"Icosahedral north pole offset   " << this->northPoleOsite<<std::endl;
    std::cout << GridLogDebug<<"Icosahedral south pole size     " << this->southPoleOsites<<std::endl;
    std::cout << GridLogDebug<<"Icosahedral north pole size     " << this->northPoleOsites<<std::endl;
  };

};

NAMESPACE_END(Grid);
