/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/IO/Test_S2xR_coupling_file.cc

    Copyright (C) 2026

Author: Nobuyuki Matsumoto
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
#include <Grid/Grid.h>
#include <Grid/qcd/utils/IcosahedralSupport.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Read an S2 x R coupling file, place the gauge weights in Grid fields and check them
//
//   read back   : every weight, at every flat coordinate, equals the file value exactly
//   total area  : sum over triangles of 1/beta_triangle = 4 pi gsqR / atbare
//   triangles   : beta_triangle(z,k) = atbare / (gsqR A), with A the spherical area of the
//                 triangle that Grid's own stencil assigns to (z,k), from the file's positions
//   rectangles  : beta_rectangle(z,pol) = 2 A_link / (atbare gsqR l^2), with l the geodesic
//                 length of Grid's link (z,pol) and A_link the area between the link and the
//                 dual points (projected circumcentres) of the two triangles sharing it
//
// The last two tie each weight to the loop Grid's kernels will use it for.
//
// Usage: --grid L.L.Lt.10 --coeff <file.h5>
////////////////////////////////////////////////////////////////////////////////////////

#ifdef HAVE_HDF5

typedef std::array<RealD,3> Vec3;

static Vec3 cross(const Vec3 &a,const Vec3 &b)
{
  Vec3 c;
  c[0] = a[1]*b[2]-a[2]*b[1];
  c[1] = a[2]*b[0]-a[0]*b[2];
  c[2] = a[0]*b[1]-a[1]*b[0];
  return c;
}
static RealD dot(const Vec3 &a,const Vec3 &b)
{
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
// Area of the spherical triangle with unit vector corners
static RealD sphericalArea(const Vec3 &a,const Vec3 &b,const Vec3 &c)
{
  RealD num = fabs(dot(a,cross(b,c)));
  RealD den = 1.0 + dot(a,b) + dot(b,c) + dot(c,a);
  return 2.0*atan2(num,den);
}
// Circumcentre of the triangle projected onto the unit sphere
static Vec3 dualPoint(const Vec3 &a,const Vec3 &b,const Vec3 &c)
{
  Vec3 ba;
  Vec3 ca;
  Vec3 sum;
  for(int i=0;i<3;i++){
    ba[i]  = b[i]-a[i];
    ca[i]  = c[i]-a[i];
    sum[i] = a[i]+b[i]+c[i];
  }
  Vec3 n = cross(ba,ca);
  RealD norm = sqrt(dot(n,n));
  RealD sign = (dot(n,sum) > 0.0) ? 1.0 : -1.0;
  for(int i=0;i<3;i++){
    n[i] = sign*n[i]/norm;
  }
  return n;
}

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  GRID_ASSERT(GridCmdOptionExists(argv,argv+argc,"--coeff"));
  std::string path = GridCmdOptionPayload(argv,argv+argc,"--coeff");

  typedef IcosahedralU1Gimpl Gimpl; // supplies the weight field types
  typedef Gimpl::TriangleWeightField  TriangleWeightField;
  typedef Gimpl::RectangleWeightField RectangleWeightField;

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  const int L  = latt_size[0];
  const int Lt = latt_size[2];

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  IcosahedralCouplingFile File;
  File.Read(path);
  GRID_ASSERT(File.L==L);
  const int n  = File.Nvertex();
  const int nc = File.Nedge();

  TriangleWeightField  TriW(&EdgeGrid);
  RectangleWeightField RectW(&EdgeGrid);
  File.FillTriangleWeights(TriW);
  File.FillRectangleWeights(RectW);

  ///////////////////////////////////////////////////////////
  // Read back at every flat coordinate
  ///////////////////////////////////////////////////////////
  {
    int64_t nbad = 0;
    for(int t=0;t<Lt;t++){
      Coordinate orthog(1);
      orthog[0] = t;
      std::vector<TriangleWeightField::scalar_object>  tri;
      std::vector<RectangleWeightField::scalar_object> rect;
      GetSphereSlice(TriW ,tri ,orthog);
      GetSphereSlice(RectW,rect,orthog);
      for(int row=0;row<nc;row++){
	for(int k=0;k<2;k++){
	  if ( tri[row](k)()() != ComplexD(File.BetaTriangle(row,k),0.0) ) {
	    nbad++;
	  }
	}
	for(int pol=0;pol<3;pol++){
	  if ( rect[row](pol)()() != ComplexD(File.BetaRectangle(row,pol),0.0) ) {
	    nbad++;
	  }
	}
      }
    }
    std::cout << GridLogMessage << " read back   : mismatches "<<nbad<<std::endl;
    GRID_ASSERT(nbad==0);
  }

  ///////////////////////////////////////////////////////////
  // Total area
  ///////////////////////////////////////////////////////////
  {
    RealD sum = 0.0;
    for(int row=0;row<nc;row++){
      for(int k=0;k<2;k++){
	sum += 1.0/File.BetaTriangle(row,k);
      }
    }
    RealD expect = 4.0*M_PI*File.gsqR/File.atbare;
    std::cout << GridLogMessage << " total area  : sum 1/beta_triangle "<<sum<<" expect "<<expect<<" relative diff "<<(sum-expect)/expect<<std::endl;
    GRID_ASSERT(fabs(sum-expect) < 1.0e-10*expect);
  }

  ///////////////////////////////////////////////////////////
  // Grid's neighbour table for one slice, in file rows
  ///////////////////////////////////////////////////////////
  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);
  const int ent_Xp = 0;
  const int ent_Yp = 1;
  const int ent_Dp = 2;
  std::vector<int64_t> osite_of_row(n);
  std::map<int64_t,int> row_of_osite;
  for(int row=0;row<n;row++){
    Coordinate ocoor({0,0,0,0});
    int64_t os;
    if ( row < nc ) {
      ocoor[0] = row % L;
      ocoor[1] = (row/L) % L;
      ocoor[3] = row/(L*L);
      os = VertexGrid.oIndex(ocoor);
    } else {
      ocoor[3] = (row==nc) ? 0 : HemiPatches; // south pole, then north pole
      os = VertexGrid.PoleSiteForOcoor(ocoor);
    }
    GRID_ASSERT(row_of_osite.count(os)==0);
    osite_of_row[row] = os;
    row_of_osite[os]  = row;
  }
  std::vector<std::array<int,3> > nbr(nc); // forward neighbours Xp, Yp, Dp of each edge site
  for(int row=0;row<nc;row++){
    for(int leg=0;leg<3;leg++){
      const IcosahedralStencilEntry *SE = Support.NNvv.GetHostEntry(leg,osite_of_row[row]);
      GRID_ASSERT(SE->_permute==0);
      GRID_ASSERT(row_of_osite.count(SE->_offset)==1);
      nbr[row][leg] = row_of_osite[SE->_offset];
    }
  }
  std::vector<Vec3> pos(n);
  for(int row=0;row<n;row++){
    for(int i=0;i<3;i++){
      pos[row][i] = File.Position(row,i);
    }
    GRID_ASSERT(fabs(dot(pos[row],pos[row])-1.0) < 1.0e-12);
  }

  ///////////////////////////////////////////////////////////
  // Triangles: Grid triangle (z,k) has corners z, its Xp (k=0) or Yp (k=1) neighbour, and its Dp neighbour
  ///////////////////////////////////////////////////////////
  std::map<std::pair<int,int>,std::vector<Vec3> > duals; // dual points of the triangles on each link
  {
    RealD max_err = 0.0;
    for(int row=0;row<nc;row++){
      for(int k=0;k<2;k++){
	int a = row;
	int b = (k==0) ? nbr[row][ent_Xp] : nbr[row][ent_Yp];
	int c = nbr[row][ent_Dp];
	RealD area   = sphericalArea(pos[a],pos[b],pos[c]);
	RealD expect = File.atbare/(File.gsqR*area);
	RealD err    = fabs(File.BetaTriangle(row,k)-expect)/expect;
	if ( err > max_err ) {
	  max_err = err;
	}
	Vec3 p = dualPoint(pos[a],pos[b],pos[c]);
	duals[std::make_pair(std::min(a,b),std::max(a,b))].push_back(p);
	duals[std::make_pair(std::min(b,c),std::max(b,c))].push_back(p);
	duals[std::make_pair(std::min(a,c),std::max(a,c))].push_back(p);
      }
    }
    std::cout << GridLogMessage << " triangles   : "<<2*nc<<" weights against the area of Grid's triangle, worst relative error "<<max_err<<std::endl;
    GRID_ASSERT(max_err < 1.0e-10);
    GRID_ASSERT((int)duals.size()==3*nc); // 30 L^2 links
  }

  ///////////////////////////////////////////////////////////
  // Rectangles: Grid link (z,pol) joins z to its Xp, Yp or Dp neighbour
  ///////////////////////////////////////////////////////////
  {
    RealD max_err = 0.0;
    for(int row=0;row<nc;row++){
      for(int pol=0;pol<3;pol++){
	int a = row;
	int b = nbr[row][pol];
	std::vector<Vec3> &d = duals[std::make_pair(std::min(a,b),std::max(a,b))];
	GRID_ASSERT(d.size()==2); // every link lies in two triangles
	RealD kite   = sphericalArea(pos[a],pos[b],d[0]) + sphericalArea(pos[a],pos[b],d[1]);
	RealD length = acos(dot(pos[a],pos[b]));
	RealD expect = 2.0*kite/(File.atbare*File.gsqR*length*length);
	RealD err    = fabs(File.BetaRectangle(row,pol)-expect)/expect;
	if ( err > max_err ) {
	  max_err = err;
	}
      }
    }
    std::cout << GridLogMessage << " rectangles  : "<<3*nc<<" weights against Grid's link length and link area, worst relative error "<<max_err<<std::endl;
    GRID_ASSERT(max_err < 1.0e-10);
  }

  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "Test_S2xR_coupling_file needs Grid configured with HDF5: skipped" << std::endl;
  Grid_finalize();
}

#endif
