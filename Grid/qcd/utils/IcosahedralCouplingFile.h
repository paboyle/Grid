/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid

    Source file: ./Grid/qcd/utils/IcosahedralCouplingFile.h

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
#pragma once

////////////////////////////////////////////////////////////////////////////////////////
// Reader for the S2 x R coupling files (HDF5) and setters that place one S2 slice of
// coefficients into ordinary Grid fields on the icosahedral edge and vertex grids.
//
// File layout: one S2 slice in Grid's site order. With n = 10 L^2 + 2 and nc = 10 L^2,
// row = x + L (y + L patch) for the hypercuboid sites, then the south pole, then the north pole.
//
//   map/vertex          [n][4]   x, y, patch (-1 south pole, -2 north pole), index in the source mesh
//   map/position        [n][3]   unit vector of each site
//   fermion/kappa       [n][6]   sphere hop per leg Xp,Yp,Dp,Xm,Ym,Dm (0 on missing legs);
//                                at a pole legs 0..4 are the hemi-patches and leg 5 is missing
//   fermion/alpha       [n][6]   tangent angle of the link in the local frame
//   fermion/omega       [n][6]   spin connection angle, spin structure sign included
//   fermion/kappa_t     [n]      flat hop
//   fermion/h           [n]      Wilson diagonal coupling
//   fermion/mass_weight [n]      weight of the mass term
//   gauge/beta_triangle [nc][2]  triangle weights k=0,1 of each edge site
//   gauge/beta_rectangle[nc][3]  rectangle weights on links X,Y,D of each edge site
//
// Attributes: L, gsqR (g^2 R), atbare (a_t/R), a_s, geometry, normalisation, spacing.
//
// The reader uses the HDF5 C library only and is compiled when Grid is configured with HDF5.
// The slice setters need no HDF5.
////////////////////////////////////////////////////////////////////////////////////////

#include <Grid/qcd/action/gauge/IcosahedralGaugeImpl.h>

#ifdef HAVE_HDF5
#include <hdf5.h>
#endif

NAMESPACE_BEGIN(Grid);

////////////////////////////////////////////////////////////////////////////////////////
// One S2 slice in Grid site order, replicated along the flat directions.
//   Edge grid field   : 10 L^2 objects
//   Vertex grid field : 10 L^2 + 2 objects, the south pole then the north pole last
// The flat directions are dimensions 2 .. Nd-2 of the grid.
////////////////////////////////////////////////////////////////////////////////////////
template<class Field>
void SetSphereSlice(Field &F, const std::vector<typename Field::scalar_object> &slice)
{
  GridBase *grid = F.Grid();
  GRID_ASSERT(grid->isIcosahedral());
  const int Nd    = grid->Nd();
  const int nflat = Nd-3;
  const int L     = grid->GlobalDimensions()[0];
  GRID_ASSERT(grid->GlobalDimensions()[1]==L);
  const int nc    = IcosahedralPatches*L*L;
  const int n     = grid->isIcosahedralVertex() ? nc+2 : nc;
  GRID_ASSERT((int)slice.size()==n);

  int64_t flat_sites = 1;
  for(int d=0;d<nflat;d++){
    flat_sites *= grid->GlobalDimensions()[2+d];
  }
  for(int64_t f=0;f<flat_sites;f++){
    Coordinate orthog(nflat);
    int64_t rem = f;
    for(int d=0;d<nflat;d++){
      orthog[d] = rem % grid->GlobalDimensions()[2+d];
      rem       = rem / grid->GlobalDimensions()[2+d];
    }
    for(int row=0;row<nc;row++){
      Coordinate site(Nd);
      site[0] = row % L;
      site[1] = (row/L) % L;
      for(int d=0;d<nflat;d++){
	site[2+d] = orthog[d];
      }
      site[Nd-1] = row/(L*L);
      pokeSite(slice[row],F,site);
    }
    if ( grid->isIcosahedralVertex() ) {
      pokePole(slice[nc]  ,F,orthog,South);
      pokePole(slice[nc+1],F,orthog,North);
    }
  }
}
// The slice at flat coordinate "orthog"
template<class Field>
void GetSphereSlice(const Field &F, std::vector<typename Field::scalar_object> &slice, const Coordinate &orthog)
{
  GridBase *grid = F.Grid();
  GRID_ASSERT(grid->isIcosahedral());
  const int Nd    = grid->Nd();
  const int nflat = Nd-3;
  GRID_ASSERT((int)orthog.size()==nflat);
  const int L     = grid->GlobalDimensions()[0];
  const int nc    = IcosahedralPatches*L*L;
  const int n     = grid->isIcosahedralVertex() ? nc+2 : nc;
  slice.resize(n);
  for(int row=0;row<nc;row++){
    Coordinate site(Nd);
    site[0] = row % L;
    site[1] = (row/L) % L;
    for(int d=0;d<nflat;d++){
      site[2+d] = orthog[d];
    }
    site[Nd-1] = row/(L*L);
    peekSite(slice[row],F,site);
  }
  if ( grid->isIcosahedralVertex() ) {
    peekPole(slice[nc]  ,F,orthog,South);
    peekPole(slice[nc+1],F,orthog,North);
  }
}

////////////////////////////////////////////////////////////////////////////////////////
// The contents of a coupling file. Two dimensional data sets are stored row major.
////////////////////////////////////////////////////////////////////////////////////////
class IcosahedralCouplingFile {
public:
  static const int Nvertexcol   = 4;
  static const int Npositioncol = 3;
  static const int Nsphereleg   = 6;
  static const int Ntriangle    = 2;
  static const int Nrectangle   = 3;

  std::string path;
  int   L;
  RealD gsqR;
  RealD atbare;
  RealD a_s;
  std::string geometry;
  std::string normalisation;
  std::string spacing;

  std::vector<int>   vertex;         // [n][4]
  std::vector<RealD> position;       // [n][3]
  std::vector<RealD> kappa;          // [n][6]
  std::vector<RealD> alpha;          // [n][6]
  std::vector<RealD> omega;          // [n][6]
  std::vector<RealD> kappa_t;        // [n]
  std::vector<RealD> h;              // [n]
  std::vector<RealD> mass_weight;    // [n]
  std::vector<RealD> beta_triangle;  // [nc][2]
  std::vector<RealD> beta_rectangle; // [nc][3]

  IcosahedralCouplingFile() : L(0), gsqR(0.0), atbare(0.0), a_s(0.0)
  {
  }

  int Nvertex(void) const
  {
    return IcosahedralPatches*L*L+2;
  }
  int Nedge(void) const
  {
    return IcosahedralPatches*L*L;
  }
  RealD BetaTriangle(int row,int k) const
  {
    return beta_triangle[row*Ntriangle+k];
  }
  RealD BetaRectangle(int row,int pol) const
  {
    return beta_rectangle[row*Nrectangle+pol];
  }
  RealD Position(int row,int i) const
  {
    return position[row*Npositioncol+i];
  }

#ifdef HAVE_HDF5
private:
  static void Check(bool ok,const std::string &what)
  {
    if ( !ok ) {
      std::cout << GridLogError << "IcosahedralCouplingFile: HDF5 read failed: " << what << std::endl;
    }
    GRID_ASSERT(ok);
  }
  static int AttributeInt(hid_t file,const std::string &name)
  {
    hid_t a = H5Aopen(file,name.c_str(),H5P_DEFAULT);
    Check(a>=0,"attribute "+name);
    int v = 0;
    Check(H5Aread(a,H5T_NATIVE_INT,&v)>=0,"attribute "+name);
    H5Aclose(a);
    return v;
  }
  static RealD AttributeReal(hid_t file,const std::string &name)
  {
    hid_t a = H5Aopen(file,name.c_str(),H5P_DEFAULT);
    Check(a>=0,"attribute "+name);
    double v = 0.0;
    Check(H5Aread(a,H5T_NATIVE_DOUBLE,&v)>=0,"attribute "+name);
    H5Aclose(a);
    return v;
  }
  // Scalar string attribute, variable or fixed length
  static std::string AttributeString(hid_t file,const std::string &name)
  {
    hid_t a = H5Aopen(file,name.c_str(),H5P_DEFAULT);
    Check(a>=0,"attribute "+name);
    hid_t ftype = H5Aget_type(a);
    Check(H5Tget_class(ftype)==H5T_STRING,"attribute "+name+" is not a string");
    std::string v;
    if ( H5Tis_variable_str(ftype) > 0 ) {
      hid_t mtype = H5Tcopy(H5T_C_S1);
      H5Tset_size(mtype,H5T_VARIABLE);
      H5Tset_cset(mtype,H5Tget_cset(ftype));
      char *buf = nullptr;
      Check(H5Aread(a,mtype,&buf)>=0,"attribute "+name);
      if ( buf != nullptr ) {
	v = buf;
	H5free_memory(buf);
      }
      H5Tclose(mtype);
    } else {
      size_t len = H5Tget_size(ftype);
      std::vector<char> buf(len+1,'\0');
      Check(H5Aread(a,ftype,buf.data())>=0,"attribute "+name);
      v = std::string(buf.data());
    }
    H5Tclose(ftype);
    H5Aclose(a);
    return v;
  }
  // Data set of rank 1 or 2 with the expected shape, read row major
  template<class V>
  static void ReadDataset(hid_t file,const std::string &name,hid_t mtype,int rows,int cols,std::vector<V> &buf)
  {
    hid_t d = H5Dopen2(file,name.c_str(),H5P_DEFAULT);
    Check(d>=0,"dataset "+name);
    hid_t sp = H5Dget_space(d);
    int rank = H5Sget_simple_extent_ndims(sp);
    Check((rank==1)||(rank==2),"dataset "+name+" rank");
    hsize_t dims[2] = {1,1};
    H5Sget_simple_extent_dims(sp,dims,nullptr);
    Check((int)dims[0]==rows,"dataset "+name+" rows");
    Check((int)dims[1]==cols,"dataset "+name+" columns");
    buf.resize((size_t)rows*cols);
    Check(H5Dread(d,mtype,H5S_ALL,H5S_ALL,H5P_DEFAULT,buf.data())>=0,"dataset "+name);
    H5Sclose(sp);
    H5Dclose(d);
  }
public:
  void Read(const std::string &_path)
  {
    path = _path;
    hid_t f = H5Fopen(path.c_str(),H5F_ACC_RDONLY,H5P_DEFAULT);
    Check(f>=0,"open "+path);
    L             = AttributeInt (f,"L");
    gsqR          = AttributeReal(f,"gsqR");
    atbare        = AttributeReal(f,"atbare");
    a_s           = AttributeReal(f,"a_s");
    geometry      = AttributeString(f,"geometry");
    normalisation = AttributeString(f,"normalisation");
    spacing       = AttributeString(f,"spacing");
    int n  = Nvertex();
    int nc = Nedge();
    ReadDataset(f,"map/vertex"          ,H5T_NATIVE_INT   ,n ,Nvertexcol  ,vertex);
    ReadDataset(f,"map/position"        ,H5T_NATIVE_DOUBLE,n ,Npositioncol,position);
    ReadDataset(f,"fermion/kappa"       ,H5T_NATIVE_DOUBLE,n ,Nsphereleg  ,kappa);
    ReadDataset(f,"fermion/alpha"       ,H5T_NATIVE_DOUBLE,n ,Nsphereleg  ,alpha);
    ReadDataset(f,"fermion/omega"       ,H5T_NATIVE_DOUBLE,n ,Nsphereleg  ,omega);
    ReadDataset(f,"fermion/kappa_t"     ,H5T_NATIVE_DOUBLE,n ,1           ,kappa_t);
    ReadDataset(f,"fermion/h"           ,H5T_NATIVE_DOUBLE,n ,1           ,h);
    ReadDataset(f,"fermion/mass_weight" ,H5T_NATIVE_DOUBLE,n ,1           ,mass_weight);
    ReadDataset(f,"gauge/beta_triangle" ,H5T_NATIVE_DOUBLE,nc,Ntriangle   ,beta_triangle);
    ReadDataset(f,"gauge/beta_rectangle",H5T_NATIVE_DOUBLE,nc,Nrectangle  ,beta_rectangle);
    H5Fclose(f);
    CheckLayout();
    std::cout << GridLogMessage << "IcosahedralCouplingFile: " << path << std::endl;
    std::cout << GridLogMessage << "IcosahedralCouplingFile: L " << L << " gsqR " << gsqR << " atbare " << atbare << " a_s " << a_s
	      << " geometry " << geometry << " normalisation " << normalisation << " spacing " << spacing << std::endl;
  }
#endif

  ////////////////////////////////////////////////////////////////////////
  // The rows are in Grid site order with the poles last, and every gauge weight is positive
  ////////////////////////////////////////////////////////////////////////
  void CheckLayout(void) const
  {
    int n  = Nvertex();
    int nc = Nedge();
    GRID_ASSERT(L>0);
    GRID_ASSERT((int)vertex.size()==n*Nvertexcol);
    for(int row=0;row<nc;row++){
      int x     = vertex[row*Nvertexcol+0];
      int y     = vertex[row*Nvertexcol+1];
      int patch = vertex[row*Nvertexcol+2];
      GRID_ASSERT(patch>=0);
      GRID_ASSERT(row == x + L*(y + L*patch));
    }
    GRID_ASSERT(vertex[nc    *Nvertexcol+2]==-1); // south pole
    GRID_ASSERT(vertex[(nc+1)*Nvertexcol+2]==-2); // north pole
    for(size_t i=0;i<beta_triangle.size();i++){
      GRID_ASSERT(beta_triangle[i]>0.0);
    }
    for(size_t i=0;i<beta_rectangle.size();i++){
      GRID_ASSERT(beta_rectangle[i]>0.0);
    }
  }

  ////////////////////////////////////////////////////////////////////////
  // Gauge weights into edge grid fields, each multiplied by "scale".
  // The triangle weight is proportional to atbare/gsqR and the rectangle weight to
  // 1/(atbare gsqR), so one file per L serves every coupling and flat spacing.
  ////////////////////////////////////////////////////////////////////////
  template<class TriangleWeightField>
  void FillTriangleWeights(TriangleWeightField &W,RealD scale=1.0) const
  {
    typedef typename TriangleWeightField::scalar_object sobj;
    typedef typename TriangleWeightField::scalar_type   scalar_type;
    GRID_ASSERT(W.Grid()->GlobalDimensions()[0]==L);
    std::vector<sobj> slice(Nedge());
    for(int row=0;row<Nedge();row++){
      for(int k=0;k<Ntriangle;k++){
	slice[row](k)()() = scalar_type(scale*BetaTriangle(row,k));
      }
    }
    SetSphereSlice(W,slice);
  }
  template<class RectangleWeightField>
  void FillRectangleWeights(RectangleWeightField &W,RealD scale=1.0) const
  {
    typedef typename RectangleWeightField::scalar_object sobj;
    typedef typename RectangleWeightField::scalar_type   scalar_type;
    GRID_ASSERT(W.Grid()->GlobalDimensions()[0]==L);
    std::vector<sobj> slice(Nedge());
    for(int row=0;row<Nedge();row++){
      for(int pol=0;pol<Nrectangle;pol++){
	slice[row](pol)()() = scalar_type(scale*BetaRectangle(row,pol));
      }
    }
    SetSphereSlice(W,slice);
  }

  ////////////////////////////////////////////////////////////////////////
  // Fermion couplings into vertex grid fields, with Nleg = 6 + 2 legs per site:
  //   legs 0..5 : Xp,Yp,Dp,Xm,Ym,Dm (at a pole 0..4 are the hemi-patches and 5 is missing)
  //   legs 6,7  : flat direction forward and backward
  //
  //   Kappa     : sphere hop on legs 0..5 (0 on a missing leg), flat hop kappa_t on legs 6,7
  //   Tangent   : exp(i alpha) on sphere legs; 0 on flat and missing legs
  //   SpinPhase : exp(i omega/2) on sphere legs; 1 on flat and missing legs
  //   H         : Wilson diagonal coupling per site
  //   MassWeight: weight of the mass term per site
  //
  // Convention (N. Matsumoto's production code), four component spinors:
  //   hop x -> y : -(kappa/2) (1 - cos(alpha) gamma_X - sin(alpha) gamma_Y) Omega U ,
  //   Omega = cos(omega/2) - sin(omega/2) gamma_X gamma_Y
  ////////////////////////////////////////////////////////////////////////
  template<class LegField,class SiteField>
  void FillFermionFields(LegField &Kappa,LegField &Tangent,LegField &SpinPhase,SiteField &H,SiteField &MassWeight) const
  {
    typedef typename LegField::scalar_object  legobj;
    typedef typename SiteField::scalar_object siteobj;
    typedef typename LegField::scalar_type    scalar_type;
    const int Nleg = Nsphereleg+2;
    GRID_ASSERT(Kappa.Grid()->GlobalDimensions()[0]==L);
    GRID_ASSERT(Kappa.Grid()->isIcosahedralVertex());
    GRID_ASSERT(sizeof(legobj)==Nleg*sizeof(scalar_type));
    int n = Nvertex();
    std::vector<legobj>  kap(n);
    std::vector<legobj>  tan(n);
    std::vector<legobj>  sph(n);
    std::vector<siteobj> hh(n);
    std::vector<siteobj> mw(n);
    for(int row=0;row<n;row++){
      for(int leg=0;leg<Nleg;leg++){
	if ( leg < Nsphereleg ) {
	  RealD k = kappa[row*Nsphereleg+leg];
	  bool missing = (k==0.0);
	  kap[row](leg)()() = scalar_type(k);
	  if ( missing ) {
	    tan[row](leg)()() = scalar_type(0.0);
	    sph[row](leg)()() = scalar_type(1.0);
	  } else {
	    RealD a = alpha[row*Nsphereleg+leg];
	    RealD w = omega[row*Nsphereleg+leg];
	    tan[row](leg)()() = scalar_type(cos(a),sin(a));
	    sph[row](leg)()() = scalar_type(cos(0.5*w),sin(0.5*w));
	  }
	} else {
	  kap[row](leg)()() = scalar_type(kappa_t[row]);
	  tan[row](leg)()() = scalar_type(0.0);
	  sph[row](leg)()() = scalar_type(1.0);
	}
      }
      hh[row]()()() = scalar_type(h[row]);
      mw[row]()()() = scalar_type(mass_weight[row]);
    }
    SetSphereSlice(Kappa,kap);
    SetSphereSlice(Tangent,tan);
    SetSphereSlice(SpinPhase,sph);
    SetSphereSlice(H,hh);
    SetSphereSlice(MassWeight,mw);
  }
};

NAMESPACE_END(Grid);
