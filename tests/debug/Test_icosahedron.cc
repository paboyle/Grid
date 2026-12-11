/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./tests/debug/Test_icosahedron.cc

    Copyright (C) 2015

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

using namespace std;
using namespace Grid;

// The loop, staple and double store kernels live in Grid/qcd/utils/IcosahedralSupport.h
typedef IcosahedralSUGimpl<Nc> IcosahedralGimpl;

// Squared deviation of a trace from its reference must vanish to rounding
static void checkSmall(std::string name,RealD err)
{
  std::cout << GridLogMessage << " " << name << " err " << err << std::endl;
  GRID_ASSERT(err < 1.0e-16*Nc*Nc*1.0e6);
}


int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);


  // Put SIMD all in time direction
  Coordinate latt_size = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout = GridDefaultMpi();

  std::cout << GridLogMessage << " mpi "<<mpi_layout<<std::endl;
  std::cout << GridLogMessage << " simd "<<simd_layout<<std::endl;
  std::cout << GridLogMessage << " latt "<<latt_size<<std::endl;
  GridCartesianCrossIcosahedron EdgeGrid(latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  std::cout << GridLogMessage << " Created edge grid "<<std::endl;
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  std::cout << GridLogMessage << " Created vertex grid "<<std::endl;
  typedef IcosahedralGimpl::ComplexField ComplexField;
  typedef IcosahedralGimpl::LinkField        GaugeLinkField;
  typedef IcosahedralGimpl::SphereGaugeField GaugeField;
  typedef IcosahedralGimpl::DoubledGaugeField DoubledGaugeField;
  GaugeLinkField Ut(&VertexGrid);
  GaugeField Umu(&EdgeGrid);
  ComplexField Phi(&VertexGrid);
  std::cout << GridLogMessage << " Created fields "<<std::endl;

  Phi = Zero();
  Umu = Zero();
  std::cout << GridLogMessage << " Zeroed fields "<<std::endl;

  Complex one (1.0);
  Phi = one;
  Umu = one;
  Ut  = one;
  
  std::cout << GridLogMessage << " V = "<<norm2(Phi)<<std::endl;
  std::cout << GridLogMessage << " Expect "<<latt_size[0]*latt_size[1]*latt_size[2]*10+2*latt_size[2]<<std::endl;
  
  std::cout << GridLogMessage << " E = "<<norm2(Umu)<<std::endl;
  std::cout << GridLogMessage << " Expect "<<latt_size[0]*latt_size[1]*latt_size[2]*10*4<<std::endl;

  //  std::cout << " Umu "<<Umu<<std::endl; // debugged, so comment out to reduce verbose
  //  std::cout << " Phi "<<Phi<<std::endl; // debugged, so comment out to reduce verbose
  LatticePole(Phi,South);
  //  std::cout << " Phi South Pole set\n"<<Phi<<std::endl; // debugged, so comment out to reduce verbose

  LatticePole(Phi,North);
  //  std::cout << " Phi North Pole set\n"<<Phi<<std::endl; // debugged, so comment out to reduce verbose

  for(int mu=0;mu<VertexGrid._ndimension;mu++){
    std::cout << GridLogMessage << " Calling lattice coordinate mu="<<mu<<std::endl;
    LatticeCoordinate(Phi,mu);
    //    std::cout << GridLogMessage << " Phi coor mu="<<mu<<"\n"<<Phi<<std::endl; // debugged, so comment out to reduce verbose
  }

  std::cout << GridLogMessage << "Creating face stencil"<<std::endl;
  IcosahedralSupport<IcosahedralGimpl> Support(&VertexGrid,&EdgeGrid);

  std::cout << GridLogMessage << " Calling Test Geometry "<<std::endl;
  Support.FaceStencil.TestGeometry();

  /////////////////////////////////////////////////////////////////////////
  // Flat direction orientation: the Tp and Tm stencil legs, with the lane rotation at
  // the wrap, must reach coordinate t+1 and t-1 on every site, poles included.
  /////////////////////////////////////////////////////////////////////////
  {
    const int tdim = 2;
    const int Lt   = latt_size[tdim];
    const int ent_Tp = 6;
    const int ent_Tm = 7;
    ComplexField tcoor(&VertexGrid);
    ComplexField tp(&VertexGrid);
    ComplexField tm(&VertexGrid);
    LatticeCoordinate(tcoor,tdim);
    {
      autoView(stencil_v,Support.NNvv,AcceleratorRead);
      autoView(t_v ,tcoor,AcceleratorRead);
      autoView(tp_v,tp,AcceleratorWriteDiscard);
      autoView(tm_v,tm,AcceleratorWriteDiscard);
      const int Nsimdm1 = vComplex::Nsimd()-1;
      accelerator_for(ss,VertexGrid.oSites(),vComplex::Nsimd(),{
	auto SE = stencil_v.GetEntry(ent_Tp,ss);
	auto fwd = coalescedReadRotate(t_v[SE->_offset](),SE->_permute ? 1 : 0);
	coalescedWrite(tp_v[ss](),fwd);
	SE = stencil_v.GetEntry(ent_Tm,ss);
	auto bwd = coalescedReadRotate(t_v[SE->_offset](),SE->_permute ? Nsimdm1 : 0);
	coalescedWrite(tm_v[ss](),bwd);
      });
    }
    // exp( 2 pi i (neighbour - t -+ 1)/Lt ) = 1 exactly when the neighbour is t +- 1 modulo Lt
    ComplexField unit(&VertexGrid);
    unit = 1.0;
    Complex phase(0.0,2.0*M_PI/Lt);
    ComplexField defect(&VertexGrid);
    defect = exp(phase*(tp - tcoor - unit)) - unit;
    RealD errp = norm2(defect);
    defect = exp(phase*(tm - tcoor + unit)) - unit;
    RealD errm = norm2(defect);
    // and the field is not constant: every time slice is populated
    RealD spread = norm2(tcoor);
    std::cout << GridLogMessage << " Flat direction: Tp defect "<<errp<<" Tm defect "<<errm<<" sum t^2 "<<spread<<std::endl;
    RealD expect_spread = 0.0;
    for(int t=0;t<Lt;t++){
      expect_spread += 1.0*t*t*(10*latt_size[0]*latt_size[1]+2);
    }
    GRID_ASSERT(fabs(spread-expect_spread) < 1.0e-9*(expect_spread+1.0));
    GRID_ASSERT(errp < 1.0e-20);
    GRID_ASSERT(errm < 1.0e-20);
  }


  Umu=one;
  ComplexField plaq1(&EdgeGrid);
  ComplexField plaq2(&EdgeGrid);
  ComplexField plaq3(&EdgeGrid);

  ComplexField plaq_ref(&EdgeGrid);
  plaq_ref=1.0*Nc; // trace of the unit loop

  Support.ForwardTriangles(Umu,plaq1,plaq2);
  std::cout << GridLogMessage << " plaq1 "<< norm2(plaq1)<<std::endl;
  std::cout << GridLogMessage << " plaq2 "<< norm2(plaq2)<<std::endl;

  checkSmall("plaq1",norm2(plaq1-plaq_ref));
  checkSmall("plaq2",norm2(plaq2-plaq_ref));

  // Random gauge xform
  std::vector<int> seeds({1,2,3,4});
  GridParallelRNG  vRNG(&EdgeGrid);   vRNG.SeedFixedIntegers(seeds);
  
  GaugeLinkField g(&VertexGrid);
  LatticeReal gr(&VertexGrid);
  ComplexField gc(&VertexGrid);
  //  gr = Zero();
  gaussian(vRNG,gr);
  Complex ci(0.0,1.0);
  gc = toComplex(gr);
  g=one;
  g = g * exp(ci*gc);
 
  std::cout << GridLogMessage << "****************************************"<<std::endl;
  std::cout << GridLogMessage << " Check plaquette is gauge invariant "<<std::endl;
  std::cout << GridLogMessage << "****************************************"<<std::endl;
  std::cout << GridLogMessage << " applying gauge transform"<<std::endl;
  Support.GaugeTransform    (g,Umu,Ut);
  std::cout << GridLogMessage << " applied gauge transform "<<std::endl;
  std::cout << GridLogMessage << " recalculating plaquette "<<std::endl;
  Support.ForwardTriangles(Umu,plaq1,plaq2);
  std::cout << GridLogMessage << " lower plaq1 "<< norm2(plaq1)<<std::endl;
  std::cout << GridLogMessage << " upper plaq2 "<< norm2(plaq2)<<std::endl;

  checkSmall("lower plaq1",norm2(plaq1-plaq_ref));
  checkSmall("upper plaq2",norm2(plaq2-plaq_ref));


  GaugeLinkField stapleXY(&EdgeGrid);
  GaugeLinkField stapleYX(&EdgeGrid);
  GaugeLinkField stapleXD(&EdgeGrid);
  GaugeLinkField stapleDX(&EdgeGrid);
  GaugeLinkField stapleYD(&EdgeGrid);
  GaugeLinkField stapleDY(&EdgeGrid);

  GaugeLinkField linkX(&EdgeGrid);
  GaugeLinkField linkY(&EdgeGrid);
  GaugeLinkField linkD(&EdgeGrid);
  std::cout << GridLogMessage << "****************************************"<<std::endl;
  std::cout << GridLogMessage << " Check triangular staples match plaquette "<<std::endl;
  std::cout << GridLogMessage << "****************************************"<<std::endl;

  Support.IcosahedralStaples(Umu,stapleXY,stapleYX,
			     stapleXD,stapleDX,
			     stapleYD,stapleDY);

  linkX = peekLorentz(Umu,IcosahedronPatchX);
  linkY = peekLorentz(Umu,IcosahedronPatchY);
  linkD = peekLorentz(Umu,IcosahedronPatchDiagonal);

  std::cout << GridLogMessage << " trace D*StapleXY "<<norm2(trace(linkD * stapleXY))<<std::endl;
  checkSmall("D*StapleXY",norm2(trace(linkD * stapleXY)-plaq_ref));

  std::cout << GridLogMessage << " trace D*StapleYX "<<norm2(trace(linkD * stapleYX))<<std::endl;
  checkSmall("D*StapleYX",norm2(trace(linkD * stapleYX)-plaq_ref));

  std::cout << GridLogMessage << " trace X*StapleYD "<<norm2(trace(linkX * stapleYD))<<std::endl;
  checkSmall("X*StapleYD",norm2(trace(linkX * stapleYD)-plaq_ref));
  std::cout << GridLogMessage << " trace X*StapleDY "<<norm2(trace(linkX * stapleDY))<<std::endl;
  checkSmall("X*StapleDY",norm2(trace(linkX * stapleDY)-plaq_ref));

  std::cout << GridLogMessage << " trace Y*StapleXD "<<norm2(trace(linkY * stapleXD))<<std::endl;
  checkSmall("Y*StapleXD",norm2(trace(linkY * stapleXD)-plaq_ref));
  std::cout << GridLogMessage << " trace Y*StapleDX "<<norm2(trace(linkY * stapleDX))<<std::endl;
  checkSmall("Y*StapleDX",norm2(trace(linkY * stapleDX)-plaq_ref));

  std::cout << GridLogMessage<< "Calling Laplacian" <<std::endl;
  LatticeColourVector in(&VertexGrid);
  LatticeColourVector out(&VertexGrid);
  LatticeColourVector gout(&VertexGrid);
  LatticeColourVector gin(&VertexGrid);
  gaussian(vRNG,in);
  Support.Laplacian(in,out);

  std::cout << GridLogMessage<< "Calling double storing gauge field" <<std::endl;
  DoubledGaugeField Uds(&VertexGrid);
  Support.DoubleStore(Umu,Ut,Uds);

  //  std::cout << " Umu "<<Umu<<std::endl;
  //  std::cout << " Ut  "<<Ut<<std::endl;
  //  std::cout << " Uds "<<Uds<<std::endl;
  Support.CovariantLaplacian(in,out,Uds);

  auto ip = innerProduct(out, in);
  std::cout << GridLogMessage<< "Applied covariant laplacian !" <<std::endl;
  /*
   * CovariantLaplacian testing -- check the laplacian is gauge invariant
   *
   * D[U_gt](gF) = g D[U] g^dag g F = g D[U] F
   */
  gout = g*out;
  gin  = g*in;

  Support.GaugeTransform(g,Umu,Ut);
  Support.DoubleStore(Umu,Ut,Uds);

  //  std::cout << " Umu "<<Umu<<std::endl;
  //  std::cout << " Ut  "<<Ut<<std::endl;
  //  std::cout << " Uds "<<Uds<<std::endl;
  
  Support.CovariantLaplacian(gin,out,Uds);
  std::cout << GridLogMessage<< "Applied gauge transformed covariant laplacian to transformed vector !" <<std::endl;
  auto ipgt = innerProduct(out, gin);

  std::cout <<GridLogMessage<< "Testing D[U_gt](gF) = g D[U] F : defect is "<<norm2(out-gout)<<std::endl;
  GRID_ASSERT(norm2(out-gout) < 1.0e-20*norm2(gout));
  //  out = out - gout;
  //  std::cout << out <<std::endl;

  ip = ip - ipgt;
  std::cout <<GridLogMessage<< "Testing F D[U](F) = (gF) D[U_gt] gF : defect is "<<ip<<std::endl;
  GRID_ASSERT(abs(ip) < 1.0e-10*abs(ipgt));

  /*
   * Temporal plaquettes
   */
  std::cout << GridLogMessage<< " Computing temporal plaquettes"<<std::endl;
  Support.TemporalPlaquette(Ut, Umu,plaq1,plaq2,plaq3);

  std::cout << GridLogMessage<<" Computed temporal plaquettes"<<std::endl;
  std::cout << GridLogMessage<<" XT plaq1 "<<norm2(plaq1)<<std::endl;
  std::cout << GridLogMessage<<" YT plaq2 "<<norm2(plaq2)<<std::endl;
  std::cout << GridLogMessage<<" DT plaq3 "<<norm2(plaq3)<<std::endl;

  checkSmall("XT plaq1",norm2(plaq1-plaq_ref));
  checkSmall("YT plaq2",norm2(plaq2-plaq_ref));
  checkSmall("DT plaq3",norm2(plaq3-plaq_ref));

  GaugeLinkField stapleX(&EdgeGrid);
  GaugeLinkField stapleY(&EdgeGrid);
  GaugeLinkField stapleD(&EdgeGrid);
  GaugeLinkField stapleT(&VertexGrid); // Note live on different Grids

  std::cout << GridLogMessage<<" Computing temporal staples"<<std::endl;

  Support.TemporalStaples(Ut,Umu,stapleX,stapleY,stapleD,stapleT);
  
  std::cout << GridLogMessage<<" Computed temporal staples"<<std::endl;

  linkX = peekLorentz(Umu,IcosahedronPatchX);
  linkY = peekLorentz(Umu,IcosahedronPatchY);
  linkD = peekLorentz(Umu,IcosahedronPatchDiagonal);

  std::cout << GridLogMessage <<"------------------------------------------------"<<std::endl;

  std::cout << GridLogMessage << " trace X*StapleX "<<norm2(trace(linkX * stapleX))<<std::endl;
  checkSmall("X*StapleX",norm2(trace(linkX * stapleX)-2.0*plaq_ref));

  std::cout << GridLogMessage << " trace Y*StapleY "<<norm2(trace(linkY * stapleY))<<std::endl;
  checkSmall("Y*StapleY",norm2(trace(linkY * stapleY)-2.0*plaq_ref));

  std::cout << GridLogMessage << " trace D*StapleD "<<norm2(trace(linkD * stapleD))<<std::endl;
  checkSmall("D*StapleD",norm2(trace(linkD * stapleD)-2.0*plaq_ref));

  std::cout << GridLogMessage <<"------------------------------------------------"<<std::endl;

  int L = latt_size[0];
  GRID_ASSERT(L == latt_size[1]);
  int T = latt_size[2];

  // Six rectangles on a flat link at a regular vertex, five at the twelve five-fold vertices
  double T_staple_norm = (10*(L*L-1)*T*36.0 + 12*T*25.0)*Nc*Nc;

  double tr = norm2(trace(Ut * stapleT));
  std::cout << GridLogMessage << " trace T*StapleT "<<tr<<std::endl;
  std::cout << GridLogMessage << " got " << tr<<" expect "<<T_staple_norm<<" diff "<<tr-T_staple_norm <<std::endl;
  GRID_ASSERT(fabs(tr-T_staple_norm) < 1.0e-10*T_staple_norm);
  
  
  std::cout << GridLogMessage << "ALL PASS" << std::endl;
  Grid_finalize();
}

