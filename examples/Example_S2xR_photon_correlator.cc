/*************************************************************************************

    Grid physics library, www.github.com/paboyle/Grid 

    Source file: ./examples/Example_S2xR_photon_correlator.cc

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
#include <Grid/Grid.h>
#include <Grid/qcd/action/gauge/NonCompactU1S2xRGaugeAction.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

////////////////////////////////////////////////////////////////////////////////////////
// Free photon current correlator on S2 x R without Monte Carlo (arXiv:2510.03085, Sec. V.B)
//
//   G_lat(t) = (1/g^2) < J(t) J(0) > ,  J = Theta_f / A_f  for one triangle f
//
// The non-compact action is Gaussian, S = (1/2) theta M theta, so
//   < Theta_f(t) Theta_f(0) > = grad Theta_f(t) . M^-1 . grad Theta_f(0)
// with M^-1 the inverse on the complement of the zero modes (gauge orbits and the Polyakov
// mode). The gradient of a gauge invariant angle is orthogonal to the zero modes, so conjugate
// gradient from a zero guess gives that inverse. The triangle area is not needed separately:
// 1/A_f = g^2 R beta_f / a_t with beta_f the triangle weight (R = 1).
//
// Continuum (their eq. V.14), with the images of a flat direction of length T:
//   G(t) = (1/8 pi) sum_{n>=1} sqrt(n(n+1)) (2n+1) ( e^{-E t} + e^{-E (T-t)} ) / ( 1 - e^{-E T} ) , E = sqrt(n(n+1))
//
// Lowest dimension, as in the paper's analysis (N. Matsumoto):
//   f(t) = acosh( G(t)/G(T/2) ) , Delta_eff(t) = -( f(t+a_t) - f(t) )/a_t ,
//   unweighted least squares fit of Delta_eff(t) = Delta_0 + A exp(-m_2 t) over FitMin <= t < FitMax.
//
// Usage: Example_S2xR_photon_correlator --grid L.L.Lt.10 [--ParameterFile file.xml]
// Without a coupling file the weights are the closed forms of the L = 1 icosahedron.
////////////////////////////////////////////////////////////////////////////////////////
struct PhotonCorrelatorParameters: Serializable {
  GRID_SERIALIZABLE_CLASS_MEMBERS(PhotonCorrelatorParameters,
				  std::string, CouplingFile,   // empty: closed form weights, L = 1 only
				  RealD, gsqR,                 // g^2 R
				  RealD, T,                    // length of the flat direction in units of R
				  Integer, SourceRow,          // sphere site x + L (y + L patch) of the source triangle
				  Integer, SourceTriangle,     // its type, 0 or 1
				  RealD, FitMin,               // fit window FitMin <= t < FitMax for the lowest dimension
				  RealD, FitMax,
				  RealD, Tolerance,
				  Integer, MaxIterations);

  PhotonCorrelatorParameters()
  {
    CouplingFile   = "";
    gsqR           = 0.05;
    T              = 12.0;
    SourceRow      = 0;
    SourceTriangle = 0;
    FitMin         = 4.0;
    FitMax         = 8.0;
    Tolerance      = 1.0e-14; // the effective dimension near the midpoint needs a tight solve
    MaxIterations  = 100000;
  }
};

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                Field;
typedef Gimpl::SphereGaugeField     SphereGaugeField;
typedef Gimpl::LinkField            LinkField;
typedef Gimpl::ComplexField         ComplexField;
typedef Gimpl::TriangleWeightField  TriangleWeightField;
typedef Gimpl::RectangleWeightField RectangleWeightField;

// The Hessian M of the action, acting on fields A = i theta: Op(i theta) = i M theta.
// Real symmetric and positive semi-definite on anti-Hermitian fields.
class HessianOperator : public LinearOperatorBase<Field> {
public:
  NonCompactU1S2xRGaugeAction<Gimpl> *Action;
  HessianOperator(NonCompactU1S2xRGaugeAction<Gimpl> *Action_) : Action(Action_)
  {
  }
  void Op(const Field &in, Field &out)
  {
    Action->deriv(in,out); // (i/2) M theta
    out = out*2.0;
  }
  void AdjOp(const Field &in, Field &out)
  {
    Op(in,out);
  }
  void HermOp(const Field &in, Field &out)
  {
    Op(in,out);
  }
  void HermOpAndNorm(const Field &in, Field &out,RealD &n1,RealD &n2)
  {
    Op(in,out);
    ComplexD dot = innerProduct(in,out);
    n1 = real(dot);
    n2 = norm2(out);
  }
  void OpDiag(const Field &in, Field &out)
  {
    GRID_ASSERT(0);
  }
  void OpDir(const Field &in, Field &out,int dir,int disp)
  {
    GRID_ASSERT(0);
  }
  void OpDirAll(const Field &in, std::vector<Field> &out)
  {
    GRID_ASSERT(0);
  }
};

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  PhotonCorrelatorParameters Params;
  if ( GridCmdOptionExists(argv,argv+argc,"--ParameterFile") ) {
    std::string file = GridCmdOptionPayload(argv,argv+argc,"--ParameterFile");
    XmlReader Reader(file);
    read(Reader,"PhotonCorrelator",Params);
  }
  std::cout << GridLogMessage << "Photon correlator parameters" << std::endl;
  std::cout << GridLogMessage << Params << std::endl;

  // SIMD lanes run in the flat direction only
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  const int L  = latt_size[0];
  const int Lt = latt_size[2];
  const RealD a_t = Params.T/Lt;

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);

  ///////////////////////////////////////////////////////////
  // Loop weights at this coupling and flat spacing
  //   beta_triangle  = a_t / ( g^2 R A_f )
  //   beta_rectangle = 2 A_link / ( g^2 R a_t l^2 )
  ///////////////////////////////////////////////////////////
  TriangleWeightField  TriW(&EdgeGrid);
  RectangleWeightField RectW(&EdgeGrid);
  if ( Params.CouplingFile.size() > 0 ) {
#ifdef HAVE_HDF5
    IcosahedralCouplingFile File;
    File.Read(Params.CouplingFile);
    File.FillTriangleWeights (TriW ,(a_t/Params.gsqR)/(File.atbare/File.gsqR));
    File.FillRectangleWeights(RectW,(File.atbare*File.gsqR)/(a_t*Params.gsqR));
#else
    std::cout << GridLogError << "A coupling file needs Grid configured with HDF5" << std::endl;
    GRID_ASSERT(0);
#endif
  } else {
    // The icosahedron: 20 equal triangles of area 4 pi/20, 30 equal links of length atan(2) and link area 4 pi/30
    GRID_ASSERT(L==1);
    RealD area   = 4.0*M_PI/20.0;
    RealD kite   = 4.0*M_PI/30.0;
    RealD length = atan(2.0);
    ComplexField w(&EdgeGrid);
    w = a_t/(Params.gsqR*area);
    for(int k=0;k<Gimpl::Ntriangle;k++){
      PokeIndex<LorentzIndex>(TriW,w,k);
    }
    w = 2.0*kite/(Params.gsqR*a_t*length*length);
    for(int k=0;k<Gimpl::Nsphere;k++){
      PokeIndex<LorentzIndex>(RectW,w,k);
    }
  }

  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);
  NonCompactU1S2xRGaugeAction<Gimpl> Action(1.0,&TriW,&RectW,&Support);

  ///////////////////////////////////////////////////////////
  // Source: i x gradient of the angle of the chosen triangle at t = 0.
  // An action with unit weight on that triangle alone has Hessian grad Theta_f grad Theta_f^T;
  // applied to a field with Theta_f = 1 it returns the gradient.
  ///////////////////////////////////////////////////////////
  const int row = Params.SourceRow;
  const int tri = Params.SourceTriangle;
  GRID_ASSERT((row>=0)&&(row<IcosahedralPatches*L*L));
  GRID_ASSERT((tri==0)||(tri==1));
  Coordinate source_site({row%L,(row/L)%L,0,row/(L*L)});

  TriangleWeightField::scalar_object wsite;
  peekSite(wsite,TriW,source_site);
  RealD beta_f = real(wsite(tri)()());
  std::cout << GridLogMessage << "Source triangle: sphere site "<<row<<" type "<<tri<<" weight "<<beta_f
	    << " area "<<a_t/(Params.gsqR*beta_f)<<" a_t "<<a_t<<std::endl;

  Field b(&VertexGrid);
  {
    TriangleWeightField  DeltaTri(&EdgeGrid);
    RectangleWeightField ZeroRect(&EdgeGrid);
    DeltaTri = Zero();
    ZeroRect = Zero();
    TriangleWeightField::scalar_object one;
    one = Zero();
    one(tri)()() = ComplexD(1.0,0.0);
    pokeSite(one,DeltaTri,source_site);
    NonCompactU1S2xRGaugeAction<Gimpl> Delta(1.0,&DeltaTri,&ZeroRect,&Support);
    HessianOperator DeltaOp(&Delta);

    // theta = 1 on the forward X (type 0) or Y (type 1) link of the site: Theta_f = 1
    Field X0(&VertexGrid);
    X0 = Zero();
    Field::scalar_object link;
    link = Zero();
    int mu = (tri==0) ? IcosahedronPatchX : IcosahedronPatchY;
    link(mu)()(0,0) = ComplexD(0.0,1.0);
    pokeSite(link,X0,source_site);
    DeltaOp.Op(X0,b);
  }
  std::cout << GridLogMessage << "Source norm2 "<<norm2(b)<<" (three links: expect 3)"<<std::endl;

  ///////////////////////////////////////////////////////////
  // Solve M chi = b
  ///////////////////////////////////////////////////////////
  HessianOperator M(&Action);
  Field chi(&VertexGrid);
  chi = Zero();
  ConjugateGradient<Field> CG(Params.Tolerance,Params.MaxIterations);
  CG(M,b,chi);

  ///////////////////////////////////////////////////////////
  // < Theta_f(t) Theta_f(0) > is the angle of the same triangle on the solution
  ///////////////////////////////////////////////////////////
  SphereGaugeField chis(&EdgeGrid);
  LinkField        chit(&VertexGrid);
  Gimpl::Split(chi,chis,chit);
  ComplexField ang0(&EdgeGrid);
  ComplexField ang1(&EdgeGrid);
  Support.ForwardTriangleAngles(chis,ang0,ang1);

  std::vector<RealD> G(Lt);
  for(int t=0;t<Lt;t++){
    Coordinate site = source_site;
    site[2] = t;
    ComplexField::scalar_object c;
    peekSite(c,(tri==0) ? ang0 : ang1,site);
    RealD thetatheta = real(c()()());
    G[t] = Params.gsqR*beta_f*beta_f*thetatheta/(a_t*a_t); // (1/g^2) (1/A_f^2) < Theta Theta >
  }

  auto Continuum = [&] (RealD t) {
    RealD sum = 0.0;
    for(int n=1;n<=2000;n++){
      RealD E = sqrt(1.0*n*(n+1));
      sum += E*(2*n+1)*(exp(-E*t)+exp(-E*(Params.T-t)))/(1.0-exp(-E*Params.T));
    }
    return sum/(8.0*M_PI);
  };

  std::cout << GridLogMessage << "Photon correlator: t  G_lat  G_continuum  ratio  effective energy" << std::endl;
  for(int t=1;t<=Lt/2;t++){
    RealD time = t*a_t;
    RealD cont = Continuum(time);
    // effective energy from the cosh form about the midpoint
    RealD eff = 0.0;
    if ( t < Lt/2 ) {
      RealD lo = 0.0;
      RealD hi = 100.0;
      RealD ratio = G[t]/G[t+1];
      for(int it=0;it<200;it++){
	RealD E = 0.5*(lo+hi);
	RealD r = cosh(E*(time-0.5*Params.T))/cosh(E*(time+a_t-0.5*Params.T));
	if ( r < ratio ) {
	  lo = E;
	} else {
	  hi = E;
	}
      }
      eff = 0.5*(lo+hi);
    }
    std::cout << GridLogMessage << "Photon correlator: "<<time<<" "<<G[t]<<" "<<cont<<" "<<G[t]/cont<<" "<<eff<<std::endl;
  }
  ///////////////////////////////////////////////////////////
  // Lowest dimension from the effective dimension about the midpoint
  ///////////////////////////////////////////////////////////
  {
    std::vector<RealD> tt;
    std::vector<RealD> eff;
    for(int t=1;t<Lt/2;t++){
      RealD time = t*a_t;
      if ( (time >= Params.FitMin-1.0e-12) && (time < Params.FitMax-1.0e-12) ) {
	RealD f0 = acosh(G[t]/G[Lt/2]);
	RealD f1 = acosh(G[t+1]/G[Lt/2]);
	tt.push_back(time);
	eff.push_back(-(f1-f0)/a_t);
      }
    }
    int N = tt.size();
    if ( N >= 4 ) {
      // for a given m_2 the fit is linear in Delta_0 and A
      auto ChiSquare = [&] (RealD m2,RealD &Delta0,RealD &A) {
	RealD s1  = N;
	RealD se  = 0.0;
	RealD see = 0.0;
	RealD sy  = 0.0;
	RealD sye = 0.0;
	for(int i=0;i<N;i++){
	  RealD e = exp(-m2*(tt[i]-tt[0]));
	  se  += e;
	  see += e*e;
	  sy  += eff[i];
	  sye += eff[i]*e;
	}
	RealD det = s1*see-se*se;
	Delta0 = (sy*see-sye*se)/det;
	A      = (s1*sye-se*sy)/det;
	RealD chi = 0.0;
	for(int i=0;i<N;i++){
	  RealD r = eff[i]-Delta0-A*exp(-m2*(tt[i]-tt[0]));
	  chi += r*r;
	}
	return chi;
      };
      RealD Delta0;
      RealD A;
      RealD best_m2  = 0.0;
      RealD best_chi = 1.0e300;
      for(RealD m2=0.02;m2<40.0;m2*=1.05){
	RealD chi = ChiSquare(m2,Delta0,A);
	if ( chi < best_chi ) {
	  best_chi = chi;
	  best_m2  = m2;
	}
      }
      RealD lo = best_m2/1.05;
      RealD hi = best_m2*1.05;
      for(int it=0;it<200;it++){
	RealD m1 = lo+(hi-lo)/3.0;
	RealD m3 = hi-(hi-lo)/3.0;
	if ( ChiSquare(m1,Delta0,A) < ChiSquare(m3,Delta0,A) ) {
	  hi = m3;
	} else {
	  lo = m1;
	}
      }
      best_m2  = 0.5*(lo+hi);
      best_chi = ChiSquare(best_m2,Delta0,A);
      std::cout << GridLogMessage << std::setprecision(10)
		<< "Lowest dimension: Delta_0 "<<Delta0<<" from "<<N<<" points "<<tt[0]<<" <= t <= "<<tt[N-1]
		<< " ; m_2 "<<best_m2<<" residual "<<sqrt(best_chi/N)<<std::endl;
    } else {
      std::cout << GridLogMessage << "Lowest dimension: fit window holds "<<N<<" points, no fit"<<std::endl;
    }
  }
  std::cout << GridLogMessage << "Lowest continuum level sqrt(2) = "<<sqrt(2.0)<<std::endl;

  Grid_finalize();
}
