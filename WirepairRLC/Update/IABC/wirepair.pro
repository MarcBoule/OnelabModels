// How to run: open this file in Gmsh, press the Run button
Include "wirepair_common.pro";

// Constants
eps0  = 8.8541878188E-12;// ref permittivity (F/m)
mu0   = 1.25663706127E-6;// ref permeability (H/m)

// Simulation parameters
vIn   = 10.0;        // wire2 potential at z=0 (V)
vOut  = 9.9999;      // wire2 pot. at z=ell (V)
sigma = 1.0 / 1.7E-8;// conductivity (S/m)
epsRelInsul = 2.25;  // relative eps (unitless)
muRelCond   = 1.0;   // relative mu (unitless)

Group {
	VolCond   = #{100}; // conductor volume
	VolInsul  = #{101}; // insulator volume
	VolVacInt = #{102}; // interior vacuum
	VolExt1   = #{103}; // exterior smallest
	VolExt2   = #{104}; // exterior intermediate
	VolExt3   = #{105}; // exterior intermediate
	VolExt4   = #{106}; // exterior biggest
	SurLeft   = #{120}; // left boundary at x=0
	SurFront  = #{121}; // front plane at z=ell
	SurBack   = #{122}; // back plane at z=0
	SurExt    = #{123}; // exterior curved boundary
	VolNoCond = #{VolInsul, VolVacInt, VolExt1, VolExt2, VolExt3, VolExt4};
	VolAll    = #{VolCond, VolNoCond};
	SurDiricA = #{SurLeft, SurExt, SurFront, SurBack};
}

Function {
	mu[VolCond]   = mu0 * muRelCond;
	mu[#{VolInsul,VolVacInt}] = mu0;
	mu[VolExt1]   = 0.736225 * mu0;
	mu[VolExt2]   = 3.41246 * mu0;
	mu[VolExt3]   = 0.115694 * mu0;
	mu[VolExt4]   = 23.4290 * mu0;
	eps[VolInsul] = eps0 * epsRelInsul; 
	eps[#{VolCond,VolVacInt}] = eps0;
	eps[VolExt1] = 0.736225 * eps0;
	eps[VolExt2] = 3.41246 * eps0;
	eps[VolExt3] = 0.115694 * eps0;
	eps[VolExt4] = 23.4290 * eps0;
}

Constraint {
	{ Name CstVn; Case {
		{ Region SurLeft; Value 0; }
		{ Region VolCond; Value vIn; }
	}} // Neumann Vn: y=0, front, back, ext
	{ Name CstVc; Case {
		{ Region SurBack; Value vIn; }
		{ Region SurFront; Value vOut; }
	}} // Neumann Vc: lateral conductor face
		{ Name CstA;  Case {
		{ Region SurDiricA; Value 0; }
	}} // Neumann A: y=0
		{ Name CstGaugeA; Case { 
		{ Region VolAll; SubRegion SurDiricA; Value 0; }
	}}
}

FunctionSpace {
	{ Name HgradVn; Type Form0; // V nonconductor
		BasisFunction {
			{ Name snn; NameOfCoef vnn; Function BF_H1Legendre; Order 2;
				Support VolNoCond; }
		}
		Constraint {
			{ NameOfCoef vnn; NameOfConstraint CstVn; }
		}
	}
	{ Name HgradVc; Type Form0; // V conductor
		BasisFunction {
			{ Name snc; NameOfCoef vnc; Function BF_H1Legendre; Order 2;
				Support VolCond; }
		}
		Constraint {
			{ NameOfCoef vnc; NameOfConstraint CstVc; }
		}
	}
	{ Name HcurlA; Type Form1; // A all
		BasisFunction {
			{ Name se;  NameOfCoef ae; Function BF_HcurlLegendreNoGrad; Order 2;
				Support VolAll; }
		}
		Constraint {
			{ NameOfCoef ae; NameOfConstraint CstA; }
			{ NameOfCoef ae; EntityType EdgesOfTreeIn; 
				EntitySubType StartingOn; NameOfConstraint CstGaugeA; }
		}
	}
}

Integration {
	{ Name I1; Case {{ Type Gauss; Case {
		{ GeoElement Tetrahedron2; NumberOfPoints 5; } // degree 3
	}}}}
}

Formulation {
	{ Name FrmVn; Type FemEquation; // V nonconductor
		Quantity {
			{ Name vn; Type Local; NameOfSpace HgradVn; }
		}
		Equation {// Electrostatics (Dirichlet source)
			Integral { [ eps[] * Dof{d vn}, {d vn} ]; 
			In VolNoCond; Integration I1; }
		}
	} 
	{ Name FrmVc; Type FemEquation; // V conductor
		Quantity {
			{ Name vc; Type Local; NameOfSpace HgradVc; }
		}
		Equation {// Electrokinetics (Dirichlet source)
			Integral { [ sigma * Dof{d vc}, {d vc} ]; 
			In VolCond; Integration I1; }
		}
	} 
	{ Name FrmA; Type FemEquation; // A all
		Quantity {// vn not used, for post-process only
			{ Name vn; Type Local; NameOfSpace HgradVn; }
			{ Name vc; Type Local; NameOfSpace HgradVc; }
			{ Name a;  Type Local; NameOfSpace HcurlA; }
		}
		Equation {// Magnetostatics (J=sigma*E source)
			Integral { [ 1 / mu[] * Dof{d a}, {d a} ];
			In VolAll; Integration I1; }
			Integral { [ sigma * {d vc}, {a} ];
			In VolCond; Integration I1; }
		}
	}
}

Resolution {
	{ Name ResAll;
		System {
			{ Name SVn; NameOfFormulation FrmVn; }
			{ Name SVc; NameOfFormulation FrmVc; }
			{ Name SA;  NameOfFormulation FrmA; }
		}
		Operation {
			Generate[SVn]; Solve[SVn]; SaveSolution[SVn];
			Generate[SVc]; Solve[SVc]; SaveSolution[SVc];
			Generate[SA];  Solve[SA];  SaveSolution[SA];
		}
	}
} 

PostProcessing {
	{ Name PostRLC; NameOfFormulation FrmA;
		Quantity {
			{ Name Pc; Value {Integral {
				[ 4 * sigma * SquNorm[-{d vc}] ];
				In VolCond; Integration I1; }}
			}
			{ Name Wb; Value {Integral {
				[ 4 / (2*mu[]) * SquNorm[{d a}] ];
				In VolAll; Integration I1; }}
			}
			{ Name We; Value {Integral {
				[ 4 * (eps[]/2) * SquNorm[-{d vn}] ];
				In VolNoCond; Integration I1; }}
			}
			{ Name VolC; Value {Integral {
				[ 4 * 1 ];
				In VolCond; Integration I1; }}
			}
		}
	}
}

PostOperation {
	{ Name PostRLC; NameOfPostProcessing PostRLC; 
		Format Table;
		Operation {
			Print[ Pc, OnGlobal, StoreInVariable $Pc ];
			Print[ Wb, OnGlobal, StoreInVariable $Wb ];     
			Print[ We, OnGlobal, StoreInVariable $We ];
			Print[{hasDefect, epsRelInsul}, Format "hasDefect=%g, epsRelInsul=%g :", File > "output.txt"];    
			Print[ {$I = $Pc / (2*(vIn-vOut))}, Format "I = %.10g [A]", File > "output.txt" ];
			Print[ {2*(vIn-vOut) / ($I*ell) *10^3}, Format "R = %.10g [mOhm/m]", File > "output.txt" ];
			Print[ {2*$Wb / ($I^2*ell) *10^9}, Format "L = %.10g [nH/m]", File > "output.txt" ];
			Print[ {2*$We / (4*vIn^2*ell) *10^12}, Format "C = %.10g [pF/m]", File > "output.txt" ];
			Print[ VolC, OnGlobal, StoreInVariable $Vol ];
			Print[ {$Vol *10^9}, Format "Vol = %.10g [mm^3]", File > "output.txt" ];
		}
	} 
}

// Extra post

PostProcessing {
	{ Name Fields; NameOfFormulation FrmA;
		Quantity {
			{ Name Vn; Value {Term {
				[ {vn} ]; In VolNoCond; }}
			}
			{ Name En; Value {Term {
				[ -{d vn} ]; In VolNoCond; }}
			}
			{ Name B; Value {Term {
				[ {d a} ]; In VolAll; }}
			}
		}
	}
}

PostOperation { 
	{ Name Fields; NameOfPostProcessing Fields; 
		Operation {
			Print[ Vn, OnElementsOf VolNoCond, File "wirepair_Vn.pos" ];
			Print[ En, OnElementsOf VolNoCond, File "wirepair_En.pos" ];
			Print[ En, OnLine {{0,0,ell/2}{rb,0,ell/2}} {1000}, Format TimeTable, File "wirepair_En.txt" ];
			Print[ B, OnElementsOf VolAll, File "wirepair_B.pos" ];
			Print[ B, OnLine {{0,0,ell/2}{rb,0,ell/2}} {1000}, Format TimeTable, File "wirepair_B.txt" ];
		}
	}
}
