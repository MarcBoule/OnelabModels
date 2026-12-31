// How to run: see main.pro

// Spinning uniformly volume-charged nonconducting full sphere
// epsilon_r = mu_r = 1 for mag and momentum (or else there will be spinning bound charges and currents)


Group {
}


Function {
	v[] = Cross[ omega*u[], r[] ];
	J[] = rho_f * v[];

	If (iabc == 1) 
		Call EpsIabcDiriScal;
		Call MuIabcDiriVectAndNeumScal;
	EndIf

	eps[All] = eps0; // All that are unassigned
	mu[All]  = mu0; // All that are unassigned

	// Exact results (for post analysis):
	We[] = 4*Pi  * rs^5 * rho_f^2           / (15*eps0);
	Wb[] = 8*Pi  * rs^7 * rho_f^2 * omega^2 * (mu0/315);
	Lc[] = 16*Pi * rs^7 * rho_f^2 * omega   * (mu0/315);
}


Constraint {
	{ Name CstV; Case { // Neumann: any SurXZ, SurYZ or SurExt not in SurDiriV
		{ Region SurDiriV; Value 0; }
	}}
	{ Name CstA; Case { // Neumann: any SurXZ or SurYZ not in SurDiriA
		{ Region SurDiriA; Value 0; }
	}} 
	{ Name CstGaugeA; Case {
		{ Region VolAll; SubRegion SurDiriA; Value 0; }
	}}
}


FunctionSpace {
	{ Name HgradV; Type Form0; // electric scalar potential
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order 2;
				Support VolAll; }
		}  
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstV; }
		}
	}
	{ Name HcurlA; Type Form1; // magnetic vector potential
		BasisFunction {
			{ Name se; NameOfCoef ae; Function BF_HcurlLegendreNoGrad; Order 2;
				Support VolAll; }
		}
		Constraint {
			{ NameOfCoef ae; NameOfConstraint CstA; }
			{ NameOfCoef ae; EntityType EdgesOfTreeIn; 
				EntitySubType StartingOn; NameOfConstraint CstGaugeA; }
		}
	}
}


Formulation {
	{ Name FrmV; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
		}
		Equation {
			Integral { [ eps[] * Dof{d v}, {d v} ]; 
			In VolAll; Jacobian J1; Integration I1; }
			Integral { [ -rho_f, {v} ]; 
			In VolSphere; Jacobian J1; Integration I1; }
		}
	} 
	{ Name FrmA; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
			{ Name a; Type Local; NameOfSpace HcurlA; }
		}
		Equation {
			Integral { [ 1 / mu[] * Dof{d a}, {d a} ];
			In VolAll; Jacobian J1; Integration I1; }
			Integral { [ -J[], {a} ];
			In VolSphere; Jacobian J1; Integration I1; }
		}
	} 
}


Resolution {
	{ Name ResMain;
		System {
			{ Name SV; NameOfFormulation FrmV; }
			{ Name SA; NameOfFormulation FrmA; }
		}
		Operation {
			Generate[SV]; Solve[SV]; SaveSolution[SV];
			Generate[SA]; Solve[SA]; SaveSolution[SA];
		}
	}
}


PostProcessing {
	{ Name PostMain; NameOfFormulation FrmA;
		Quantity {
			{ Name V; Value {Term {
				[ {v} ]; In VolSphere; Jacobian J1; }}
			}
			// { Name J; Value {Term {
				// [ J[] ]; In VolSphere; Jacobian J1; }}
			// }
			{ Name E; Value {Term {
				[ -{d v} ]; In VolAll; Jacobian J1; }}
			}
			{ Name B; Value {Term {
				[ Norm[{d a}] ]; In VolAll; Jacobian J1; }}
			}
			{ Name H; Value {Term {
				[ {d a}/mu[] ]; In VolAll; Jacobian J1; }}
			}

			{ Name We; Value {Integral { 
				[ coef*(eps[]/2) * SquNorm[-{d v}] ]; 
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name We2; Value {Integral { 
				[ coef/2 * rho_f * {v} ]; // rho_f for linear dielectrics (Griffiths 5ed p.198)
				In VolSphere; Jacobian J1; Integration I1; }}
			}

			{ Name Wb; Value {Integral { 
				[ coef/(2*mu[]) * SquNorm[{d a}] ]; 
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wb2; Value {Integral {
				[ coef/2 * J[] * {a} ]; 
				In VolSphere; Jacobian J1; Integration I1; }}
			}

			{ Name Lc; Value {Integral { // needs iabc=0
				[ coef*Cross[ tr[], eps0*Cross[-{d v},{d a}] ] ]; 
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Lc2; Value {Integral {
				[ coef*Cross[ r[], rho_f * {a} ] ]; // needs Coulomb gauging when rho_f not uniform; assumes rho=rho_free
				In VolSphere; Jacobian J1; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing PostMain; 
		Format Table;
		Operation {
			Print[{prob, quarters, axis, iabc, epsR, muR}, Format "Prob=%g, Quarters=%g, Axis=%g, IABC=%g, epsR=%g, muR=%g:", File > "output.txt"]; 

			Print[ We, OnGlobal, StoreInVariable $We ];
			Print[ {$We, We[], ($We-We[])/We[]*10^6}, Format 
			" We  = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			Print[ We2, OnGlobal, StoreInVariable $We2 ];
			Print[ {$We2, We[], ($We2-We[])/We[]*10^6}, Format
			" We2 = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
	
			Print[ Wb, OnGlobal, StoreInVariable $Wb ];
			Print[ {$Wb, Wb[], ($Wb-Wb[])/Wb[]*10^6}, Format 
			" Wb  = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			Print[ Wb2, OnGlobal, StoreInVariable $Wb2 ];
			Print[ {$Wb2, Wb[], ($Wb2-Wb[])/Wb[]*10^6}, Format 
			" Wb2 = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			If (iabc == 0)
				Print[ Lc, OnGlobal, StoreInVariable $Lc ]; 
				Print[ {CompY[$Lc], Lc[], (CompY[$Lc]-Lc[])/Lc[]*10^6}, Format 
				" LcY = %.8g [kg*m^2/s] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			Else
				Echo[ " LcY = [needs iabc = 0]", File > "output.txt" ];
			EndIf

			Print[ Lc2, OnGlobal, StoreInVariable $Lc2 ];
			Print[ {CompY[$Lc2], Lc[], (CompY[$Lc2]-Lc[])/Lc[]*10^6}, Format 
			" LcY2 = %.8g [kg*m^2/s] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			
		}
	} 
	{ Name PostFields; NameOfPostProcessing PostMain; 
		Operation {
			// Print[ V, OnElementsOf VolSphere, File "sphere_V.pos" ];
			// Print[ J, OnElementsOf VolSphere, File "sphere_J.pos" ];
			// Print[ E, OnElementsOf VolAll, File "sphere_E.pos" ];
			// Print[ B, OnElementsOf VolAll, File "sphere_B.pos", Smoothing ];    
			// Print[ B, OnLine {{0,0,0}{rb,0,0}} {1000},
			// Format TimeTable, File "sphere_B.txt" ];
			// Print[ H, OnLine {{0,0,0}{rb,0,0}} {1000},
			// Format TimeTable, File "sphere_H.txt" ];
		}
	}
}
