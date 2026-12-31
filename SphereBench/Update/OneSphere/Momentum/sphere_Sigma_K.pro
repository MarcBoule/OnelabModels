// How to run: see main.pro

// Spinning uniformly surface-charged nonconducting full sphere
// epsilon_r = mu_r = 1 for mag and momentum (or else there will be spinning bound charges and currents)


Group { 
}


Function {
	v[] = Cross[ omega*u[], r[] ];
	K[] = sigma_f * v[];

	If (iabc == 1) 
		Call EpsIabcDiriScal;
		Call MuIabcDiriVectAndNeumScal;
	EndIf
	
	eps[All] = eps0; // All that are unassigned
	mu[All]  = mu0; // All that are unassigned

	// Exact results (for post analysis):
	We[] = 2*Pi  * rs^3 * sigma_f^2           / eps0; 
	Wb[] = 4*Pi  * rs^5 * sigma_f^2 * omega^2 * (mu0/9); 
	Lc[] = 8*Pi  * rs^5 * sigma_f^2 * omega   * (mu0/9);
}


Constraint {
	{ Name CstV; Case { // Neumann: any SurXZ, SurYZ or SurExt not in SurDiriV
		{ Region SurDiriV; Value 0; }
	}}
	{ Name CstAout; Case { // Neumann: any SurXZ or SurYZ not in SurDiriA
		{ Region SurDiriA; Value 0; }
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
				Support #{VolAll,SurSphere}; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstV; }
		}
	}
	{ Name HcurlA; Type Form1; // magnetic vector potential
		BasisFunction {
			{ Name se; NameOfCoef ae; Function BF_HcurlLegendreNoGrad; Order 2;
				Support #{VolAll,SurSphere}; }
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
			Integral{ [ -sigma_f, {v}]; // this works because when we add the weak equations for each region considered separately (VolSphere and VolExSphere), which are separated by SurSphere, we can consider SurSphere as a Neumann term for each side; when added, the two Neumann terms on SurSphere end up representing precisely the matching condition "n dot (D1-D2) = sigma"
			In SurSphere; Jacobian J1; Integration I1; }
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
			Integral { [ -K[], {a} ]; // this works because when we add the weak equations for each region considered separately (VolSphere and VolExSphere), which are separated by SurSphere, we can consider SurSphere as a Neumann term for each side; when added, the two Neumann terms on SurSphere end up representing precisely the matching condition "n x (H1-H2) = K"
			In SurSphere; Jacobian J1; Integration I1; }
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
			{ Name E; Value {Term {
				[ -{d v} ]; In VolAll; Jacobian J1; }}
			}
			{ Name B; Value {Term {
				[ {d a} ]; In VolAll; Jacobian J1; }}
			}

			{ Name We; Value {Integral { 
				[ coef*(eps[]/2) * SquNorm[-{d v}] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name We2; Value {Integral { 
				[ coef/2 * sigma_f * {v} ]; // free charge density for linear dielectrics (Griffiths 5ed p.198)
				In SurSphere; Jacobian J1; Integration I1; }}
			}
			{ Name Wb; Value {Integral { 
				[ coef/(2*mu[]) * SquNorm[{d a}] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wb2; Value {Integral { 
				[ coef/2 * K[] * {a} ]; 
				In SurSphere; Jacobian J1; Integration I1; }}
			}
			{ Name Lc; Value {Integral { // needs iabc=0
				[ coef*Cross[ tr[], eps0*Cross[-{d v},{d a}] ] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Lc2; Value {Integral {
				[ coef*Cross[ r[], sigma_f * {a} ] ]; // needs Coulomb gauging when sigma_f not uniform; assumes sigma=sigma_free; Lagrange mult or mixed  formulation not needed since vecA happens to be parallel to surface, so we can use vecA directly in surface integral
				In SurSphere; Jacobian J1; Integration I1; }}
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
			// Print[ V, OnElementsOf VolExSphere, File "sphere_V.pos" ];
			// Print[ V, OnLine {{rs,1e-6,0}{rb,1e-6,0}} {1000}, 
			// Format TimeTable, File "sphere_Vs.txt" ];
			// Print[ E, OnElementsOf VolAll, File "sphere_E.pos" ];
			// Print[ Bout, OnElementsOf VolExSphere, File "sphere_Bout.pos" ];    
			// Print[ B,  OnElementsOf VolAll,   File "sphere_B.pos" ];    
		}
	}
}
