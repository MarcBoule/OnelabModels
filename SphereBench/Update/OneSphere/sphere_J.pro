// How to run: see main.pro

// Spinning uniformly volume-charged nonconducting full sphere
// epsilon_r = mu_r = 1 (or else there will be spinning bound charges and currents)


Group {
	SurCoul = #{SurSphere,SurDiriA};
	VolExt3Shell = ElementsOf[ VolExt3, OnNegativeSideOf SurExt ];
	VolCoul = #{VolSphere,VolExt3Shell}; // don't Coulomb gauge everything since slow
	
	If (bound == BOUND_ABC)
		SurDiriA -= #{SurExt};
	EndIf
}


Function {
	v[] = Cross[ omega*u[], r[] ];
	J[] = rho_f * v[];

	If (bound == BOUND_IABC) 
		Call MuIabcDiriVectAndNeumScal;
	EndIf
	mu[All]  = mu0; // All that are unassigned

	// Exact results (for post analysis):
	Bex[VolSphere] = mu0*rho_f*( (rs^2/(3*nr[]^2)-1/5)*(omega*u[]*r[])*r[] - 
						         (rs^2/(3*nr[]^2)-2/5)*Cross[Cross[ omega*u[], r[] ],r[]] );
	Bex[All] = mu0*rho_f*omega*rs^5/(15*nr[]^3)*( 3/nr[]^2*(u[]*r[])*r[] - u[] );
	Wb[] = 8*Pi  * rs^7 * rho_f^2 * omega^2 * (mu0/315);
}


Constraint {
	{ Name CstA; Case { // Neumann: any SurXZ or SurYZ not in SurDiriA
		{ Region SurDiriA; Value 0; }
	}} 
	{ Name CstGaugeA; Case {
		{ Region VolAll; SubRegion SurDiriA; Value 0; }
	}}
	// Boundary condition for the Coulomb gauge multiplier "xi" (only used when
	// "bound == BOUND_ABC"):
	{ Name xi_Mag; Case {
		{ Region SurCoul; Value 0; }
	}}
}


FunctionSpace {
	{ Name HcurlA; Type Form1; // magnetic vector potential
		BasisFunction {
			{ Name se; NameOfCoef ae; Function BF_HcurlLegendreNoGrad; Order 2; 
				Support #{VolAll,SurExt}; }
		}
		Constraint {
			{ NameOfCoef ae; NameOfConstraint CstA; }
			If (bound != BOUND_ABC)
				{ NameOfCoef ae; EntityType EdgesOfTreeIn; 
					EntitySubType StartingOn; NameOfConstraint CstGaugeA; }
			EndIf
		}
	}
	// Scalar Lagrange multiplier "xi" in H1_0 to enforce Coulomb gauge constraint
	{ Name H1_xi_Mag; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef xin; Function BF_H1Legendre; Order 2;
				Support VolCoul; }
		}
		Constraint {
			{ NameOfCoef xin; NameOfConstraint xi_Mag; }
		}
	}
}


Formulation {
	{ Name FrmA; Type FemEquation;
		Quantity {
			{ Name a; Type Local; NameOfSpace HcurlA; }
			{ Name xi; Type Local; NameOfSpace H1_xi_Mag; }
		}
		Equation {
			Integral { [ 1 / mu[] * Dof{d a}, {d a} ];
			In VolAll; Jacobian J1; Integration I1; }
			Integral { [ -J[], {a} ];
			In VolSphere; Jacobian J1; Integration I1; }
			
			If (bound == BOUND_ABC)
				// 1st order ABC (n = 1 for vect potential when dipole is leading harmonic)
				Integral{ [ 1 / (mu0*re) * Dof{a}, {a}]; 
				In SurExt; Jacobian J1; Integration I2; }

				// Coulomb Gauge
				Integral { [ Dof{a}, {d xi} ] ;
				In VolCoul; Jacobian J1; Integration I2; }
				Integral { [ Dof{d xi}, {a} ] ;
				In VolCoul; Jacobian J1; Integration I2; }
				// If (order > 1)
					// Penalty factor for stabilization when higher order
					Integral { [ -1E-6 * Dof{d xi}, {d xi} ] ; 
					In VolCoul; Jacobian J1; Integration I1; }
				// EndIf
			EndIf
		}
	} 
}


Resolution {
	{ Name ResMain;
		System {
			{ Name SA; NameOfFormulation FrmA; }
		}
		Operation {
			Generate[SA]; Solve[SA]; SaveSolution[SA];
		}
	}
}


PostProcessing {
	{ Name PostMain; NameOfFormulation FrmA;
		Quantity {
			// { Name J; Value {Term {
				// [ J[] ]; In VolSphere; Jacobian J1; }}
			// }
			// { Name H; Value {Term {
				// [ {d a}/mu[] ]; In VolAll; Jacobian J1; }}
			// }
			// { Name B; Value {Term {
				// [ {d a} ]; In #{VolVacInt,VolSphere}; Jacobian J1; }}
			// }
			// { Name Bex; Value {Term {
				// [ Bex[] ]; In #{VolVacInt,VolSphere}; Jacobian J1; }}
			// }
			{ Name L2error; Value {Integral {
				[ coef* SquNorm[Bex[]-{d a}] ]; // square root in PostOperation
				In #{VolVacInt,VolSphere}; Jacobian J1; Integration I2; }}
			}
			{ Name BexSqu; Value {Integral { // B^2 exact integral
				[ coef* SquNorm[Bex[]] ];
				In #{VolVacInt,VolSphere}; Jacobian J1; Integration I1; }}
			}

			{ Name Wb; Value {Integral {
				[ coef/(2*mu[]) * SquNorm[{d a}] ]; 
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wb2; Value {Integral {
				[ coef/2 * J[] * {a} ]; 
				In VolSphere; Jacobian J1; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing PostMain; 
		Format Table;
		Operation {
			Print[{prob, quarters, bound, s, axis}, Format "Prob=%g, Quarters=%g, Bound=%g, s=%g, Axis=%g:", File > "output.txt"]; 

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ BexSqu, OnGlobal, StoreInVariable $BexSqu ];
			Print[ {Sqrt[$L2error/$BexSqu]}, Format 
			" RelL2e = %.8g [1]", File > "output.txt" ];

			If (bound != BOUND_ABC)
				Print[ Wb, OnGlobal, StoreInVariable $Wb ];
				Print[ {$Wb, Wb[], ($Wb-Wb[])/Wb[]*10^6}, Format 
				" Wb  = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			EndIf

			Print[ Wb2, OnGlobal, StoreInVariable $Wb2 ];
			Print[ {$Wb2, Wb[], ($Wb2-Wb[])/Wb[]*10^6}, Format 
			" Wb2 = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
		}
	} 
	{ Name PostFields; NameOfPostProcessing PostMain; 
		Operation {
			// Print[ J, OnElementsOf VolSphere, File "sphere_J.pos" ];
			// Print[ Aex, OnElementsOf #{VolVacInt,VolSphere}, File "sphere_Aex.pos" ];
			// Print[ A, OnElementsOf #{VolVacInt,VolSphere}, File "sphere_A.pos" ];
			// Print[ Bex, OnElementsOf #{VolVacInt,VolSphere}, File "sphere_Bex.pos" ];
			// Print[ B, OnElementsOf #{VolVacInt,VolSphere}, File "sphere_B.pos" ];
			// Print[ B, OnElementsOf VolAll, File "sphere_B.pos", Smoothing ];    
			// Print[ B, OnLine {{0,0,0}{rb,0,0}} {1000},
			// Format TimeTable, File "sphere_B.txt" ];
			// Print[ H, OnLine {{0,0,0}{rb,0,0}} {1000},
			// Format TimeTable, File "sphere_H.txt" ];
		}
	}
}
