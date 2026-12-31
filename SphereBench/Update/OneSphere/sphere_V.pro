// How to run: see main.pro

// Conducting (V) full sphere
// Uses Lagrange multiplier approach to weakly impose potential, so that surface charge density is available. 
// For alternate solution using global quantities, use sphere_Q with the flag "ImposeV = 1"


Group {
	VolExSphere = #{VolAll,-VolSphere};
	If (bound == BOUND_ABC)
		SurDiriV -= #{SurExt};
	EndIf
}


Function {
	If (bound == BOUND_IABC) 
		Call EpsIabcDiriScal;
	EndIf
	eps[All] = eps0; // All that are unassigned

	// Exact results (for post analysis):
	Eex[VolSphere] = 0;
	Eex[All] = V0*rs/nr[]^3*r[];
	We[] = 2*Pi * rs * V0^2 * eps0; 
}


Constraint {
	{ Name CstV; Case { // Neumann: any SurExt, SurXZ or SurYZ not in SurDiriV
		{ Region SurDiriV; Value 0; }
	}}
}


FunctionSpace {
	{ Name HgradV; Type Form0; // electric scalar potential
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order 2;
				Support #{VolExSphere,SurSphere,SurExt}; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstV; }
		}
	}
	{ Name HhalfLam; Type Form0;// Lagrange multiplier
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order 2;
				Support SurSphere; }
		}
	}
}


Formulation {
	{ Name FrmV; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
			{ Name lam; Type Local; NameOfSpace HhalfLam;}
		}
		Equation {
			Integral { [ eps[] * Dof{d v}, {d v} ]; 
			In VolExSphere; Jacobian J1; Integration I1; }
			Integral{ [ -Dof{lam}, {v}];
			In SurSphere; Jacobian J1; Integration I2; }
			Integral{ [eps0 * Dof{v}, {lam}];
			In SurSphere; Jacobian J1; Integration I2; }
			Integral{ [-eps0 * V0, {lam}];
			In SurSphere; Jacobian J1; Integration I2; }

			If (bound == BOUND_ABC)
				// 1st order ABC (n = 1 since monopole is leading harmonic)
				Integral{ [ eps0 * 1 / re * Dof{v}, {v}]; 
				In SurExt; Jacobian J1; Integration I2; }		
			EndIf
		}
	} 
}


Resolution {
	{ Name ResMain;
		System {
			{ Name SV; NameOfFormulation FrmV; }
		}
		Operation {
			Generate[SV]; Solve[SV]; SaveSolution[SV];
		}
	}
}


PostProcessing {
	{ Name PostMain; NameOfFormulation FrmV;
		Quantity {
			// { Name E; Value {Term {
				// [ -{d v} ]; In VolExSphere; Jacobian J1; }}
			// }
			{ Name L2error; Value {Integral {
				[ coef* SquNorm[Eex[]-(-{d v})] ]; // square root in PostOperation
				In VolVacInt; Jacobian J1; Integration I2; }}
			}
			{ Name EexSqu; Value {Integral { // E^2 exact integral
				[ coef* SquNorm[Eex[]] ];
				In VolVacInt; Jacobian J1; Integration I1; }}
			}
			{ Name We; Value {Integral {
				[ coef*(eps[]/2) * SquNorm[-{d v}] ]; 
				In VolExSphere; Jacobian J1; Integration I1; }}
			}
			{ Name We2; Value {Integral {
				[ coef/2 * {lam} * {v} ]; // sigma = lam (Lagrange multiplier)
				In SurSphere; Jacobian J1; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing PostMain; 
		Format Table;
		Operation {
			Print[{prob, quarters, bound, s}, Format "Prob=%g, Quarters=%g, Bound=%g, s=%g:", File > "output.txt"]; 

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ EexSqu, OnGlobal, StoreInVariable $EexSqu ];
			Print[ {Sqrt[$L2error/$EexSqu]}, Format 
			" RelL2e = %.8g [1]", File > "output.txt" ];

			If (bound != BOUND_ABC)
				Print[ We, OnGlobal, StoreInVariable $We ];
				Print[ {$We, We[], ($We-We[])/We[]*10^6}, Format 
				" We  = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			EndIf

			Print[ We2, OnGlobal, StoreInVariable $We2 ];
			Print[ {$We2, We[], ($We2-We[])/We[]*10^6}, Format 
			" We2 = %.8g [J] (analyt %.8g, %.4g ppm)", File > "output.txt" ];
		}
	} 
	{ Name PostFields; NameOfPostProcessing PostMain; 
		Operation {
			//Print[ E, OnElementsOf VolExSphere, File "sphere_E.pos" ];
		}
	}
}
