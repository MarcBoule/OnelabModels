// How to run: see main.pro

// Non-conducting uniformly charged and magnetized full sphere
// Needs epsR=1 when momentum (see L24 below), since Lc2 assumes rho = rho_f (formula requires total charge density, Zangwill prob. 15.24a)
// Lc2 not applicable in phi formulation since no A


ScalarMagPotential = 0; // 1 = scalar mag potential, 0 = vector mag potential


Group { 
}


Function {
	M[VolSphere] = Mp * u[]; 
	M[All] = Vector[0,0,0]; // All that are unassigned

	If (iabc == 1) 
		Call EpsIabcDiriScal;
		Call MuIabcDiriVectAndNeumScal;
	EndIf
	
	epsR = 1; // uncomment this line when momentum is wanted
	eps[VolSphere] = eps0 * epsR;
	mu[VolSphere]  = mu0  * muR;
	
	eps[All] = eps0; // All that are unassigned
	mu[All]  = mu0; // All that are unassigned


	// Exact results (for post analysis):
	Eex[VolSphere] = rho_f*r[]/(3*eps0*epsR);
	Eex[All] = rho_f*rs^3*r[]/(3*eps0*nr[]^3);
	Dex[VolSphere] = rho_f*r[]/3;
	Dex[All] = rho_f*rs^3*r[]/(3*nr[]^3);
	Bex[VolSphere] = mu0*Mp*u[]*2/(muR+2);
	Bex[All] = mu0*Mp*rs^3/((muR+2)*nr[]^3)*( 3/nr[]^2*(u[]*r[])*r[] - u[] );
	Hex[VolSphere] = -Mp*u[]/(muR+2);
	Hex[All] = Bex[]/mu0;
	Lex[] = eps0 * Cross[r[], Cross[Eex[],Bex[]]];
	We[] = 2*Pi * rs^5 * rho_f^2    / (9*eps0) * (1/(5*epsR)+1);
	Wb[] = 4*Pi * rs^3 * Mp^2       * mu0 / (3*muR*(muR+2));
	Wh[] = 2*Pi * rs^3 * Mp^2       * mu0 / (3*(muR+2));
	Lc[] = 8*Pi * rs^5 * Mp * rho_f * mu0 * (5*epsR-2)/(45*epsR*(muR+2));
}


Constraint {
	{ Name CstV; Case { // Neumann: any SurExt, SurXZ or SurYZ not in SurDiriV
		{ Region SurDiriV; Value 0; }
	}}
	{ Name CstPhi; Case { // Neumann: SurExt and any SurXZ or SurYZ not in SurDiriPhi
		{ Region SurDiriPhi; Value 0; } 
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
	{ Name HgradPhi; Type Form0; // magnetic scalar potential
		BasisFunction {
			{ Name sn; NameOfCoef pn; Function BF_H1Legendre; Order 2;
				Support VolAll; }
		}
		Constraint {
			{ NameOfCoef pn; NameOfConstraint CstPhi; }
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
	{ Name FrmPhi; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
			{ Name p; Type Local; NameOfSpace HgradPhi; }
		}
		Equation {
			Integral { [ mu[] * Dof{d p}, {d p} ];
			In VolAll; Jacobian J1; Integration I1; }
			Integral { [ -M[]*mu0, {d p} ]; // -Br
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
			Integral { [ -M[]*mu0/mu[], {d a} ]; // -Br/mu
			In VolSphere; Jacobian J1; Integration I1; }
		}
	}
}


Resolution {
	{ Name ResMain;
		System {
			{ Name SV; NameOfFormulation FrmV; }
			If (ScalarMagPotential) 
				{ Name SP; NameOfFormulation FrmPhi; }
			Else
				{ Name SA; NameOfFormulation FrmA; }
			EndIf
		}
		Operation {
			Generate[SV]; Solve[SV]; SaveSolution[SV];
			If (ScalarMagPotential) 
				Generate[SP]; Solve[SP]; SaveSolution[SP];
			Else
				Generate[SA]; Solve[SA]; SaveSolution[SA];
			EndIf
		}
	}
}


PostProcessing {
	If (ScalarMagPotential)
		{ Name PostMain; NameOfFormulation FrmPhi; }
	Else
		{ Name PostMain; NameOfFormulation FrmA; }
	EndIf

	{ Append; Name PostMain;
		Quantity {
			{ Name E; Value {Term {
				[ -{d v} ]; In VolAll; Jacobian J1; }}
			}
			{ Name We; Value {Integral { 
				[ coef*(eps[]/2) * SquNorm[-{d v}] ]; 
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name We2; Value {Integral { 
				[ coef/2 * rho_f * {v} ]; // rho_f for linear dielectrics (Griffiths 5ed p.198)
				In VolSphere; Jacobian J1; Integration I1; }}
			}

			If (ScalarMagPotential)

			{ Name B; Value {Term {
				[ mu0*M[]-mu[]*{d p} ]; In VolAll; Jacobian J1; }}
			}
			{ Name Phi; Value {Term {
				[ {p} ]; In VolAll; Jacobian J1; }}
			}
			{ Name H; Value {Term {
				[ -{d p} ]; In VolAll; Jacobian J1; }}
			}

			{ Name Wb; Value {Integral { 
				[ coef/(2*mu[]) * SquNorm[mu0*M[]-mu[]*{d p}] ]; 
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wb2; Value {Integral { 
				[ coef* mu0/(2*mu[]) * M[] * (mu0*M[]-mu[]*{d p}) ];   
				In VolSphere; Jacobian J1; Integration I1; }}
			}
			{ Name Wh; Value {Integral { 
				[ coef*mu[]/2 * SquNorm[-{d p}] ];  
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wh2; Value {Integral { 
				[ coef* -mu0/2 * M[] * (-{d p}) ]; 
				In VolSphere; Jacobian J1; Integration I1; }}
			}
			{ Name Lc; Value {Integral { // needs iabc=0
				[ coef*eps0*Cross[ tr[], Cross[-{d v},mu0*M[]-mu[]*{d p}] ] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Lc2; Value {Integral { // needs epsr=1
			// [ coef*Cross[ r[], rho_f * {a} ] ]; // needs Coulomb gauging when rho_f not uniform; assumes rho=rho_free
				[ Vector[0,0,0] ]; // can't use above line here since no A
				In VolSphere; Jacobian J1; Integration I1; }}
			}

			{ Name L2error; Value {Integral { 
				[ coef* SquNorm[Lex[] - eps0*Cross[tr[], Cross[-{d v},mu0*M[]-mu[]*{d p}]]] ]; // square root in PostOperation
				In #{VolVacInt,VolSphere}; Jacobian J1; Integration I2; }}
			}
			{ Name LexSqu; Value {Integral { // Lc^2 exact integral
				[ coef* SquNorm[Lex[]] ];
				In #{VolVacInt,VolSphere}; Jacobian J1; Integration I1; }}
			}

			Else // (ScalarMagPotential == 0)

			{ Name B; Value {Term {
				[ {d a} ]; In VolAll; Jacobian J1; }}
			}
			{ Name H; Value {Term {
				[ ({d a}-mu0*M[])/mu[] ]; In VolAll; Jacobian J1; }}
			}

			{ Name Wb; Value {Integral { 
				[ coef/(2*mu[]) * SquNorm[{d a}] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wb2; Value {Integral {
				[ coef* mu0/(2*mu[]) * M[] * {d a} ]; 	
				In VolSphere; Jacobian J1; Integration I1; }}
			}
			{ Name Wh; Value {Integral { 
				[ coef*mu[]/2 * SquNorm[({d a}-mu0*M[])/mu[] ] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Wh2; Value {Integral { 
				[ coef* -mu0/2 * M[] * (({d a}-mu0*M[])/mu[]) ];
				In VolSphere; Jacobian J1; Integration I1; }}
			}
			{ Name Lc; Value {Integral { // needs iabc=0
				[ coef*eps0*Cross[ tr[], Cross[-{d v},{d a}] ] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Lc2; Value {Integral { // needs epsr=1
				[ coef*Cross[ r[], rho_f * {a} ] ]; // needs Coulomb gauging when rho_f not uniform; assumes rho=rho_free
				In VolSphere; Jacobian J1; Integration I1; }}
			}

			{ Name L2error; Value {Integral { 
				[ coef* SquNorm[Lex[] - eps0*Cross[ tr[], Cross[-{d v},{d a}] ]] ]; // square root in PostOperation
				In #{VolVacInt,VolSphere}; Jacobian J1; Integration I2; }}
			}
			{ Name LexSqu; Value {Integral { // Lc^2 exact integral
				[ coef* SquNorm[Lex[]] ];
				In #{VolVacInt,VolSphere}; Jacobian J1; Integration I1; }}
			}

			EndIf   

		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing PostMain; 
		Format Table;
		Operation {
			Print[{prob, quarters, axis, iabc, epsR, muR, ScalarMagPotential}, Format "Prob=%g, Quarters=%g, Axis=%g, IABC=%g, epsR=%g, muR=%g, Phi=%g:", File > "output.txt"]; 

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ LexSqu, OnGlobal, StoreInVariable $LexSqu ];
			Print[ {Sqrt[$L2error/$LexSqu]}, Format 
			" RelL2e = %.8g [1]", File > "output.txt" ];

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

			Print[ Wh, OnGlobal, StoreInVariable $Wh ];
			Print[ {$Wh, Wh[], ($Wh-Wh[])/Wh[]*10^6}, Format 
			" Wh  = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			Print[ Wh2, OnGlobal, StoreInVariable $Wh2 ];
			Print[ {$Wh2, Wh[], ($Wh2-Wh[])/Wh[]*10^6}, Format 
			" Wh2 = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			If (iabc == 0)
				Print[ Lc, OnGlobal, StoreInVariable $Lc ]; 
				Print[ {CompY[$Lc], Lc[], (CompY[$Lc]-Lc[])/Lc[]*10^6}, Format 
				" LcY = %.8g [kg*m^2/s] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			Else
				Echo[ " Lcy = [needs iabc = 0]", File > "output.txt" ];
			EndIf

			If (epsR == 1 && ScalarMagPotential == 0)
				Print[ Lc2, OnGlobal, StoreInVariable $Lc2 ]; 
				Print[ {CompY[$Lc2], Lc[], (CompY[$Lc2]-Lc[])/Lc[]*10^6}, Format 
				" LcY2 = %.8g [kg*m^2/s] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			Else
				Echo[ " Lcy2 = [needs epsR = 1 and ScalarMagPotential = 0]", File > "output.txt" ];
			EndIf

			//Print[ Lc, OnGlobal, File > "output.txt" ];
		}
	} 
	{ Name PostFields; NameOfPostProcessing PostMain; 
		Operation {
			// Print[ Phi, OnElementsOf VolAll, File "sphere_Phi.pos" ];
			// Print[ B, OnElementsOf VolSphere, File "sphere_B.pos" ];
			// Print[ H, OnElementsOf VolSphere, File "sphere_H.pos" ];
		}
	}
}
