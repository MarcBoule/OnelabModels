// How to run: see main.pro

// Spherical charge near a cylindrical magnet (figure 27.6 in  https://www.feynmanlectures.caltech.edu/II_27.html)

// Notes for generating the Feynman image

// parameters: iabc = 0, quarters = 2
// in .geo: comment out the scaled mesh and use "MeshSize{:} = 0.3*cm;"
// After main.pro is loaded, select the Feynman problem type and the PostFields Post-processing
// Press the run button
// Show mesh (Alt+M), then Alt+Shift+V to remove volume mesh (leaves only surface), then Ctrl+Shift+V and select only sphere and cylinder physical groups.
// In the new view's options, General tab, choose Logarithmic
// In the new view's options, Aspect tab, set Arrow Size to 50 and 50
// In the new view's options, Map tab, press 0 to 9 for different col maps as needed
// Tools > Options > Geometry > Visibility: un-check all
// Tools > Options > Mesh > Visibility: check 2D edges and 2D surfaces, 
// Tools > Options > Mesh > Color: Enable lighting; Coloring Mode "By element type"; then color triangles as needed rgb=0.7,0.7,0.7
// Tools > Options > General > Color: set BackgroundGradient to 1,1,1


Group {
	ElemXZ = ElementsOf[ VolVacInt, OnNegativeSideOf SurXZ ]; // For post-processing
}


Function {
	M[VolCylinder] = Mp * u[]; 
	M[All] = Vector[0,0,0]; // All others

	If (iabc == 1) 
		Call EpsIabcDiriScal;
		Call MuIabcDiriVectAndNeumScal;
	EndIf
	
	eps[All] = eps0; // All that are unassigned
	mu[All]  = mu0; // All that are unassigned
}


Constraint {
	{ Name CstV; Case { // Neumann: any SurXZ, SurYZ or SurExt not in SurDiriV
		{ Region SurDiriV; Value 0; }
	}}
	{ Name CstPhi; Case { // Neumann: SurExt and any SurXZ or SurYZ not in SurDiriPhi
		{ Region SurDiriPhi; Value 0; } 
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
			In VolCylinder; Jacobian J1; Integration I1; }
		}
	}
}


Resolution {
	{ Name ResMain;
		System {
			{ Name SV; NameOfFormulation FrmV; }
			{ Name SP; NameOfFormulation FrmPhi; }
		}
		Operation {
			Generate[SV]; Solve[SV]; SaveSolution[SV];
			Generate[SP]; Solve[SP]; SaveSolution[SP];
		}
	}
}


PostProcessing {
	{ Name PostMain; NameOfFormulation FrmPhi;
		Quantity {
			{ Name E; Value {Term {
				[ -{d v} ]; In VolVacInt; Jacobian J1; }}
			}
			{ Name B; Value {Term {
				[ mu0*M[]-mu[]*{d p} ]; In VolVacInt; Jacobian J1; }}
			}
			{ Name S; Value {Term {
				[ 1/mu0 * Cross[-{d v}, mu0*M[]-mu[]*{d p}] ]; In ElemXZ; Jacobian J1; }}
			}
			{ Name Lc; Value {Integral { // needs iabc=0
				[ coef* eps0* Cross[ tr[], Cross[-{d v}, mu0*M[]-mu[]*{d p}] ] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostFields; NameOfPostProcessing PostMain; 
		Operation {
			// Print[ E, OnElementsOf VolVacInt, File "sphere_E.pos" ];    
			// Print[ H, OnElementsOf VolVacInt, File "sphere_H.pos" ];    
			Print[ S, OnElementsOf ElemXZ, File "sphere_S.pos" ];    
		}
	}
	{ Name PostMain; NameOfPostProcessing PostMain; 
		Format Table;
		Operation {
			Print[{prob, quarters, axis, iabc, epsR, muR}, Format "Prob=%g, Quarters=%g, Axis=%g, IABC=%g, epsR=%g, muR=%g:", File > "output.txt"]; 

			If (iabc == 0)
				Print[ Lc, OnGlobal, StoreInVariable $Lc ]; 
				Print[ {CompY[$Lc]}, Format " LcY = %.8g [kg*m^2/s]", File > "output.txt" ];
			Else
				Echo[ " LcY = [needs iabc = 0]", File > "output.txt" ];
			EndIf

			// Echo[ "Lc = ", Format Table, File > "output.txt"] ;
			// Print[ Lc, OnGlobal, Format Table, File > "output.txt" ];
		}
	} 
}
