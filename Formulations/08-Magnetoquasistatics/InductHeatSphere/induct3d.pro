Include "induct_common.pro";
Include "steel_data.pro";

// Parameters
isSteel = 0; // Sphere material: 1 = steel, 0 = copper
sigma = isSteel ? sigmaSteel : 58e6; // Conductivity [S/m]
freq = 1000;        // Frequency [1/s]
omega = 2*Pi*freq;  // Angular frequency [1/s]
js = 3e6;           // Source current density [A/m]

// Constants
mu0  = 1.25663706127e-6;


Group {
	VolSphere = #{100}; 
	VolCoil   = #{101}; 
	VolVacInt = #{102}; 
	VolVacExt = #{103}; 

	SurFrontExSph = #{121};
	SurBackExSph  = #{122};
	SurExt        = #{123};
	SurFrontSph   = #{124};
	SurBackSph    = #{125};

	VolAll    = #{VolSphere,VolCoil,VolVacInt,VolVacExt};
	SurDiriA  = #{SurFrontExSph,SurBackExSph,SurFrontSph,SurBackSph,SurExt};
}


Function {
	mu[VolSphere] = isSteel ? muSteel[Norm[$1]] : mu0; // mu(B) when steel
	mu[All] = mu0; // All that are unassigned

	Js[] = js * Vector[-Y[],X[],0] / Sqrt[X[]*X[]+Y[]*Y[]];
}


Constraint {
	{ Name CstA; Case {
		{ Region SurDiriA; Value 0; }
	}}
	{ Name CstVBack; Case {
		{ Region SurBackSph; Value 0; }
	}}
	{ Name CstVFront; Case {
		{ Region SurFrontSph; Value 0; }
	}}
	{ Name CstGaugeA; Case {
		{ Region VolAll; SubRegion SurDiriA; Value 0; }
	}}
}


FunctionSpace {
	{ Name Hcurl_A; Type Form1;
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
	{ Name Hgrad_V; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order 2;
				Support VolAll; Entity Auto[VolSphere, Not SurBackSph]; }
			{ Name sr; NameOfCoef vr; Function BF_GroupOfNodes;
				Support VolAll; Entity GroupsOfNodesOf[SurBackSph]; }
		}
		GlobalQuantity {
			{ Name Voltage; Type AliasOf; NameOfCoef vr; }
			{ Name Current; Type AssociatedWith; NameOfCoef vr; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstVFront; }
			{ NameOfCoef Voltage; EntityType GroupsOfNodesOf; NameOfConstraint CstVBack; }
		}
	}
}


Jacobian {
	{ Name J1; Case { 
		{ Region VolVacExt; Jacobian VolSphShell{rb, re}; }
		{ Region All; Jacobian Vol; } // All that are unassigned
	}}
}


Integration {
	{ Name I1; Case {{ Type Gauss; Case {
		// degree 3:
		// { GeoElement Tetrahedron2; NumberOfPoints 5; }
		// degree 4:
		{ GeoElement Tetrahedron2; NumberOfPoints 16; }
	}}}}
}


Formulation {
	{ Name MagFrm; Type FemEquation;
		Quantity {
			{ Name a; Type Local; NameOfSpace Hcurl_A; }
			{ Name v; Type Local; NameOfSpace Hgrad_V; }
			{ Name Voltage; Type Global; NameOfSpace Hgrad_V[Voltage]; }
			{ Name Current; Type Global; NameOfSpace Hgrad_V[Current]; }
		}
		Equation { 
			Integral {[ sigma * Dof{d v}, {d v} ];
				In VolSphere; Integration I1; }
			Integral {[ Complex[0,1] * omega* sigma * Dof{a}, {d v} ];
				In VolSphere; Integration I1; }
			GlobalTerm { [ Dof{Current}, {Voltage} ]; In SurBackSph; }

			Integral {[ 1/mu[{d a}] * Dof{d a}, {d a} ];
				In VolAll; Jacobian J1; Integration I1; }
			Integral {[ sigma * Dof{d v}, {a} ];
				In VolSphere; Integration I1; }
			Integral {[ Complex[0,1] * omega* sigma * Dof{a}, {a} ];
				In VolSphere; Integration I1; }
			Integral {[ -Js[], {a} ];
				In VolCoil; Integration I1; }
		}
	} 
}


Resolution {
	{ Name EmRes;
		System {
			{ Name S1; NameOfFormulation MagFrm; Type Complex; }
		}
		Operation {
			CreateDir["pos"];
			
			Generate[S1]; Solve[S1]; // pass 1
			If (isSteel)
				For i In {2 : 4} // adjust number of passes as needed
					Generate[S1]; 
					GetResidual[S1, $res]; 
					Print[{i,$res}, Format "!!! Residual before solve (pass %g) = %14.12e"]; 
					Solve[S1];
				EndFor
			EndIf
			
			SaveSolution[S1];
		}
	} 
}


PostProcessing {
	{ Name Post; NameOfFormulation MagFrm;
		Quantity {
			{ Name Bre; Value {Term {
				[ Re[{d a}] ]; 
				In VolAll; Jacobian J1; }}
			}
			{ Name Bim; Value {Term {
				[ Im[{d a}] ]; 
				In VolAll; Jacobian J1; }}
			}
			{ Name P; Value {Term { 
				[ 0.5* sigma*SquNorm[-Complex[0,1]*omega*{a} -{d v}] ];
				// 0.5*sigma*|E|^2, average power hence 0.5 factor
				In VolSphere; }}
			}
			{ Name J; Value {
					Term {
						[ Norm[sigma*(-Complex[0,1]*omega*{a} -{d v})] ]; 
						// sigma*|E|
						In VolSphere; 
					}
					Term {
						[ js ]; 
						In VolCoil; 
					}
				}
			}
			{ Name Current; Value {Term { 
				[ 2* {Current} ];
				// current crossing the half plane, hence mult by 2
				In SurBackSph; }}
			}
			{ Name PAvg; Value {Integral {
				[ 2*coef* 0.5* sigma*SquNorm[-Complex[0,1]*omega*{a} -{d v}] ];
				// 0.5*sigma*|E|^2, average power hence 0.5 factor
				In VolSphere; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing Post;
		Format Table;
		Operation {			
			Print[ Bre, OnElementsOf VolAll, Format Gmsh, File "pos/sphere3d_Bre.pos" ];
			Print[ Bim, OnElementsOf VolAll, Format Gmsh, File "pos/sphere3d_Bim.pos" ];
			Print[ P, OnElementsOf VolSphere, Format Gmsh, File "pos/sphere3d_P.pos" ];
			Print[ J, OnElementsOf #{VolSphere,VolCoil}, Format Gmsh, File "pos/sphere3d_J.pos" ];

			Print[ {meshSize, freq, isSteel}, Format "ms=%g, freq=%g, steel=%g:", File > "output3d.txt" ]; 

			Print[ Current, OnRegion SurBackSph, StoreInVariable $Current ];
			Print[ {Re[$Current], Im[$Current]}, Format " I = %.8g + i*%.8g [A]", File > "output3d.txt" ];

			Print[ PAvg, OnRegion VolSphere, StoreInVariable $PAvg ];
			Print[ {$PAvg}, Format " P = %.8g [W]", File > "output3d.txt" ];
		}
	}  
}
