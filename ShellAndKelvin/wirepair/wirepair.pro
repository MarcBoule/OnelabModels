Include "wirepair_dat.pro";

eps0  = 8.8541878188E-12; // ref. permittivity (F/m)
vCond = 10.0;             // wire potential (V)

Coef = Flag_3D == 1 ? 4 : 4 * ell;


Group {
	VolInt    = #100;
	VolExt    = #101; 
	SurCond   = #120;
	SurLefts  = #121;
	SurBndInt = #122; // unused in shell version
	SurBndExt = #123; // Neumann (unused) in shell version
	VolAll    = #{VolInt,VolExt};
}


Function {
	CapEx[] = Pi * eps0 / Log[a/rc + Sqrt[(a/rc)^2-1]] * 1E12; // in pF/m
}


Constraint {
	{ Name CstV; Case {
		If(Flag_Shell != 1)
			{ Region    SurBndExt; Type Link; // Kelvin link
			  RegionRef SurBndInt;  Coefficient 1.0;
			  Function  Vector[ X[] - xe, Y[], Z[] ]; }
		EndIf
		{ Region SurLefts; Type Assign; Value 0.0; }
	}}
	{ Name CstVc; Case { 
		{ Region SurCond; Type Assign; Value vCond; }
	}}
}


FunctionSpace {
	{ Name HgradV; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order 2;
			  Support VolAll; Entity Auto[All, Not SurCond]; }
			{ Name sg; NameOfCoef vg; Function BF_GroupOfNodes; 
				Support VolAll; Entity GroupsOfNodesOf[ SurCond ]; }
		}
		GlobalQuantity {
			{ Name GlobalVc; Type AliasOf       ; NameOfCoef vg; }
			{ Name GlobalQc; Type AssociatedWith; NameOfCoef vg; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstV; }
			{ NameOfCoef GlobalVc; EntityType GroupsOfNodesOf; NameOfConstraint 	CstVc; }		
		}
	}
}


Jacobian {
	{ Name J1; Case { 
		{ Region VolInt; Jacobian Vol; }
		If (Flag_Shell == 1)
			{ Region VolExt; Jacobian VolCylShell{rb,re}; } 
		Else // Kelvin	
			If (Flag_3D == 1)
				{ Region VolExt; Jacobian VolCylShell{rb,0, 3, xe, 0, 0}; }
			Else // 2D
				{ Region VolExt; Jacobian VolCylShell{rb,0,    xe, 0, 0}; }
				// Since VolCylShell reverts to VolSphShell in 2D, can't have axis parameter
				// "Vol;" can also simply be used in 2D planar or 3D cylindrical Kelvin
			EndIf
		EndIf
	}}
}


Integration {
 { Name I1; Case {{ Type Gauss; Case {
  { GeoElement Triangle2; NumberOfPoints 4; } // degree 3
  { GeoElement Tetrahedron2; NumberOfPoints 5; } // degree 3
 }}}}
}


Formulation {
	{ Name FrmV; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
			{ Name Voltage; Type Global; NameOfSpace HgradV[GlobalVc]; }
			{ Name Charge; Type Global; NameOfSpace HgradV[GlobalQc]; }
		}
		Equation { 
			Integral {[ eps0 * Dof{d v}, {d v} ];
				In VolAll; Jacobian J1; Integration I1; }
			GlobalTerm { [ -Dof{Charge}, {Voltage} ]; In SurCond; }
		}
	}
}


Resolution {
	{ Name ResMain; 
		System {      
			{ Name Sy1; NameOfFormulation FrmV; }
		}
		Operation {
			CreateDir["pos"];
			Generate[Sy1]; Solve[Sy1]; SaveSolution[Sy1];
		}
	}
} 


PostProcessing {
	{ Name PostV; NameOfFormulation FrmV;
		Quantity {
			{ Name v ; Value { Term { [ {v} ]; In VolAll ; Jacobian J1; } } }
			{ Name Cap; Value {Integral {
			  [ Coef * 1E12 * eps0*SquNorm[-{d v}] / (ell*(2*vCond)^2) ];
			  In VolAll; Jacobian J1; Integration I1; }}
			}
			{ Name Cap2; Value { Term {
				[ Coef / (4*ell) * 1E12 * {Charge} / {Voltage} ]; In SurCond; }}
			}
		}
	}
}


PostOperation {
	{ Name PostV; NameOfPostProcessing PostV;
		Format Table;	
		Operation {
			Print[{Flag_3D, Flag_Shell}, Format "3D=%g, Shell=%g:", File > "wirepair_out.txt"];
			
			Print[ Cap, OnGlobal, StoreInVariable $Cap];
			Print[{$Cap, ($Cap - CapEx[])/CapEx[] * 1e6}, Format " Cap  = %g pF/m, Err = %.3g ppm", File > "wirepair_out.txt"];
			
			Print[ Cap2, OnGlobal, StoreInVariable $Cap2];
			Print[{$Cap2, ($Cap2 - CapEx[])/CapEx[] * 1e6}, Format " Cap2 = %g pF/m, Err = %.3g ppm", File > "wirepair_out.txt"];			
			
			Print[ v, OnElementsOf VolAll, Format Gmsh, File "pos/wirepair_v.pos" ];
		}
	} 
}
