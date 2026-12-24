Include "wirepair_dat.pro";

eps0  = 8.8541878188E-12; // ref. permittivity (F/m)
vCond = 10.0;             // wire potential (V)

Capacitance = DefineNumber[Pi * eps0 / Log[a/rc + Sqrt[(a/rc)^2-1]] * 1E12, Name "Output/Cap (Analyt.)", Units "pF/m", ReadOnly 1];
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

Constraint {
	{ Name CstV; Case {
		If(Flag_Shell != 1)
			{ Region    SurBndExt; Type Link; // Kelvin link
			  RegionRef SurBndInt;  Coefficient 1.0;
			  Function  Vector[ X[] - xe, Y[], Z[] ]; }
		EndIf
		{ Region SurCond; Type Assign; Value vCond; }
		{ Region SurLefts; Type Assign; Value 0.0; }
	}}
}

FunctionSpace {
	{ Name HgradV; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order 2;
			  Support VolAll; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstV; }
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

Integration {// used in post only
	{ Name I1; Case {{ Type Gauss; Case {
		{ GeoElement Tetrahedron2; NumberOfPoints 16; }
	}}}}
}

Formulation {
	{ Name FrmV; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
		}
		Equation { 
			Integral {[ eps0 * Dof{d v}, {d v} ];
			In VolAll; Jacobian J1; }
		}
	}
}

Resolution {
	{ Name ResMain; 
		System {      
			{ Name Sy1; NameOfFormulation FrmV; }
		}
		Operation {
			Generate[Sy1]; Solve[Sy1]; SaveSolution[Sy1];
		}
	}
} 

PostProcessing {
	{ Name PostV; NameOfFormulation FrmV;
		Quantity {
			{ Name v ; Value { Term { [ {v} ]; In VolAll ; Jacobian J1; } } }
			If (Flag_3D == 1 && Flag_Shell == 1)
				// override integration of 3D shell for slight improvement
				{ Name Cap; Value {Integral {
				  [ Coef * 1E12 * eps0*SquNorm[-{d v}] / (ell*(2*vCond)^2) ];
				  In VolAll; Jacobian J1; Integration I1; }}
				}
			Else
				{ Name Cap; Value {Integral {
				  [ Coef * 1E12 * eps0*SquNorm[-{d v}] / (ell*(2*vCond)^2) ];
				  In VolAll; Jacobian J1; }}
				}
			EndIf
		}
	}
}

PostOperation {
	If(Flag_Shell == 1)
		outstr = "Output/Cap (Shell)";
	Else
		outstr = "Output/Cap (Kelvin)";
	EndIf
	{ Name PostV; NameOfPostProcessing PostV;
		Format Table;	
		Operation {
			Print[ Cap, OnGlobal, SendToServer outstr, Units "pF/m", StoreInVariable $Cap];
			Print[{Flag_3D, Flag_Shell, $Cap, ($Cap - Capacitance)/Capacitance * 100}, Format "3D=%g, Shell=%g, Cap=%gpF/m, Diff=%g%%", File > "wirepair_out.txt"];
		}
	} 
	{ Name PostV2; NameOfPostProcessing PostV;
		Operation {
			Print[ v, OnElementsOf VolAll, File "wirepair_v.pos" ];
		}
	} 
}
