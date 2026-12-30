Include "cylinder_common.pro"; 

// Parameters
vInfX = 2.5; // X component of the velocity flow at infinity [m/s]


Group {
	VolInt = #{101}; 
	If (shell == 1)
		VolExt = #{102};
	Else
		VolExtX = #{102}; 
		VolExtY = #{103};
		VolExt = #{VolExtX,VolExtY};
	EndIf

	SurCyl = #{121};
	SurExt = #{122};

	VolAll = #{VolInt,VolExt};
}


Function {
	vInf[] = Vector[vInfX, 0, 0];

	// Analytical (exact) solution:
	Xs[] = X[] - ox; // shifted X[] to account for center offset
	phiEx[] = -vInfX*(1+rc^2/(Xs[]^2+Y[]^2))*Xs[];
	vEx[] = vInfX / ((Xs[]^2+Y[]^2)^2) * Vector[
		Xs[]^4 - (rc^2-2*Y[]^2)*Xs[]^2 + Y[]^2*(Y[]^2+rc^2),
		-2*rc^2*Xs[]*Y[],
		0
	];
	kinEx[] = (Pi*rc^2*vInfX^2)/2;
}


Constraint {
	{ Name CstInf; Case {
		{ Region SurExt; Value 0; }
	}}
}


FunctionSpace {
	{ Name Hgrad_phi; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef pn; Function BF_H1Legendre; Order 2;
				Support #{VolAll,SurCyl}; }
		}
		Constraint {
			{ NameOfCoef pn; NameOfConstraint CstInf; }
		}
	}
}


Jacobian {
	{ Name J1; Case { 
		If (shell == 1)
			{ Region VolExt; Jacobian VolSphShell{rb, re}; }
		Else
			{ Region VolExtX; Jacobian VolRectShell{rb, re, 1}; }
			{ Region VolExtY; Jacobian VolRectShell{rb, re, 2}; }
		EndIf
		{ Region VolInt; Jacobian Vol; }
	}}
}


Integration {
 { Name I1; Case {{ Type Gauss; Case {
  { GeoElement Triangle2; NumberOfPoints 4; } // degree 3
 }}}}
 { Name I2; Case {{ Type Gauss; Case {
  { GeoElement Triangle2; NumberOfPoints 6; } // degree 4
 }}}}
}

Formulation {
	{ Name FlowFrm; Type FemEquation;
		Quantity {
			{ Name phi; Type Local; NameOfSpace Hgrad_phi; }
		}
		Equation { 
			Integral { [ Dof{d phi} , {d phi} ];
				In VolAll; Jacobian J1; Integration I1; }
			Integral { [ Normal[]*-vInf[] , {phi} ];
				In SurCyl; }
		}
	} 
}


Resolution {
	{ Name ResMain;
		System {
			{ Name S1; NameOfFormulation FlowFrm; }
		}
		Operation {
			CreateDir["pos"];
			Generate[S1]; Solve[S1]; SaveSolution[S1];
		}
	} 
}


PostProcessing {
	{ Name Post; NameOfFormulation FlowFrm;
		Quantity {
			// helps to see why ReverseMesh used on SurCyl in .geo 
			// { Name nml; Value {Term {
				// [ Normal[] ];
				// In SurCyl; }}
			// }

			// velocity potential (exact)
			{ Name phiEx; Value {Term {
				[ phiEx[] ];
				In VolInt; }}
			}
			// velocity potential (sim; with reference frame correction)
			{ Name phi; Value {Term {
				[ {phi} - vInfX*X[] ];
				In VolInt; }}
			}
			{ Name phiDelta; Value {Term {
				[ phiEx[]- ({phi} - vInfX*X[]) ];
				In VolInt; }}
			}

			// velocity (exact)
			{ Name vEx; Value {Term {
				[ vEx[] ];
				In VolInt; }}
			}
			{ Name vExNorm; Value {Term {
				[ Norm[vEx[]] ];
				In VolInt; }}
			}
			// velocity (sim; with reference frame correction)
			{ Name v; Value {Term {
				[ -{d phi} + vInf[] ];
				In VolAll; Jacobian J1; }}
			}
			{ Name vNorm; Value {Term {
				[ Norm[ -{d phi} + vInf[] ] ];
				In VolAll; Jacobian J1; }}
			}

			// L2 error norm
			{ Name L2error; Value {Integral {
				[ SquNorm[vEx[] - (-{d phi}+vInf[])] ]; // square root in PostOperation
				In VolInt; Integration I2; }}
			}
			{ Name vExSqu; Value {Integral {// v^2 exact integral
				[ SquNorm[vEx[]] ];
				In VolInt; Integration I1; }}
			}

			// Kinetic energy of disturbance flow only 
			//  (for unit depth in Z and for mass density of 1 kg/m^3)
			{ Name Kin; Value {Integral {
				[ 2*0.5*1*SquNorm[-{d phi}] ];
				In VolAll; Jacobian J1; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing Post;
		Format Table;
		Operation {			
			// Print[ nml, OnElementsOf SurCyl, Format Gmsh, File "pos/cylinder_nml.pos" ];
			
			// Print[ phiEx, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_phiEx.pos" ];
			Print[ phi, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_phi.pos" ];
			// Print[ phiDelta, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_delta.pos" ];
			// Print[ vEx, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_vEx.pos" ];
			Print[ v, OnElementsOf VolAll, Format Gmsh, File "pos/cylinder_v.pos" ];
			// Print[ vExNorm, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_vExNorm.pos" ];
			Print[ vNorm, OnElementsOf VolAll, Format Gmsh, File "pos/cylinder_vNorm.pos" ];

			Print[ {shell, meshSize}, Format "shell=%g, ms=%g:", File > "cylinder_out.txt" ]; 
			
			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ vExSqu, OnGlobal, StoreInVariable $vExSqu ];
			Print[ {Sqrt[$L2error/$vExSqu]}, Format 
			" RelL2e = %.8g [1]", File > "cylinder_out.txt" ];
			
			Print[ Kin, OnGlobal, StoreInVariable $Kin ];
			Print[ {$Kin, kinEx[], ($Kin-kinEx[])/kinEx[]*10^6}, Format 
			" K = %.8g [J] (analyt %.8g, %.3g ppm)", File > "cylinder_out.txt" ];
		}
	}  
}
