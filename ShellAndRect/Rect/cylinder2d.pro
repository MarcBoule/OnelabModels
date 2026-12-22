Include "cylinder_common.pro";

// Parameters
vInfX = 2.5; // X component of the velocity flow at infinity [m/s]


Group {
	VolInt  = #{101}; 
	VolExtX = #{102}; 
	VolExtY = #{103}; 

	SurCyl = #{121};
	SurExt = #{122};

	VolAll = #{VolInt,VolExtX,VolExtY};
}


Function {
	vInf[] = Vector[vInfX, 0, 0];

	phiEx[] = -vInfX*(1+rc^2/(X[]^2+Y[]^2))*X[];
	vEx[] = vInfX / ((X[]^2+Y[]^2)^2) * Vector[
		X[]^4 - (rc^2-2*Y[]^2)*X[]^2 + Y[]^2*(Y[]^2+rc^2),
		-2*rc^2*X[]*Y[],
		0
	];
}


Constraint {
	{ Name CstInf; Case {
		{ Region SurExt; Value 0; }
	}}
}


FunctionSpace {
	{ Name Hgrad_phi; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef pn; Function BF_H1Legendre; Order order;
				Support #{VolAll,SurCyl}; }
		}
		Constraint {
			{ NameOfCoef pn; NameOfConstraint CstInf; }
		}
	}
}


Jacobian {
	{ Name J1; Case { 
		{ Region VolExtX; Jacobian VolRectShell{rb, re, 1}; }
		{ Region VolExtY; Jacobian VolRectShell{rb, re, 2}; }
		{ Region VolInt; Jacobian Vol; }
	}}
}


Formulation {
	{ Name FlowFrm; Type FemEquation;
		Quantity {
			{ Name phi; Type Local; NameOfSpace Hgrad_phi; }
		}
		Equation { 
			Integral { [ Dof{d phi} , {d phi} ];
				In VolAll; Jacobian J1; }
			Integral { [ Normal[]*-vInf[] , {phi} ];
				In SurCyl; }
		}
	} 
}


Resolution {
	{ Name ResMain;
		System {
			{ Name S1; NameOfFormulation FlowFrm; Type Complex;}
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
				// In SurCyl; Jacobian J1; }}
			// }

			// velocity potential (exact)
			{ Name phiEx; Value {Term {
				[ phiEx[] ];
				In VolInt; Jacobian J1; }}
			}
			// velocity potential (sim, with reference frame correction)
			{ Name phi; Value {Term {
				[ {phi} - vInfX*X[] ];
				In VolInt; Jacobian J1; }}
			}
			{ Name phiDelta; Value {Term {
				[ phiEx[]- ({phi} - vInfX*X[]) ];
				In VolInt; Jacobian J1; }}
			}

			// velocity (exact)
			{ Name vEx; Value {Term {
				[ vEx[] ];
				In VolInt; Jacobian J1; }}
			}
			{ Name vExNorm; Value {Term {
				[ Norm[vEx[]] ];
				In VolInt; Jacobian J1; }}
			}
			// velocity (sim, with reference frame correction)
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
				Jacobian J1; In VolInt;}}
			}
			{ Name vExSqu; Value {Integral { // v^2 exact integral
				[ SquNorm[vEx[]] ];
				Jacobian J1; In VolInt;}}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing Post;
		Format Table;
		Operation {			
			// Print[ nml, OnElementsOf SurCyl, Format Gmsh, File "pos/cylinder_nml.pos" ];
			
			Print[ phiEx, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_phiEx.pos" ];
			Print[ phi, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_phi.pos" ];
			Print[ phiDelta, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_delta.pos" ];
			Print[ vEx, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_vEx.pos" ];
			Print[ v, OnElementsOf VolAll, Format Gmsh, File "pos/cylinder_v.pos" ];
			Print[ vExNorm, OnElementsOf VolInt, Format Gmsh, File "pos/cylinder_vExNorm.pos" ];
			Print[ vNorm, OnElementsOf VolAll, Format Gmsh, File "pos/cylinder_vNorm.pos" ];

			Print[ {meshSize, order}, Format "ms=%g, o=%g:", File > "output2d.txt" ]; 
			
			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ vExSqu, OnGlobal, StoreInVariable $vExSqu ];
			Print[ {Sqrt[$L2error/$vExSqu]}, Format 
			" RelL2e = %.8g [1]", File > "output2d.txt" ];
		}
	}  
}
