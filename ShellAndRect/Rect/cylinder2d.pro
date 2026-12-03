Include "cylinder_common.pro";

// https://en.wikipedia.org/wiki/Potential_flow_around_a_circular_cylinder
// from the wikipedia article, max speed should be 2*vInfX = 5 m/s 

// https://en.wikipedia.org/wiki/D%27Alembert%27s_paradox
// from the wikipedia article, total force on cylinder should be 0

// Modeling approach: for the Laplace equation, move the reference frame (RF) from the cylinder to the unpertubated fluid flow (such that the far fluid is stationary and the cylinder moves in opposite direction). Undo this reference change in all post-processing. Also adapt exact calculations since v=-grad(phi) is used instead of v=grad(phi).


// Parameters
vInfX = 2.5; // X component of the velocity flow at infinity [m/s]


Group {
	VolInt  = #{101}; 
	VolExtL = #{102}; 
	VolExtT = #{103}; 
	VolExtR = #{104}; 

	SurCyl = #{121};
	SurExt = #{122};

	VolAll = #{VolInt,VolExtL,VolExtT,VolExtR};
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
		{ Region SurExt; Value 0; } // RF
	}}
}


FunctionSpace {
	{ Name Hgrad_phi; Type Form0;
		BasisFunction {
			{ Name sn; NameOfCoef pn; Function BF_Node;
				Support #{VolAll,SurCyl}; Entity NodesOf[ All ]; }
		}
		Constraint {
			{ NameOfCoef pn; EntityType NodesOf; NameOfConstraint CstInf; }
		}
	}
}


Jacobian {
	{ Name J1; Case { 
		{ Region VolExtL; Jacobian VolRectShell{rb, re, 1}; }
		{ Region VolExtT; Jacobian VolRectShell{rb, re, 2}; }
		{ Region VolExtR; Jacobian VolRectShell{rb, re, 1}; }
		{ Region VolInt; Jacobian Vol; }
		{ Region SurCyl; Jacobian Sur; }
	}}
}


Integration {
	{ Name I1; Case {{ Type Gauss; Case { 
		{ GeoElement Line; NumberOfPoints 2;} 
		{ GeoElement Line2; NumberOfPoints 3;} 
		{ GeoElement Triangle; NumberOfPoints 3;} 
		{ GeoElement Triangle2; NumberOfPoints 4;} 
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
			Integral { [ Normal[]*-vInf[] , {phi} ]; // RF
				In SurCyl; Jacobian J1; Integration I1; }
		}
	} 
}


Resolution {
	{ Name EmRes;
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
			// { Name nml; Value {Local {
				// [ Normal[] ];
				// In SurCyl; Jacobian J1; }}
			// }

			// velocity potential (exact)
			{ Name phiEx; Value {Local {
				[ phiEx[] ];
				In VolInt; Jacobian J1; }}
			}
			// velocity potential (sim, with RF correction)
			{ Name phi; Value {Local {
				[ {phi} - vInfX*X[] ];
				In VolInt; Jacobian J1; }}
			}
			{ Name phiDelta; Value {Local {
				[ phiEx[]- ({phi} - vInfX*X[]) ];
				In VolInt; Jacobian J1; }}
			}

			// velocity (exact)
			{ Name vEx; Value {Local {
				[ vEx[] ];
				In VolInt; Jacobian J1; }}
			}
			{ Name vExNorm; Value {Local {
				[ Norm[vEx[]] ];
				In VolInt; Jacobian J1; }}
			}
			// velocity (sim, with RF correction)
			{ Name v; Value {Local {
				[ -{d phi} + vInf[] ];
				In VolAll; Jacobian J1; }}
			}
			{ Name vNorm; Value {Local {
				[ Norm[ -{d phi} + vInf[] ] ];
				In VolAll; Jacobian J1; }}
			}

			// L2 error norm
			{ Name L2error; Value {Integral {Type Global; 
				[ SquNorm[vEx[] - (-{d phi}+vInf[])] ]; // square root in PostOperation
				Integration I1; Jacobian J1; In VolInt;}}
			}
			{ Name vExSqu; Value {Integral {Type Global; // v^2 exact integral
				[ SquNorm[vEx[]] ];
				Integration I1; Jacobian J1; In VolInt;}}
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
