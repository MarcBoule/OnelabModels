// How to run: see main.pro

// Two conducting spheres


Group {
	VolExSpheres = #{VolAll,-VolSpheres};
	SurSpheres = #{SurSphere1,SurSphere2};
	DomHGradV = #{VolExSpheres,SurExt,SurSpheres};
}


Function {
	// Maxwell stress tensor (electric components only)
	TM[] = (SquDyadicProduct[$1] - SquNorm[$1] * TensorDiag[0.5, 0.5, 0.5]) * eps0;

	// Exact results (for post analysis):
	// Energy
	k[] = d[]/(2*rs);
	x[] = Sqrt[k[]*k[]-1]; // beta
	y[] = k[] + x[];       // alpha
	argw[] = 1 / (y[]^(2*$1+1) - 1); // w_i
	We[] = 2*Pi*eps0*(2*V0)^2*rs*x[] * (argw[0]+argw[1]+argw[2]+argw[3]+argw[4]+argw[5]+argw[6]+argw[7]+argw[8]+argw[9]+argw[10]);
	// Force on top sphere (Sphere1)
	//argf[] = (2*$1+1)*y[]^(2*$1+1) / (y[]^(2*$1+1)-1)^2  -  k[]/(x[]*(y[]^(2*$1+1)-1));
	argf[] = (2*$1+1)*($z=y[]^(2*$1+1)) / ($z-1)^2  -  k[]/(($z-1)*x[]);
	F[] = -ud[] * Pi*eps0*(2*V0)^2*(argf[0]+argf[1]+argf[2]+argf[3]+argf[4]+argf[5]+argf[6]+argf[7]+argf[8]+argf[9]+argf[10]);
}


Constraint {
	{ Name CstV; Case { 
		{ Region SurSphere1; Value V0; }
		{ Region SurSphere2; Value -V0; }
	}}
}


FunctionSpace {
	{ Name HgradV; Type Form0; // electric scalar potential
		BasisFunction {
			{ Name sn; NameOfCoef vn; Function BF_H1Legendre; Order order;
				Support DomHGradV; Entity NodesOf[All, Not SurSpheres]; }
			{ Name se; NameOfCoef ve; Function BF_H1Legendre; Order order;
				Support DomHGradV; Entity EdgesOf[All, Not SurSpheres]; }
			{ Name sf; NameOfCoef vf; Function BF_H1Legendre; Order order;
				Support DomHGradV; Entity FacetsOf[All, Not SurSpheres]; }
			{ Name sv; NameOfCoef vv; Function BF_H1Legendre; Order order;
				Support DomHGradV; Entity VolumesOf[All, Not SurSpheres]; }
			{ Name sg; NameOfCoef vg; Function BF_GroupOfNodes; 
				Support DomHGradV; Entity GroupsOfNodesOf[ SurSpheres ]; }
		}
		GlobalQuantity {
			{ Name GlobalVs; Type AliasOf       ; NameOfCoef vg; }
			{ Name GlobalQs; Type AssociatedWith; NameOfCoef vg; }
		}
		Constraint {
			{ NameOfCoef vn; EntityType NodesOf; NameOfConstraint CstV; }
			{ NameOfCoef ve; EntityType EdgesOf; NameOfConstraint CstV; }
			{ NameOfCoef vf; EntityType FacetsOf; NameOfConstraint CstV; }			
			{ NameOfCoef GlobalVs; NameOfConstraint CstV; }
		}
	}
}


Formulation {
	{ Name FrmV; Type FemEquation;
		Quantity {
			{ Name v; Type Local; NameOfSpace HgradV; }
			{ Name un; Type Local; NameOfSpace H_Un; }
			{ Name U; Type Global; NameOfSpace HgradV[GlobalVs]; }
			{ Name Q; Type Global; NameOfSpace HgradV[GlobalQs]; }
		}
		Equation {
			Integral { [ eps[] * Dof{d v}, {d v} ]; 
			In VolExSpheres; Jacobian J1; }
			Integral { [ Dof{d un}, {d un} ]; // no actual DoFs here
			In VolProbeLayer; Jacobian J1; }
			GlobalTerm { [ -Dof{Q}, {U} ]; In SurSpheres; }
			
			If (bound == BOUND_ABC)
				// 1st order ABC (n = 2 since dipole is leading harmonic)
				Integral{ [ eps0 * 2 / re * Dof{v}, {v}]; 
				In SurExt; Jacobian J1; }		
			EndIf
		}
	} 
}

Resolution {
	{ Name ResMain;
		System {
			{ Name SV; NameOfFormulation FrmV;}
		}
		Operation {
			Generate[SV]; Solve[SV]; SaveSolution[SV];
		}
	} 
}

PostProcessing {
	{ Name PostMain; NameOfFormulation FrmV;
		Quantity {
			// { Name un; Value {Term {
				// [ {un} ]; In VolProbeLayer; Jacobian J1; }}
			// }
			// { Name V; Value {Term {
				// [ {v} ]; In VolExSpheres; Jacobian J1; }}
			// }
			{ Name We; Value {Integral {
				[ coef* eps[] / (2.0) * SquNorm[-{d v}] ];
				Jacobian J1; In VolExSpheres;}}
			}
			{ Name We21; Value { Term {
				[ coef/2 * {Q} * {U} ]; In SurSphere1;}} 
			}
			{ Name We22; Value { Term {
				[ coef/2 * {Q} * {U} ]; In SurSphere2;}} 
			}
			{ Name We3; Value {Integral {
				[ coef * V0 * (eps0*-{d v}  )* -{d un} ];
				// Q_inside = vol_int(div(D)), with same weighted integral method as used in weighted stress tensor force calculation
				// Pp = 0, and result simply doubled since energy of sphere2
				//   is identical (and it doesn't have a probe surface)
				// this calculation is 2x the Q*V/2 of sphere1, using weighted 
				Jacobian J1; In VolProbeLayer;}}
			}
			{ Name F; Value {Integral {
				[ coef* TM[-{d v}] * -{d un} ];
				Jacobian J1; In VolProbeLayer;}}
			}
		}
	}
}

PostOperation {
	{ Name PostMain; NameOfPostProcessing PostMain;
		Format Table;
		Operation {
			Print[{prob, quarters, bound, s}, Format "Prob=%g, Quarters=%g, Bound=%g, s=%g:", File > "output.txt"]; 

			If (bound != BOUND_ABC)
				Print[ We, OnGlobal, StoreInVariable $We ];
				Print[ {$We, $WeA = We[], ($We-$WeA)/$WeA*10^6}, Format " We  = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
			EndIf

			Print[ We21, OnRegion SurSphere1, StoreInVariable $We21 ];
			Print[ We22, OnRegion SurSphere2, StoreInVariable $We22 ];
			Print[ {$We2 = $We21+$We22, $WeA = We[], ($We2-$WeA)/$WeA*10^6}, Format " We2 = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			Print[ We3, OnGlobal, StoreInVariable $We3 ];
			Print[ {$We3, $WeA = We[], ($We3-$WeA)/$WeA*10^6}, Format " We3 = %.8g [J] (analyt %.8g, %.3g ppm)", File > "output.txt" ];

			Print[ F, OnGlobal, StoreInVariable $F ]; 
			Print[ {$Fz = CompZ[$F], $FzA = CompZ[F[]], ($Fz-$FzA)/$FzA*10^6}, Format " Fz = %.8g [N] (analyt %.8g, %.3g ppm)", File > "output.txt" ];
		}
	} 
	{ Name PostFields; NameOfPostProcessing PostMain; 
		Operation {
			// Print[ un, OnElementsOf VolProbeLayer, File "sphere_un.pos" ];
			// Print[ V, OnElementsOf VolExSpheres, File "sphere_v.pos" ];
		}
	}
}
