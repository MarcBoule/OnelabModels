Include "wire_common.pro";

// Parameters
sigma = 58e6;      // Conductivity [S/m)]
freq = 1e4;        // Frequency [1/s]
omega = 2*Pi*freq; // Angular frequency [1/s]
currMag = 5;       // Current phasor magnitude [A]
currPhase = Pi/3;  // Current phasor phase [rad]

// Constants
mu0  = 1.25663706127e-6; // Reference permeability [H/m]


Group {
	VolWire      = #{100}; 
	VolVac       = #{101};
	SurExt       = #{120};
	SurWireBack  = #{121};
	SurWireFront = #{122};
	SurVacFrontBack = #{123};

	VolAll       = #{VolWire, VolVac};
	SurDiriA     = #{SurExt,SurWireBack,SurWireFront,SurVacFrontBack};
}


Function {
	currCplx[] = currMag*Complex[Cos[currPhase],Sin[currPhase]];
	// voltCplx[] = Complex[-0.00013512922,9.5904988e-05]; // solved in post,
	//  the value above with default parameters should produce a current of 
	//  approx currCplx in post when imposing voltCplx (via CstV) instead of 
	//  currCplx (via CstI)
	
	// Utility values
	K[] = Complex[1,-1]*Sqrt[omega*sigma*mu0/2];
	R[] = Norm[Vector[X[],Y[],0]]; 
	
	// Exact current density as a function of radial position R[]
	Jex[] = K[]*currCplx[] * JnComplex[0,K[]*R[]] / (2*Pi*r* JnComplex[1,K[]*r]);
}


Constraint {
	{ Name CstA; Case {
		{ Region SurDiriA; Value 0; }
	}}
	{ Name CstVref; Case {
		{ Region SurWireFront; Value 0; }
	}}
	{ Name CstI; Case {
		{ Region SurWireBack; Value 1/coef * currCplx[]; }
	}}
	{ Name CstV; Case {
		// { Region SurWireBack; Value voltCplx[]; }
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
				Support VolWire; Entity Auto[All, Not SurWireBack]; }
			{ Name sr; NameOfCoef vr; Function BF_GroupOfNodes;
				Support VolWire; Entity GroupsOfNodesOf[SurWireBack]; }
		}
		GlobalQuantity {
			{ Name Voltage; Type AliasOf; NameOfCoef vr; }
			{ Name Current; Type AssociatedWith; NameOfCoef vr; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstVref; }
			// Impose only one of the two constraints below
			{ NameOfCoef Current; EntityType GroupsOfNodesOf; NameOfConstraint CstI; }
			// { NameOfCoef Voltage; EntityType GroupsOfNodesOf; NameOfConstraint CstV; }
		}
	}
}


Integration {
	{ Name I1; Case {{ Type Gauss; Case {
		{ GeoElement Tetrahedron2; NumberOfPoints 15; } // degree 5
	}}}}
	{ Name I2; Case {{ Type Gauss; Case {
		{ GeoElement Tetrahedron2; NumberOfPoints 29; } // degree 6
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
			// Electrokinetic:
			Integral {[ sigma * Dof{d v}, {d v} ];
				In VolWire; Integration I1; }
			Integral {[ Complex[0,1] * omega * sigma * Dof{a}, {d v} ];
				In VolWire; Integration I1; }	
			GlobalTerm { [ -Dof{Current}, {Voltage} ]; In SurWireBack; }
			// Negative sign above is because we want inward current on SurWireBack			
			
			// Magnetic:
			Integral {[ 1/mu0 * Dof{d a}, {d a} ];
				In VolAll; Integration I1; }
			Integral {[ sigma * Dof{d v}, {a} ];
				In VolWire; Integration I1; }
			Integral {[ Complex[0,1] * omega* sigma * Dof{a}, {a} ];
				In VolWire; Integration I1; }
		}
	} 
}


Resolution {
	{ Name ResMain;
		System {
			{ Name S1; NameOfFormulation MagFrm; Type Complex; }
		}
		Operation {
			CreateDir["pos"];
			Generate[S1]; Solve[S1]; SaveSolution[S1];
		}
	} 
}


PostProcessing {
	{ Name Post; NameOfFormulation MagFrm;
		Quantity {
			{ Name Bre; Value {Term {
				[ Re[{d a}] ]; 
				In VolAll; }}
			}
			{ Name Bim; Value {Term {
				[ Im[{d a}] ]; 
				In VolAll; }}
			}
			{ Name P; Value {Term { 
				[ 0.5* sigma*SquNorm[-Complex[0,1]*omega*{a} -{d v}] ];
				// 0.5*sigma*|E|^2, average power hence 0.5 factor
				In VolWire; }}
			}
			{ Name J; Value {Term {
				[ Norm[sigma*(-Complex[0,1]*omega*{a} -{d v})] ]; 
				// sigma*|E|
				In VolWire; }}
			}
			{ Name Voltage; Value {Term { 
				[ {Voltage} ];
				In SurWireBack; }}
			}
			{ Name Current; Value {Term { 
				[ coef* {Current} ]; 
				In SurWireBack; }}
			}
			{ Name L2error; Value {Integral { 
				[ SquNorm[Vector[0,0,1]*Jex[]-
					sigma*(-Complex[0,1]*omega*{a} -{d v})] 
				]; // square root in PostOperation
				In VolWire; Integration I2; }}
			}
			{ Name JexSqu; Value {Integral {
				[ SquNorm[Jex[]] ];
				In VolWire; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing Post;
		Format Table;
		Operation {			
			Print[ Bre, OnElementsOf VolAll, Format Gmsh, File "pos/wire3d_Bre.pos"];
			Print[ Bim, OnElementsOf VolAll, Format Gmsh, File "pos/wire3d_Bim.pos"];
			Print[ P, OnElementsOf VolWire, Format Gmsh, File "pos/wire3d_P.pos"];
			Print[ J, OnElementsOf VolWire, Format Gmsh, File "pos/wire3d_J.pos"];

			Print[{r, d, meshSize, freq}, Format "r=%g, d=%g, ms=%g, freq=%g:", File > "output3d.txt"]; 

			Print[ Voltage, OnRegion SurWireBack, StoreInVariable $Voltage ];
			Print[ Current, OnRegion SurWireBack, StoreInVariable $Current ];

			Print[ {Re[$Current], Im[$Current]}, Format " I = %.8g + i*%.8g [A]", File > "output3d.txt"];
			Print[ {Re[$Voltage], Im[$Voltage]}, Format " V = %.8g + i*%.8g [V]", File > "output3d.txt" ]; 

			Print[ {$Psim=$Voltage*Conj[$Current]/2}, Format " P = %.8g [W]", File > "output3d.txt" ];

			Print[ {$Rsim=Re[$Voltage/$Current]}, Format " R = %.8g [Ohm]", File > "output3d.txt" ];

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ JexSqu, OnGlobal, StoreInVariable $JexSqu ];
			Print[ {Sqrt[$L2error/$JexSqu]}, Format " RelL2e = %.8g [1]", File > "output3d.txt" ];
		}
	}  
}
