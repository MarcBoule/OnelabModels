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
	{ Name CstV; Case {
		{ Region SurWireFront; Value 0; }
	}}
	{ Name CstI; Case {
		{ Region SurWireBack; Value 1/coef * currMag*Complex[Cos[currPhase],Sin[currPhase]]; }
	}}
	{ Name CstGaugeA; Case {
		{ Region VolAll; SubRegion SurDiriA; Value 0; }
	}}
}


FunctionSpace {
	{ Name Hcurl; Type Form1;
		BasisFunction {
			{ Name se;  NameOfCoef ae;  Function BF_HcurlLegendreNoGrad; Order order;    
				Support VolAll; }
		}
		Constraint {
			{ NameOfCoef ae; NameOfConstraint CstA; }
			{ NameOfCoef ae; EntityType EdgesOfTreeIn; 
				EntitySubType StartingOn; NameOfConstraint CstGaugeA; }
		}
	}
	{ Name Hgrad; Type Form0;
		BasisFunction {
			{ Name sn;  NameOfCoef vn; Function BF_H1Legendre; Order order;    
				Support VolWire; Entity Auto[All, Not SurWireBack]; }
			{ Name sr; NameOfCoef vr; Function BF_GroupOfNodes;
				Support VolWire; Entity GroupsOfNodesOf[SurWireBack]; }
		}
		GlobalQuantity {
			{ Name Voltage; Type AliasOf; NameOfCoef vr; }
			{ Name Current; Type AssociatedWith; NameOfCoef vr; }
		}
		Constraint {
			{ NameOfCoef vn; NameOfConstraint CstV; }
			{ NameOfCoef Current; EntityType GroupsOfNodesOf; NameOfConstraint CstI; }
		}
	}
}


Formulation {
	{ Name MagFrm; Type FemEquation;
		Quantity {
			{ Name a; Type Local; NameOfSpace Hcurl; }
			{ Name v; Type Local; NameOfSpace Hgrad; }
			{ Name Voltage; Type Global; NameOfSpace Hgrad[Voltage]; }
			{ Name Current; Type Global; NameOfSpace Hgrad[Current]; }
		}
		Equation {
			// Electrokinetic:
			Integral {[ sigma * Dof{d v}, {d v} ];
				In VolWire; }
			Integral {[ Complex[0,1] * omega * sigma * Dof{a}, {d v} ];
				In VolWire; }	
			GlobalTerm { [ -Dof{Current}, {Voltage} ]; In SurWireBack; }
			// Negative sign above is because we want inward current on SurWireBack			
			
			// Magnetic:
			Integral {[ 1/mu0 * Dof{d a}, {d a} ];
				In VolAll; }
			Integral {[ Complex[0,1] * omega* sigma * Dof{a}, {a} ];
				In VolWire; }
			Integral {[ sigma * Dof{d v}, {a} ];
				In VolWire; }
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
			{ Name Vrms; Value {Term { 
				[ {Voltage} / Sqrt[2] ];
				In SurWireBack; }}
			}
			{ Name Irms; Value {Term { 
				[ coef* {Current} / Sqrt[2] ]; 
				In SurWireBack; }}
			}
			{ Name L2error; Value {Integral { 
				[ SquNorm[Vector[0,0,1]*Jex[]-
					sigma*(-Complex[0,1]*omega*{a} -{d v})] 
				]; // square root in PostOperation
				In VolWire; }}
			}
			{ Name JexSqu; Value {Integral {
				[ SquNorm[Jex[]] ];
				In VolWire; }}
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

			Print[{r, d, meshSize, order, freq}, Format "r=%g, d=%g, ms=%g, o=%g, freq=%g:", File > "output3d.txt"]; 

			Print[ Vrms, OnRegion SurWireBack, StoreInVariable $Vrms ];
			Print[ Irms, OnRegion SurWireBack, StoreInVariable $Irms ];

			Print[ {Re[$Irms], Im[$Irms]}, Format " I = %.8g + i*%.8g [A] (RMS)", File > "output3d.txt"];
			Print[ {Re[$Vrms], Im[$Vrms]}, Format " V = %.8g + i*%.8g [V] (RMS)", File > "output3d.txt" ]; 

			Print[ {$Psim=$Vrms*Conj[$Irms]}, Format " P = %.8g [W]", File > "output3d.txt" ];

			Print[ {$Rsim=Re[$Vrms/$Irms]}, Format " R = %.8g [Ohm]", File > "output3d.txt" ];

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ JexSqu, OnGlobal, StoreInVariable $JexSqu ];
			Print[ {Sqrt[$L2error/$JexSqu]}, Format " RelL2e = %.8g [1]", File > "output3d.txt" ];
		}
	}  
}
