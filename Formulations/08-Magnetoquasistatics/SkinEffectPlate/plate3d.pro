Include "plate_common.pro";

// Parameters
sigma = 58e6;      // Conductivity [S/m)]
freq = 1000;       // Frequency [1/s]
omega = 2*Pi*freq; // Angular frequency [1/s]
currMag = 5;       // Current phasor magnitude [A]
currPhase = Pi/3;  // Current phasor phase [rad]

// Constants
mu0  = 1.25663706127e-6; // Reference permeability [H/m]


Group {
	VolPlate      = #{100};
	VolVacuum     = #{101}; 
	SurTopBot     = #{120};
	SurVacFrontBack = #{121};
	SurLeftRight  = #{122};
	SurPlateBack  = #{123};
	SurPlateFront = #{124};

	VolAll        = #{VolPlate,VolVacuum};
	SurPlateFrontBack = #{SurPlateFront,SurPlateBack};
	SurDiriA      = #{SurTopBot,SurVacFrontBack,SurPlateFrontBack};
}


Function {
	currCplx[] = currMag*Complex[Cos[currPhase],Sin[currPhase]];
	// voltCplx[] = Complex[-0.00010577899,7.0449459e-05]; // solved in post,
	//  the value above with default parameters should produce a current of 
	//  approx currCplx in post when imposing voltCplx (via CstGV) instead of 
	//  currCplx (via CstI)
	
	// Utility values
	k[] = Sqrt[omega*sigma*mu0/2];
	K[] = Complex[1,1]*k[];
	
	// Exact current density as a function of position Y[]
	Jex[] = currCplx[] * K[]/(2*w) * (Cosh[K[]*Y[]]/Sinh[K[]*h/2]);

	// Exact resistance and exact active power (average real power)
	Rex[] = d*k[]/(2*w*sigma) * (Sinh[k[]*h]+Sin[k[]*h]) / (Cosh[k[]*h]-Cos[k[]*h]);
	Pex[] = 0.5*Rex[]*currMag^2;
}


Constraint {
	{ Name CstA; Case {
		{ Region SurDiriA; Value 0; }
	}}
	{ Name CstVref; Case {
		{ Region SurPlateFront; Value 0; }
	}}
	{ Name CstI; Case {
		{ Region SurPlateBack; Value currCplx[]; }
	}}
	{ Name CstV; Case {
		// { Region SurPlateBack; Value voltCplx[]; }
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
				Support VolPlate; Entity Auto[All, Not SurPlateBack]; }
			{ Name sr; NameOfCoef vr; Function BF_GroupOfNodes;
				Support VolPlate; Entity GroupsOfNodesOf[SurPlateBack]; }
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
		{ GeoElement Tetrahedron; NumberOfPoints 15; } // degree 5
	}}}}
	{ Name I2; Case {{ Type Gauss; Case {
		{ GeoElement Tetrahedron; NumberOfPoints 29; } // degree 6
	}}}}
}


Formulation {
	{ Name MagFrm; Type FemEquation;
		Quantity {
			{ Name a; Type Local; NameOfSpace Hcurl_A; }
			{ Name v; Type Local; NameOfSpace Hgrad_V; }
			{ Name Current; Type Global; NameOfSpace Hgrad_V[Current]; }
			{ Name Voltage; Type Global; NameOfSpace Hgrad_V[Voltage]; }
		}
		Equation { 
			// Electrokinetic:
			Integral {[ sigma * Dof{d v}, {d v} ];
				In VolPlate; Integration I1; }
			Integral {[ Complex[0,1] * omega * sigma * Dof{a}, {d v} ];
				In VolPlate; Integration I1; }
			GlobalTerm { [ -Dof{Current}, {Voltage} ]; In SurPlateBack; } 
			// Negative sign above is because we want inward current on SurPlateBack
			
			// Magnetic:
			Integral {[ 1/mu0 * Dof{d a}, {d a} ];
				In VolAll; Integration I1; }
			Integral {[ sigma * Dof{d v}, {a} ];
				In VolPlate; Integration I1; }
			Integral {[ Complex[0,1] * omega* sigma * Dof{a}, {a} ];
				In VolPlate; Integration I1; }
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
				In VolPlate; }}
			}
			{ Name J; Value {Term {
				[ Norm[sigma*(-Complex[0,1]*omega*{a} -{d v})] ]; 
				// sigma*|E|
				In VolPlate; }}
			}
			{ Name Voltage; Value {Term {
				[ {Voltage} ];
				In SurPlateBack; }}
			}
			{ Name Current; Value {Term { 
				[ {Current} ]; 
				In SurPlateBack; }}
			}
			{ Name L2error; Value {Integral {
				[ SquNorm[Vector[0,0,1]*Jex[]-
					sigma*(-Complex[0,1]*omega*{a} -{d v})] 
				]; // square root in PostOperation
				In VolPlate; Integration I2; }}
			}
			{ Name JexSqu; Value {Integral {
				[ SquNorm[Jex[]] ];
				In VolPlate; Integration I1; }}
			}
		}
	}
}


PostOperation {
	{ Name PostMain; NameOfPostProcessing Post;
		Format Table;
		Operation {
			Print[ Bre, OnElementsOf VolAll, Format Gmsh, File "pos/plate3d_Bre.pos"];
			Print[ Bim, OnElementsOf VolAll, Format Gmsh, File "pos/plate3d_Bim.pos"];
			Print[ P, OnElementsOf VolPlate, Format Gmsh, File "pos/plate3d_P.pos"];
			Print[ J, OnElementsOf VolPlate, Format Gmsh, File "pos/plate3d_J.pos"];

			Print[{w, h, d, meshSize, freq}, Format "w=%g, h=%g, d=%g, ms=%g, freq=%g:", File > "output3d.txt"];

			Print[ Voltage, OnRegion SurPlateBack, StoreInVariable $Voltage ];
			Print[ Current, OnRegion SurPlateBack, StoreInVariable $Current ];

			Print[ {Re[$Current], Im[$Current]}, Format " I = %.8g + i*%.8g [A]", File > "output3d.txt"];
			Print[ {Re[$Voltage], Im[$Voltage]}, Format " V = %.8g + i*%.8g [V]", File > "output3d.txt" ]; 

			Print[ {$Psim=$Voltage*Conj[$Current]/2, $Pex=Pex[], ($Psim-$Pex)/$Pex*10^6}, Format " P = %.8g [W] (analyt %.8g, %.3g ppm)", File > "output3d.txt" ];

			Print[ {$Rsim=Re[$Voltage/$Current], $Rex=Rex[], ($Rsim-$Rex)/$Rex*10^6}, Format " R = %.8g [Ohm] (analyt %.8g, %.3g ppm)", File > "output3d.txt" ];

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ JexSqu, OnGlobal, StoreInVariable $JexSqu ];
			Print[ {Sqrt[$L2error/$JexSqu]}, Format " RelL2e = %.8g [1]", File > "output3d.txt" ]; 
		}
	}  
}
