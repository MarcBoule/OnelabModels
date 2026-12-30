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
	VolPlate  = #{100}; 
	VolVacuum = #{101};
	SurTopBot = #{120};

	VolAll = #{VolPlate, VolVacuum};
}


Function {
	currCplx[] = currMag*Complex[Cos[currPhase],Sin[currPhase]];
	// voltCplx[] = Complex[-0.00010577898,7.0449547e-05]; // solved in post,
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
		{ Region SurTopBot; Value 0; }
	}}
	{ Name CstI; Case {
		{ Region VolPlate; Value currCplx[]; }
	}}
	{ Name CstGV; Case {
		// Since we chose to discretize grad(V), this constraint
		// must actually be the longitudinal potential difference 
		// divided by the length (called d here)
		//
		// { Region VolPlate; Value -voltCplx[]/d; }
	}}
}


FunctionSpace {
	{ Name Hcurl_A; Type Form1P;
		BasisFunction {
			{ Name sn; NameOfCoef an; Function BF_PerpendicularHcurlLegendre; Order 2;
				Support VolAll; }
		}
		Constraint {
			{ NameOfCoef an; NameOfConstraint CstA; }
		}
	}
	{ Name Hcurl_GradV; Type Form1P; 
		BasisFunction {
			{ Name sr; NameOfCoef dvr; Function BF_RegionZ;
				Support VolPlate; Entity VolPlate; }
		}
		GlobalQuantity {
			{ Name GradVoltage; Type AliasOf; NameOfCoef dvr; }
			{ Name Current; Type AssociatedWith; NameOfCoef dvr; }
		}
		Constraint {
			// Impose only one of the two constraints below
			{ NameOfCoef Current; EntityType Region; NameOfConstraint CstI; }
			// { NameOfCoef GradVoltage; EntityType Region; NameOfConstraint CstGV; }
		}
	}
}


Integration {
	{ Name I1; Case {{ Type Gauss; Case {
		{ GeoElement Triangle; NumberOfPoints 7; } // degree 5
	}}}}
	{ Name I2; Case {{ Type Gauss; Case {
		{ GeoElement Triangle; NumberOfPoints 12; } // degree 6
	}}}}
}


Formulation {
	{ Name MagFrm; Type FemEquation;
		Quantity {
			{ Name a;  Type Local; NameOfSpace Hcurl_A; }
			{ Name dv; Type Local; NameOfSpace Hcurl_GradV; }
			{ Name GradVoltage; Type Global; NameOfSpace Hcurl_GradV[GradVoltage]; }
			{ Name Current; Type Global; NameOfSpace Hcurl_GradV[Current]; }
		}
		Equation {
			// Electrokinetic:
			Integral {[ sigma * Dof{dv}, {dv} ];
				In VolPlate; Integration I1; }
			Integral {[ Complex[0,1] * omega* sigma * Dof{a}, {dv} ];
				In VolPlate; Integration I1; }
			GlobalTerm { [ Dof{Current}, {GradVoltage} ]; In VolPlate; }

			// Magnetic:
			Integral {[ 1/mu0 * Dof{d a}, {d a} ];
				In VolAll; Integration I1; }
			Integral {[ sigma * Dof{dv}, {a} ];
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
				[ 0.5* sigma*SquNorm[-Complex[0,1]*omega*{a} -{dv}] ];
				// 0.5*sigma*|E|^2, average power hence 0.5 factor
				In VolPlate; }}
			}
			{ Name J; Value {Term {
				[ Norm[sigma*(-Complex[0,1]*omega*{a} -{dv})] ]; 
				// sigma*|E|
				In VolPlate; }}
			}
			{ Name Voltage; Value {Term { 
				[ -d*{GradVoltage} ];
				In VolPlate; }}
			}
			{ Name Current; Value {Term { 
				[ {Current} ]; 
				In VolPlate; }}
			}
			{ Name L2error; Value {Integral {
				[ SquNorm[Vector[0,0,1]*Jex[]-
					sigma*(-Complex[0,1]*omega*{a} -{dv})] 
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
			Print[ Bre, OnElementsOf VolAll, Format Gmsh, File "pos/plate2d_Bre.pos"];
			Print[ Bim, OnElementsOf VolAll, Format Gmsh, File "pos/plate2d_Bim.pos"];
			Print[ P, OnElementsOf VolPlate, Format Gmsh, File "pos/plate2d_P.pos"];
			Print[ J, OnElementsOf VolPlate, Format Gmsh, File "pos/plate2d_J.pos"];

			Print[{w, h, d, meshSize, freq}, Format "w=%g, h=%g, d=%g, ms=%g, freq=%g:", File > "output2d.txt"];

			Print[ Voltage, OnRegion VolPlate, StoreInVariable $Voltage ];
			Print[ Current, OnRegion VolPlate, StoreInVariable $Current ];

			Print[ {Re[$Current], Im[$Current]}, Format " I = %.8g + i*%.8g [A]", File > "output2d.txt"];
			Print[ {Re[$Voltage], Im[$Voltage]}, Format " V = %.8g + i*%.8g [V]", File > "output2d.txt" ]; 

			Print[ {$Psim=$Voltage*Conj[$Current]/2, $Pex=Pex[], ($Psim-$Pex)/$Pex*10^6}, Format " P = %.8g [W] (analyt %.8g, %.3g ppm)", File > "output2d.txt" ];

			Print[ {$Rsim=Re[$Voltage/$Current], $Rex=Rex[], ($Rsim-$Rex)/$Rex*10^6}, Format " R = %.8g [Ohm] (analyt %.8g, %.3g ppm)", File > "output2d.txt" ];

			Print[ L2error, OnGlobal, StoreInVariable $L2error ];
			Print[ JexSqu, OnGlobal, StoreInVariable $JexSqu ];
			Print[ {Sqrt[$L2error/$JexSqu]}, Format " RelL2e = %.8g [1]", File > "output2d.txt" ];
		}
	}  
}
