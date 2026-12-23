Include "sphere_common.pro";
SetFactory("OpenCASCADE");

If (shell == 1)

	Sphere(1) = {ox,0,0, rs, -Pi/2, Pi/2, Pi/2};
	Sphere(2) = {0,0,0, rb, -Pi/2, Pi/2, Pi/2};
	Sphere(3) = {0,0,0, re, -Pi/2, Pi/2, Pi/2};
	BooleanDifference{ Volume{2,3}; Delete; }{ Volume{1}; Delete; }
	
	Rotate {{0,1,0}, {0,0,0}, Pi/2} { Volume{2:3}; }
	
	Physical Volume("Vol int", 101) = {2};
	Physical Volume("Vol ext", 102) = {3};

	Physical Surface("Sur sph", 121) = {1}; //ReverseMesh Surface {1};
	Physical Surface("Sur ext", 122) = {2};

Else // Rect

	Sphere(1) = {ox,0,0, rs, -Pi/2, Pi/2, Pi/2};
	Rotate {{0,1,0}, {0,0,0}, Pi/2} { Volume{1}; }
	Box(2) = {-rb,0,0, rb*2,rb,-rb};
	Box(3) = {-re,0,0, re*2,re,-re};
	BooleanDifference{ Volume{2}; Delete; }{ Volume{1}; }
	BooleanDifference{ Volume{3}; Delete; }{ Volume{1}; Delete; }
	
	Line(61) = {28,20}; // bot left out to in
	Line(62) = {30,22}; // top left diag out to in
	Line(63) = {32,24}; // bot right out to in
	Line(64) = {34,26}; // top right diag out to in
	Line(65) = {29,21}; // front left out to in
	Line(66) = {33,25}; // front right out to in

	Curve Loop(71) = {45,65,32,62}; Plane Surface(31) = {71}; // up bowl left
	Curve Loop(72) = {53,62,40,64}; Plane Surface(32) = {72}; // up bowl back
	Curve Loop(73) = {64,41,66,54}; Plane Surface(33) = {73}; // up bowl right
	Curve Loop(74) = {61,33,62,46}; Plane Surface(34) = {74}; // vert back left
	Curve Loop(75) = {64,42,63,55}; Plane Surface(35) = {75}; // vert back right
	
	BooleanFragments{ Volume{3}; Delete; }{ Volume{2}; Surface{31:35}; Delete; }

	Physical Volume("Vol int", 101) = {2};
	Physical Volume("Vol extX", 102) = {3,6};
	Physical Volume("Vol extY", 103) = {4};
	Physical Volume("Vol extZ", 104) = {5};

	Physical Surface("Sur sph", 121) = {1}; //ReverseMesh Curve {1};
	Physical Surface("Sur ext", 122) = {36,39,41,43};

EndIf


Mesh.HighOrderOptimize = 2; 
Mesh.ElementOrder = order;  

Field[1] = MathEval;
Field[1].F = Sprintf("sqrt((x-(%g))^2+(y-(%g))^2+(z-(%g))^2)", ox, 0, 0);
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].DistMin = rs; Field[2].SizeMin = meshSize; 
Field[2].DistMax = re; Field[2].SizeMax = meshSize*15;

Background Field = 2;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Color Black{ Surface{:};}
