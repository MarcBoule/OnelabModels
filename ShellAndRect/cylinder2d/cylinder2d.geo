Include "cylinder_common.pro";
SetFactory("OpenCASCADE");

If (shell == 1)

	Disk(1) = {ox,0,0, rc};
	Rectangle(2) = {-re,-re,0, (re)*2,re};
	Disk(3) = {0,0,0, rb};
	Disk(4) = {0,0,0, re};
	BooleanDifference{ Surface{3,4}; Delete; }{ Surface{1,2}; Delete; }

	Physical Surface("Vol int", 101) = {3};
	Physical Surface("Vol ext", 102) = {4};

	Physical Curve("Sur cyl", 121) = {6}; ReverseMesh Curve {6};
	Physical Curve("Sur ext", 122) = {4};

Else // Rect

	Disk(1) = {ox,0,0, rc};
	Rectangle(2) = {-rb,0,0, rb*2,rb};
	Rectangle(3) = {-re,0,0, re*2,re};
	BooleanDifference{ Surface{2}; Delete; }{ Surface{1}; }
	BooleanDifference{ Surface{3}; Delete; }{ Surface{1}; Delete; }
	
	Line(41) = {17,12}; // out to in left
	Line(42) = {18,13}; // in to out right
	
	BooleanFragments{ Surface{3}; Delete; }{ Surface{2}; Curve{41,42}; Delete; }

	Physical Surface("Vol int", 101) = {2};
	Physical Surface("Vol extX", 102) = {3,4};
	Physical Surface("Vol extY", 103) = {5};

	Physical Curve("Sur cyl", 121) = {51}; ReverseMesh Curve {51};
	Physical Curve("Sur ext", 122) = {44,47,50};

EndIf


Mesh.HighOrderOptimize = 2; 
Mesh.ElementOrder = order;  

Field[1] = MathEval;
Field[1].F = Sprintf("sqrt((x-(%g))^2+(y-(%g))^2+(z-(%g))^2)", ox, 0, 0);
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].DistMin = rc; Field[2].SizeMin = meshSize; 
Field[2].DistMax = re; Field[2].SizeMax = meshSize*15;
// Field[2].DistMin = rc; Field[2].SizeMin = meshSize*2.5; // for flow.png
// Field[2].DistMax = re; Field[2].SizeMax = meshSize*2.5; // for flow.png

Background Field = 2;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Color Black{ Surface{:};}
