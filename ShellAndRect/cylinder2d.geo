Include "cylinder_common.pro";
SetFactory("OpenCASCADE");

If (shell == 1)

	Disk(1) = {ox,0,0, rc};
	Disk(2) = {0,0,0, rb};
	BooleanDifference{ Surface{2}; Delete; }{ Surface{1}; Delete; }
	Disk(3) = {0,0,0, re};
	BooleanFragments{ Surface{3}; Delete; }{ Surface{2}; Delete; }
	Delete{ Surface{4}; }

	Rectangle(4) = {-re-rc,-re-rc,0, (re+rc)*2,re+rc};
	BooleanDifference{ Surface{2:3}; Delete; }{ Surface{4}; Delete; }

	Physical Surface("Vol int", 101) = {2};
	Physical Surface("Vol ext", 102) = {3};

	Physical Curve("Sur cyl", 121) = {2}; ReverseMesh Curve {2};
	Physical Curve("Sur ext", 122) = {7};

Else // Rect

	Disk(1) = {0,0,0, rc};
	Rectangle(2) = {-rb,-rb,0, rb*2,rb};
	BooleanDifference{ Surface{1}; Delete; }{ Surface{2}; Delete; }

	Rectangle(2) = {-rb,0,0, rb*2,rb};
	Rectangle(3) = {-re,0,0, re*2,re};
	BooleanFragments{ Surface{2:3}; Delete; }{ Surface{1}; Delete; }

	Delete{ Surface{1,3}; }
	Delete{ Line{12};}

	Line(13) = {7,1}; // out to in left
	Line(14) = {3,9}; // in to out right

	Curve Loop(15) = {11,7,13,1}; Plane Surface(3) = {15};
	Curve Loop(17) = {13,8,14,2}; Plane Surface(4) = {17};
	Curve Loop(19) = {3,14,9,10}; Plane Surface(5) = {19};

	Physical Surface("Vol int", 101) = {2};
	Physical Surface("Vol extX", 102) = {3,5};
	Physical Surface("Vol extY", 103) = {4};

	Physical Curve("Sur cyl", 121) = {5}; ReverseMesh Curve {5};
	Physical Curve("Sur ext", 122) = {7:9};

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
