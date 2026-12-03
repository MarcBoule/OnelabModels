Include "cylinder_common.pro";
SetFactory("OpenCASCADE");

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

Mesh.HighOrderOptimize = 2; 
Mesh.ElementOrder = order;  

Field[1] = MathEval;
Field[1].F = Sprintf("sqrt((x-(%g))^2+(y-(%g))^2+(z-(%g))^2)", 0, 0, 0);
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].DistMin = rc; Field[2].SizeMin = meshSize; 
Field[2].DistMax = re; Field[2].SizeMax = meshSize*15;

Background Field = 2;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Color Black{ Surface{:};}
