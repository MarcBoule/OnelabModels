Include "induct_common.pro";
SetFactory("OpenCASCADE");

Disk(1) = {0,0,0, rs};
Disk(2) = {rt,0,0, rc};
Disk(3) = {0,0,0, rb};
Disk(4) = {0,0,0, re};
Rectangle(5) = {0,0,0, re,re};
BooleanIntersection{ Surface{5}; Delete; }{ Surface{1:4}; Delete; }

Physical Surface("Vol sphere",  100) = {1};
Physical Surface("Vol coil",    101) = {2};
Physical Surface("Vol vac int", 102) = {3};
Physical Surface("Vol vac ext", 103) = {4};

Physical Curve("Sur left", 121) = {2,7,10}; 
Physical Curve("Sur ext",  122) = {8};

Mesh.HighOrderOptimize = 2; 
Mesh.ElementOrder = order;  

Field[1] = MathEval;
Field[1].F = Sprintf("sqrt((x-(%g))^2+(y-(%g))^2+(z-(%g))^2)", 0, 0, 0);
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].DistMin = rs; Field[2].SizeMin = meshSize; 
Field[2].DistMax = re; Field[2].SizeMax = meshSize*25;

Field[3] = MathEval;
Field[3].F = Sprintf("sqrt((x-(%g))^2+(y-(%g))^2+(z-(%g))^2)", rt, 0, 0);
Field[4] = Threshold;
Field[4].InField = 3;
Field[4].DistMin = rc; Field[4].SizeMin = meshSize*1.5; 
Field[4].DistMax = re; Field[4].SizeMax = meshSize*25;

Field[5] = Min;
Field[5].FieldsList = {2, 4};
Background Field = 5;

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Color Black{ Surface{:};}
