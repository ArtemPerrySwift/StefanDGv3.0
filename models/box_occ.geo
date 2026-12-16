// Gmsh project created on Fri Jul 04 19:53:35 2025
SetFactory("OpenCASCADE");
//+
Box(1) = {0, 0, 0, 1, 1, 1};
//+
MeshSize{ PointsOf{ Volume{1}; } } = 0.25;
//+
Physical Volume("M:L; 1;0.0;0.0;", 14) = {1};
//+
Physical Surface("D:0.0", 15) = {1};
//+
Physical Surface("D:1.0", 16) = {2};