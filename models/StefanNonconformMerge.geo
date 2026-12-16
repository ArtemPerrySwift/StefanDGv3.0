// Gmsh project created on Mon Nov 02 14:25:18 2026
SetFactory("OpenCASCADE");
//+
Line(1) = {3, 7};
//+
Line(2) = {7, 8};
//+
Line(3) = {8, 2};
//+
Line(4) = {2, 3};
//+
Line(5) = {3, 4};
//+
Line(6) = {4, 5};
//+
Line(7) = {5, 7};
//+
Line(8) = {5, 6};
//+
Line(9) = {6, 8};
//+
Line(10) = {6, 1};
//+
Line(11) = {2, 1};
//+
Line(12) = {1, 4};
//+
Line(13) = {16, 17};
//+
Line(14) = {17, 18};
//+
Line(15) = {18, 15};
//+
Line(16) = {15, 16};
//+
Line(17) = {16, 13};
//+
Line(18) = {13, 14};
//+
Line(19) = {14, 15};
//+
Line(20) = {14, 19};
//+
Line(21) = {19, 18};
//+
Line(22) = {13, 20};
//+
Line(23) = {20, 17};
//+
Line(24) = {20, 19};
//+
Curve Loop(1) = {5, 6, 7, -1};
//+
Plane Surface(1) = {1};
//+
Curve Loop(2) = {7, 2, -9, -8};
//+
Plane Surface(2) = {2};
//+
Curve Loop(3) = {10, -11, -3, -9};
//+
Plane Surface(3) = {3};
//+
Curve Loop(4) = {12, -5, -4, 11};
//+
Plane Surface(4) = {4};
//+
Curve Loop(5) = {1, 2, 3, 4};
//+
Plane Surface(5) = {5};
//+
Curve Loop(6) = {16, 17, 18, 19};
//+
Plane Surface(6) = {6};
//+
Curve Loop(7) = {6, 8, 10, 12};
//+
Plane Surface(7) = {7};
//+
Curve Loop(8) = {17, 22, 23, -13};
//+
Plane Surface(8) = {8};
//+
Curve Loop(9) = {15, -19, 20, 21};
//+
Plane Surface(9) = {9};
//+
Curve Loop(10) = {23, 14, -21, -24};
//+
Plane Surface(10) = {10};
//+
Curve Loop(11) = {15, 16, 13, 14};
//+
Plane Surface(11) = {11};
//+
Curve Loop(12) = {22, 24, -20, -18};
//+
Plane Surface(12) = {12};
//+
Line(25) = {10, 9};
//+
Line(26) = {9, 11};
//+
Line(27) = {11, 12};
//+
Line(28) = {12, 10};
//+
Curve Loop(13) = {27, 28, 25, 26};
//+
Surface(13) = {13};
//+
Surface Loop(1) = {7, 1, 4, 5, 2, 3};
//+
Volume(1) = {1};
//+
Surface Loop(2) = {8, 6, 11, 9, 12, 10};
//+
Volume(2) = {2};
//+
Line(29) = {23, 11};
//+
Line(30) = {22, 12};
//+
Line(31) = {24, 9};
//+
Line(32) = {21, 10};
//+
Line(33) = {10, 25};
//+
Line(34) = {12, 26};
//+
Line(35) = {11, 27};
//+
Line(36) = {9, 28};
//+
///
Line(37) = {23, 22}; // 2
//+
Line(38) = {24, 23}; // 7
//+
Line(39) = {24, 21}; // 8
//+
Line(40) = {21, 22}; // 9
///
Line(41) = {26, 27}; // 16
//+
Line(42) = {27, 28}; // 17
//+
Line(43) = {28, 25}; // 18
//+
Line(44) = {25, 26}; // 19
//+
Curve Loop(15) = {29, 27, -30, -37};
//+
Surface(14) = {15};
//+
Curve Loop(17) = {40, 30, 28, -32};
//+
Surface(15) = {17};
//+
Curve Loop(19) = {39, 32, 25, -31};
//+
Surface(16) = {19};
//+
Curve Loop(21) = {38, 29, -26, -31};
//+
Surface(17) = {21};
//+
Curve Loop(23) = {36, -42, -35, -26};
//+
Surface(18) = {23};
//+
Curve Loop(25) = {33, 44, -34, 28};
//+
Surface(19) = {25};
//+
Curve Loop(27) = {25, 36, 43, -33};
//+
Surface(20) = {27};
//+
Curve Loop(29) = {35, -41, -34, -27};
//+
Surface(21) = {29};
//+
Curve Loop(31) = {38, 37, -40, -39};
//+
Plane Surface(22) = {31}; //2
//+
Curve Loop(33) = {41, 42, 43, 44};
//+
Plane Surface(23) = {33}; //6
//+
Surface Loop(3) = {16, 17, 14, 15, 22, 13};
//+
Volume(3) = {3};
//+
Surface Loop(4) = {20, 18, 21, 19, 23, 13};
//+
Volume(4) = {4};
//+
Physical Surface("D:-2", 38) = {4};
//+
Physical Surface("D:20", 39) = {10};
//+
Physical Surface("S:0.0", 40) = {13};
//+
Physical Surface("C1", 41) = {2, 22};
//+
Physical Surface("C2", 42) = {6, 23};
//+
Physical Volume("M:S; 2.23;916.4;2046;", 43) = {1, 3};
//+
Physical Volume("M:L; 0.584;999.5;4200;", 44) = {2, 4};
