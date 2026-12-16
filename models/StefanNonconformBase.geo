// Gmsh project created on Mon Nov 02 11:06:26 2026
SetFactory("OpenCASCADE");
//+
farSize = 0.5;
frontSize = 0.1;
//+
Point(1) = {0, 0, 0, farSize};
//+
Point(2) = {0, 1, 0, farSize};
//+
Point(3) = {0, 1, 1, farSize};
//+
Point(4) = {0, 0, 1, farSize};
//+
Translate {0.5, 0, 0} {
  Duplicata { Point{4}; Point{1}; Point{3}; Point{2}; }
}
//+
Point(9) = {1, 0, 1, frontSize };
//+
Point(10) = {1, 0, 0, frontSize };
//+
Point(11) = {1, 1, 1, frontSize };
//+
Point(12) = {1, 1, 0, frontSize };
//+
//Translate {1, 0, 0} {
//  Duplicata { Point{4}; Point{1}; Point{3}; Point{2}; }
//}
//+
Translate {1.5, 0, 0} {
  Duplicata { Point{4}; Point{1}; Point{2}; Point{3}; }
}
//+
Translate {10, 0, 0} {
  Duplicata { Point{3}; Point{2}; Point{1}; Point{4}; }
}
//+
Point(21) = {0.5, 0, 0, frontSize}; // 6
//+
Point(22) = {0.5, 1, 0, frontSize}; // 8
//+
Point(23) = {0.5, 1, 1, frontSize}; // 7
//+
Point(24) = {0.5, 0, 1, frontSize}; // 5
//+
Point(25) = {1.5, 0, 0, frontSize}; // 14
//+
Point(26) = {1.5, 1, 0, frontSize}; // 15
//+
Point(27) = {1.5, 1, 1, frontSize}; // 16
//+
Point(28) = {1.5, 0, 1, frontSize}; // 13

Physical Point("S:1:0", 37) = {10, 11, 12, 9};
