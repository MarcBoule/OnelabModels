cm = 1e-2;

order = 2;

DefineConstant[
  shell = {0, Choices{0,1}, Name "Input/1Shell transform"}
];

ox = 0*cm;   // Sphere offset in x
rs = 10*cm;  // Sphere radius
rb = 40*cm;  // Inner boundary radius
re = 2*rb;   // Exterior boundary radius

meshSize = 0.5*cm;
