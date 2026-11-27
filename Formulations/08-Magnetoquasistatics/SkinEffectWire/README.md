# Skin Effect - Wire
This folder contains 2D and 3D examples for the skin effect present when a current flows in a round copper wire. 

Notes:

1. The exact solution is based on section 14.4 in "_Introductory Engineering Electromagnetics_", by Branko D. Popovic, Addison-Wesley, 1971.
1. Includes computation of the relative L2 error norm;
1. The geometrical order is set to 2 (when order=2) in order to that that second order basis functions must only be explicitly added to Form1 function spaces when order=2, and that they are automatically added for Form0 and Form1P function spaces.

![IM](SkinEffectWire.png)
