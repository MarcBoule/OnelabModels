# Shell and Rect transformation benchmarking

This directory contains 2D examples for studying the rectangular shell (called rect) and circular shell (called shell) transformations in [GetDP](https://getdp.info/). 

More specifically, the 2D potential flow is simulated for a fixed cylinder in a moving fluid of infinite extent.


![IM](flow.png)

The relative L2 error norms for second order simulations are as follows:

| Mesh size | Shell | Rect |
| ---- | ---- | ---- |
| 0.5 cm | 0.00052113349 | 0.00034417386 |
| 0.15 cm | 4.8757575e-05 | 3.1622863e-05 |
| 0.05 cm | 5.4203393e-06 | 3.5059569e-06 |


Comments: The rect transformation seems to be a bit better than the shell transformation in this test case, although both show good convergence.

If any errors are observed in the above results and/or the simulation files, please open a github issue.
