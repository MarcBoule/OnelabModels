# Shell and Rect transformation benchmarking

This directory contains 2D examples for studying the rectangular shell (called rect) and circular shell (called shell) transformations in [GetDP](https://getdp.info/). 

More specifically, the 2D potential flow is simulated for fixed cylinder in a moving fluid of infinite extent.


![IM](flow.png)

The relative L2 error norms for second order simulations are as follows:

| Mesh size | Shell | Rect |
| ---- | ---- | ---- |
| 0.5 cm | 0.00037825987 | 0.0024679176 |
| 0.15 cm | 3.5476079e-05 | 0.0023719136 |
| 0.05 cm | 3.9367608e-06 | 0.0023426732 |


Comments: The shell transformation seems to show a much better convergence than the rect transformation. When comparing the _phiDelta_ post-processing views of both test cases, the error seems greatest near the corners of the inner region of the rect case.

If any errors are observed in the above results and/or the simulation files, please open a github issue.
