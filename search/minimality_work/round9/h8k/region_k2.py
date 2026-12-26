# round9/h8k: numerical guidance for the k = 2 region left open by K2-CLOSE-EX:
# chi_X^2 (6 + nu_X) >= 1 for X = Y and Z, with 3.101(g) chi_X^2 <= 4 nu_X'(1 - nuY - nuZ)/(1 - nu_X) and omega_X <= 1.
import numpy as np
N = 2000; g = (np.arange(N) + 0.5) / N
nY, nZ = np.meshgrid(g, g, indexing='ij'); ok = nY + nZ < 1
cY = np.minimum(4 * nZ * (1 - nY - nZ) / (1 - nY), 1 - nY); cZ = np.minimum(4 * nY * (1 - nY - nZ) / (1 - nZ), 1 - nZ)
openr = ok & (cY * (6 + nY) >= 1) & (cZ * (6 + nZ) >= 1)
print("open fraction of the (nuY, nuZ) triangle: %.4f" % (openr.sum() / ok.sum()))
print("min nu_Y on open region %.5f (bound (1-sqrt(6/7))/2 = %.5f)" % (nY[openr].min(), (1 - np.sqrt(6 / 7)) / 2))
print("max nuY + nuZ on open region %.5f (bound 27/28 = %.5f)" % ((nY + nZ)[openr].max(), 27 / 28))
print("min max-chi^2 bound: min over open region of 4 nu'(1-nuY-nuZ)/(1-nu) for Y: %.5f (>= 1/7 = %.5f)" % (cY[openr].min(), 1 / 7))
