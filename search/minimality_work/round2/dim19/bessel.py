# Bessel deficiency beta_x = 1 - sum_{y in N(x)} |G_xy|^2 for each event, and D(N(x)) vs c_x
from lib import *
for R in all_reals():
    G, adj = info(R)
    n = R.n
    beta = 1 - np.array([np.sum(np.abs(G[x, adj[x]])**2) for x in range(n)])
    print(R.name, "dim", R.V.shape[0], " beta min/max", beta.min().round(4), beta.max().round(4),
          " #beta~0:", int(np.sum(beta < 1e-9)), " mean beta per context:",
          [beta[R.I[k]].mean().round(4) for k in range(3)])
