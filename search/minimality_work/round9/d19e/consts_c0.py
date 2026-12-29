# Constants of D19E-C0: K(c_a) = 2 / min(phi(mu_2), phi(mu_4)), mu_2 = (2/9)/(1-c_a), mu_4 = (4/9-c_a)/(1-c_a),
# phi(mu) = (1-3mu)^2/(4mu(1-mu)); exact rationals.
from fractions import Fraction as F
phi = lambda m: (1-3*m)**2/(4*m*(1-m))
for ca in [F(1,25), F(1,50), F(1,100), F(1,200), F(1,326), F(0)]:
    m2 = F(2,9)/(1-ca); m4 = (F(4,9)-ca)/(1-ca)
    p2, p4 = phi(m2), phi(m4); K = 2/min(p2, p4)
    print("c_a = %-6s phi(mu_2) = %.5f phi(mu_4) = %.5f  K = %s = %.4f" % (ca, float(p2), float(p4), K if ca == F(1,25) else '', float(K)))
