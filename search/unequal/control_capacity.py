"""Integer controls and endpoint identities for the common-neighbor capacities."""

from itertools import permutations
from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify
import joint_capacity


def positive(case):
    sizes, gram = case()
    contexts = [range(sum(sizes[:i]), sum(sizes[: i + 1])) for i in range(3)]
    for a, b, c in permutations(contexts):
        for i in a:
            for j in b:
                assert bool(gram[i][j]) != any(gram[i][k] and gram[j][k] for k in c)
    _, s, values = instance(sizes, gram)
    joint_capacity.apply(s)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        positive(case)
