"""A second sharp spectral inequality for two tens. See JOINT_SPECTRAL.md."""

from joint_spectral import frame_trace

POLYNOMIAL = (0, 29, 0, -100, -1, 84, 25)


def apply(s):
    if s.context_sizes in ((10, 10, 11), (10, 10, 12)):
        n = len(s.ids)
        bound = 148 + 11 * (s.context_sizes[2] - 11)
        s.pos.append(2 * bound * s.one - frame_trace(s, POLYNOMIAL))
        if n != len(s.ids):
            raise ValueError("Requires root words through length six")
