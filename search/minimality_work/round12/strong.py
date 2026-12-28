"""The strong averaged model for contexts (10,10,11) of branch research/ghz31-32 (be3d0e3d) for degrees lo..hi, without its integer steps.
All families used here are stated on that branch without a restriction of the degrees; joint_squares and joint_correlation (degrees at most four) are left out.
Set UNEQUAL to the directory search/unequal of a checkout of that branch."""
import os,sys; sys.path.insert(0,os.environ['UNEQUAL'])
import joint,joint_angles,joint_strength,joint_quotient,joint_neighbors,joint_neighbor_projection,joint_frame,joint_neighbor_center,joint_neighbor_frame,joint_neighbor_root,joint_split,tt_high_residual,joint_rectangles,joint_rectangle_cov,joint_residual,joint_capacity,joint_simplex,joint_simplex_two,joint_simplex_energy,joint_edge_totals,mixed_low_reverse,joint_limits,joint_harmonic,joint_tensor
from joint_cert import A,C,count,terminal_tests
def model(lo,hi):
    s=joint.problem(A,lo,hi,refine='full',covariance='full',screen=True)
    joint_strength.apply(s); joint_quotient.apply(s); joint_neighbors.apply(s); joint_neighbors.weighted(s); joint_neighbor_projection.apply(s,quotient=True); joint_frame.apply(s); joint_neighbor_center.apply(s); joint_neighbor_frame.apply(s,lift=True)
    joint_neighbor_root.apply(s); joint_split.apply(s); s.dedup(); tt_high_residual.apply(s,complement=True); s.dedup()
    joint_rectangles.apply(s,'deficit'); joint_rectangles.split(s); joint_rectangle_cov.apply(s,mode='joint'); joint_residual.apply(s); s.dedup(); terminal_tests(s,flow=True)
    joint_capacity.apply(s); joint_angles.apply(s); base=joint_simplex.apply(s); extra=joint_simplex_two.apply(s,base); joint_simplex_energy.apply(s,base,extra); joint_edge_totals.apply(s); mixed_low_reverse.apply(s); joint_limits.apply(s,sign_gap=False); joint_harmonic.apply(s); joint_tensor.apply(s,'four'); s.dedup(); return s
