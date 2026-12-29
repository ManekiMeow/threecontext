"""Certified randomness from H33 under the exclusivity assumption (see randomness.md).

Run from the repository root:  python3 applications/randomness.py
"""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from H33.h33 import graph
from thetabody import event_range, guess, guess_sym

bits = lambda g: -np.log2(g)
VS = [1, 0.9999, 0.999, 0.995, 0.99, 0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3]


def h33():
    labels, adj, G = graph()
    A, B, C = list(range(9)), list(range(9, 21)), list(range(21, 33))
    p_ideal = np.r_[np.full(9, 1 / 9), np.full(24, 1 / 12)]
    print("H33.  Largest and smallest event probability over all realizations with S = 3")
    for name, i in [("point", 0), ("line", 9)]:
        print(f"  {name}: max {event_range(adj, i, 3):.6f}  min {event_range(adj, i, 3, 'min'):.6f}")
    print("\nH33.  Guessing probability from the score S alone (white noise: S = 1.65 + 1.35 v)")
    print("     v        S     Pg(points)  bits   Pg(lines)  bits")
    for v in VS + [7 / 27]:
        s = 1.65 + 1.35 * v
        gA, gB = guess_sym(adj, [A, B, C], A, s=s), guess_sym(adj, [A, B, C], B, s=s)
        print(f"  {v:7.4f}  {s:7.4f}   {gA:8.5f}  {bits(gA):6.3f}   {gB:8.5f}  {bits(gB):6.3f}")
    print("\nH33.  Guessing probability from the full behaviour p = v p_ideal + (1 - v)/20")
    print("     v      Pg(points)  bits   Pg(lines)  bits")
    for v in VS:
        p = v * p_ideal + (1 - v) / 20
        gA, gB = guess_sym(adj, [A, B, C], A, p_obs=p), guess_sym(adj, [A, B, C], B, p_obs=p)
        print(f"  {v:7.4f}   {gA:8.5f}  {bits(gA):6.3f}   {gB:8.5f}  {bits(gB):6.3f}")


def kcbs():
    """The five-event KCBS test in the same model, for comparison.  Events i and i+1 are exclusive; a context is
    such a pair, with outcomes i, i+1 and 'neither'.  White noise on a qutrit: p_i = v/sqrt5 + (1 - v)/3."""
    adj = np.zeros((5, 5), dtype=int)
    for i in range(5):
        adj[i, (i + 2) % 5] = adj[(i + 2) % 5, i] = 1          # non-exclusive pairs
    print("\nKCBS.  Guessing probability for one context, from the score and from the full behaviour")
    print("     v        S     Pg(score)  bits   Pg(full)  bits")
    for v in VS:
        p = np.full(5, v / np.sqrt(5) + (1 - v) / 3)
        g1, g2 = guess(adj, [0, 1], s=p.sum()), guess(adj, [0, 1], p_obs=p)
        print(f"  {v:7.4f}  {p.sum():7.4f}   {g1:8.5f}  {bits(g1):6.3f}   {g2:8.5f}  {bits(g2):6.3f}")


if __name__ == "__main__":
    h33(); kcbs()
