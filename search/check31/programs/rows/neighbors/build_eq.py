"""All equations of the full certificate model of one case (to test the meaning of the coordinates)."""
import sys, pickle
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
sys.path.insert(0, R)
sys.dont_write_bytecode = True
import joint_five
case = sys.argv[1]
s = joint_five.base(case)
with open(f"eq_{case}.pkl", "wb") as f:
    pickle.dump({"ids": list(s.ids), "eq": [dict(x) for x in s.eq]}, f)
print(case, len(s.ids), len(s.eq))
