from sdp_multi import solve
for typ in ("out", "in"):
    for m in range(1, 9):
        miss = [(0, "Y", i) if typ == "out" else (i, "Y", 0) for i in range(1, m+1)]
        st, v, c = solve(m+1, miss)
        print("star %s, %d leaves: %s min total u = %.4f  center u %.3f leaf u %.4f" % (typ, m, st, m+1-9*v, 1-9*c[0], 1-9*c[1]), flush=True)
m, miss = 4, [(0,"Y",1),(1,"Y",2),(2,"Y",0),(0,"Y",3),(1,"Y",3),(2,"Y",3)]
st, v, c = solve(m, miss); print("K4 (cyclic triangle -> sink) %.4f" % (m-9*v))
m, miss = 4, [(0,"Y",1),(1,"Y",2),(2,"Y",3),(3,"Y",0),(0,"Y",2),(1,"Y",3)]
st, v, c = solve(m, miss); print("K4 (strong) %.4f" % (m-9*v))
