# All triangle-free vertex-transitive graphs on NV vertices with degree DMIN..DMAX.
# Every vertex-transitive graph is a union of self-paired orbital classes of a transitive group, so running over the
# library of transitive groups of degree NV (GAP package transgrp; 5712 groups for NV = 30, 162 for NV = 33) gives all
# of them, Cayley or not, usually many times.  Output: one line "group-index group-order adjacency-lists" per graph.
#   NV=30 DMIN=2 DMAX=10 OUT=vt30.txt gap -q search/vt_enumerate.g      (about 20 s)
LoadPackage("transgrp");
env := GAPInfo.SystemEnvironment;
NV := Int(env.NV); DMIN := Int(env.DMIN); DMAX := Int(env.DMAX);
out := OutputTextFile(env.OUT, false);
SetPrintFormattingStatus(out, false);
total := 0;
for idx in [1..NrTransitiveGroups(NV)] do
  G := TransitiveGroup(NV, idx);
  S := Stabilizer(G, 1);
  orbs := Orbits(S, [2..NV]);
  rep := [()];
  for x in [2..NV] do rep[x] := RepresentativeAction(G, 1, x); od;
  which := [];
  for i in [1..Length(orbs)] do for x in orbs[i] do which[x] := i; od; od;
  # the suborbit paired with the one containing x = 1^g contains 1^(g^-1)
  pair := List(orbs, o -> which[1^(rep[o[1]]^-1)]);
  classes := [];
  for i in [1..Length(orbs)] do
    if pair[i] = i then Add(classes, Set(orbs[i]));
    elif pair[i] > i then Add(classes, Set(Concatenation(orbs[i], orbs[pair[i]]))); fi;
  od;
  classes := Filtered(classes, c -> Length(c) <= DMAX);
  SortBy(classes, Length);
  trianglefree := function(N)
    local x;
    for x in N do
      if Length(Intersection(N, OnSets(N, rep[x]))) > 0 then return false; fi;
    od;
    return true;
  end;
  extend := function(start, N)
    local j, N2;
    if Length(N) >= DMIN then
      total := total + 1;
      PrintTo(out, idx, " ", Size(G), " ", List([1..NV], x -> OnSets(N, rep[x])), "\n");
    fi;
    for j in [start..Length(classes)] do
      if Length(N) + Length(classes[j]) <= DMAX then
        N2 := Union(N, classes[j]);
        if trianglefree(N2) then extend(j + 1, N2); fi;
      fi;
    od;
  end;
  extend(1, []);
od;
CloseStream(out);
Print(NrTransitiveGroups(NV), " transitive groups of degree ", NV, ", ", total, " graphs written\n");
QUIT;
