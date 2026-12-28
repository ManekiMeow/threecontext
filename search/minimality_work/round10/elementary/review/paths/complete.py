"""The list of pair types of the stored model is complete: all types that satisfy the necessary conditions below (from facts 2, 4, 6 (Hall form only) and 7) are enumerated here and compared with the stored list.
Notation for a pair (i,j): for every context X other than the own ones, (only i, only j, both) = sizes of N_X(i)-N_X(j), N_X(j)-N_X(i), N_X(i) and N_X(j) in common (i and j themselves not counted).
Degree pairs: d1,d2>=1, d1+d2<=10 (3.82b), not (1,1).
Same context A, others B, C: b=(b1,b2,b3), c=(c1,c2,c3):
  (S1) i, j are no twins in B or in C (3.14): b1+b2>0, c1+c2>0       (S2) maximality: b1=0 iff c2=0, b2=0 iff c1=0
  (S3) Hall: the c3 common neighbours in C see nothing of N_B(i) u N_B(j): c3<=10-(b1+b2+b3), and b3<=10-(c1+c2+c3)      (S4) at most one of i, j has a single neighbour somewhere (3.83d)
Contexts A, B, third C, i and j not adjacent: (N1) c3>=1 (maximality)   (N2) Hall: c3<=10-d_B(i), c3<=10-d_A(j)
adjacent: (E1) c3=0   (E2) not both single towards each other (3.83a)   (E3) N_B(i)={j} forces N_C(i)=C-N_C(j) (maximality), same with i, j exchanged"""
D=[(a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and (a,b)!=(1,1)]; out=set()
for d in D:
    for e in D:
        for b3 in range(0,min(d[0],e[0])+1):
            for c3 in range(0,min(d[1],e[1])+1):
                b=(d[0]-b3,e[0]-b3,b3); c=(d[1]-c3,e[1]-c3,c3)
                if sum(b)>10 or sum(c)>10: continue
                if b[0]+b[1]==0 or c[0]+c[1]==0: continue
                if (b[0]==0)!=(c[1]==0) or (b[1]==0)!=(c[0]==0): continue
                if c3>10-sum(b) or b3>10-sum(c): continue
                if min(d)==1==min(e): continue
                out.add((0,0,(0,0,0)+b+c))
        # i in A, d=(d_B,d_C); j in B, e=(d_A,d_C)
        for c3 in range(1,min(d[1],e[1])+1):
            c=(d[1]-c3,e[1]-c3,c3)
            if sum(c)<=10 and d[0]<=9 and e[0]<=9 and c3<=10-max(d[0],e[0]): out.add((1,0,(0,e[0],0,d[0],0,0)+c))
        if d[1]+e[1]<=10 and not d[0]==e[0]==1 and (d[0]>1 or d[1]==10-e[1]) and (e[0]>1 or e[1]==10-d[1]): out.add((1,1,(0,e[0]-1,0,d[0]-1,0,0,d[1],e[1],0)))
have=set()
for l in open('out/types.txt'): v=list(map(int,l.split())); have.add((v[1],v[2],tuple(v[3:12])))
print('enumerated',len(out),'stored',len(have),'missing in the model',len(out-have),'only in the model',len(have-out),sorted(have-out)[:3],sorted(out-have)[:3])
