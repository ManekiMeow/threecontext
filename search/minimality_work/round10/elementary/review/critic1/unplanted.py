from t_plant import *
left=sorted(pickle.load(open('pool.pkl','rb'))[2]); no=[]
for part in (0,1):
    rng=random.Random(part)
    for name in left[part::2]:
        if plant(name,rng,400) is None: no.append(name)
print(len(no)); [print(k) for k in no]
