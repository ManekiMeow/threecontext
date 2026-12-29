"""content of the refused rows, by the names of their variables"""
import wsum as W, mytypes as T, myverify as V
m,lines=W.load(); inv={v:k for k,v in T.load().items()}
for k in 'EIG':
    for h,l in enumerate(lines[k]):
        if l in V.REFUSED:
            I=(m[k+'_line']==h).nonzero()[0].tolist(); print(k,l,'rows',len(I),I[:3],'...' if len(I)>3 else '')
            for i in I[:1]:
                if k!='G': a,b=m[k+'_p'][i],m[k+'_p'][i+1]; print('     ',{(1 if j==0 else inv[j]):v for j,v in list(zip(m[k+'_j'][a:b].tolist(),m[k+'_v'][a:b].tolist()))[:12]})
                else: print('      size',m['G_size'][i])
