"""Official check on the stored rows with further lines refused: which of the lines without a multiplier does it need?   usage: official_without.py CASE line [line ...]"""
import sys,gc,time,resource; import official as O, wsum as W
case,extra=sys.argv[1],set(sys.argv[2:]); t=time.time(); s=O.model(case); gc.collect(); gc.freeze(); O.checkE.UNCHECKED|=extra; K=O.verify.keep(s,case)
try: c,e,z=O.checkE.check(s,W.certificate(case),K); print(case,'refused in addition',sorted(extra),': vanish',z,'(c+e)/|c| = %.6g'%((c+e)/-c),'contradiction' if c+e<0 else 'NO CONCLUSION','%.0fs'%(time.time()-t),flush=True)
except Exception as x: print(case,'refused in addition',sorted(extra),':',type(x).__name__,x,'NO CONCLUSION %.0fs'%(time.time()-t),flush=True)
