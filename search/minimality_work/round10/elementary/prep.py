"""assemble a solve and store it. usage: prep.py MODEL ACTIVE.txt OUT.pkl [drop=..] [agg=0/1]"""
import sys; from red import *
name,act,out=sys.argv[1:4]; o=dict(a.split('=') for a in sys.argv[4:]); m=load(name); A=[int(x) for x in open(act).read().split()]; master(m,A,1,tuple(o.get('drop','').split(',')) if o.get('drop') else (),agg=bool(int(o.get('agg',1))),save=out)
