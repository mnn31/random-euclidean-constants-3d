# t_ord_lib.py -- the random places of t_ord.py, for other tests (FLOATS ONLY)
import math, random
import geoord as G
rnd=random.Random(0)
def shape(regime):
    while True:
        if regime=='near1': s=1+rnd.uniform(0.002,0.08); ta=rnd.uniform(0,0.3)
        elif regime=='smalltau': s=1+rnd.uniform(0.01,2.5); ta=rnd.uniform(0.0005,0.03)
        elif regime=='kink': s=G.ASTAR+rnd.uniform(-0.08,0.08); ta=rnd.uniform(0,1.5)
        elif regime=='big': s=rnd.uniform(3,8); ta=rnd.uniform(0,3)
        elif regime=='c0neg': s=1+rnd.uniform(0.02,5); ta=rnd.uniform(0,0.6)
        else: s=1+rnd.uniform(0.005,3); ta=rnd.uniform(0,1.5)
        lo=math.acos(1/(2*s)); ph=lo+rnd.random()*(math.pi-lo)
        if regime=='c0neg' and G.point([s,ph,ta,5,5])['c'][0]>0: continue
        return s,ph,ta
def rand_W(regime):
    while True:
        s,ph,ta=shape('any' if regime=='edge' else regime); x=[s,ph,ta,0,0]; p=G.point(x); R=max(p['R'])
        for _ in range(80):
            x[3]=rnd.uniform(-R,R+1); x[4]=rnd.uniform(-R,R+s)
            if G.point(x)['inW']: return x
