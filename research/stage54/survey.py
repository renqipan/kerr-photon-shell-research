"""Floating-point survey of Stage 34 screens to prioritize rigorous replays."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage34'))
from reference import Screen, I_STAR, rule


def endpoints(screen, u, sign):
    both = np.tile(u,2)
    target = np.repeat([20.,21.], len(u))
    low = np.full_like(both,-150.)
    high = np.full_like(both,np.log(.01))
    for _ in range(48):
        mid = (low+high)/2
        below = screen.ray(both, mid, sign)>target
        low = np.where(below,mid,low)
        high = np.where(below,high,mid)
    return np.split((low+high)/2,2)


def survey(nu,n=96):
    screen = Screen(.001,I_STAR+.01*nu,20,radial_nodes=64)
    t, wt = rule(n)
    u, wu = .35*(1+t), .35*wt
    total, cap = 0,0
    for sign in [-1,1]:
        w0,w1 = np.exp(endpoints(screen,u,sign))
        w = ((w0+w1)[:,None]+(w0-w1)[:,None]*t)/2
        _,j,_,z,phi = screen.ray(np.repeat(u,len(t)),np.log(w.ravel()),sign,True)
        weights = ((wu*(w0-w1)/2)[:,None]*wt).ravel()*j
        total += weights.sum()
        cap += weights[np.sqrt(1-z*z)*np.cos(phi)>=np.cos(.4)].sum()
    print(nu,screen.x_edges[0],total,cap/total,flush=True)


if __name__=='__main__':
    for nu in [0,-.5,.5,-1,-2,-3,-4,-5,-6,-7,-8,-10,-12,-14,-16,-18,-20,1,2,3,5,8]:
        survey(nu,int(sys.argv[1]))
