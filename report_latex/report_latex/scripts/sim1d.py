"""1-D replica of scalarFoam (scalarTransportFoam) on the sonicFoam shockTube mesh.
Implicit Euler, Gauss <scheme> for div(phi,T), Gauss linear corrected laplacian,
OpenFOAM-style implicit weights (limited schemes) + explicit corrections (linearUpwind, cubic, quadratic)."""
import numpy as np, json, sys
from scipy.linalg import solve_banded

N=1000; L0,L1=-5.0,5.0; dx=(L1-L0)/N
x=L0+dx*(np.arange(N)+0.5)
def init():
    T=np.zeros(N); T[(x>-0.5)&(x<0.5)]=1.0; return T

def ext(T):  # zeroGradient ghost cells (2 each side)
    return np.concatenate([[T[0],T[0]],T,[T[-1],T[-1]]])

def face_terms(T,scheme):
    """Return (wP, corr) for the N+1 faces with u=+1: phi_f = wP*T_P + (1-wP)*T_N + corr.
    Interior faces j=1..N-1 between cells j-1 (P) and j (N). Boundary faces handled separately."""
    e=ext(T)
    P=e[2:N+1]; Nn=e[3:N+2]; U=e[1:N]; NN=e[4:N+3]   # interior faces 1..N-1
    wP=np.ones(N-1); corr=np.zeros(N-1)
    tiny=1e-30
    if scheme=='upwind': pass
    elif scheme=='linearUpwind':
        corr=0.25*(Nn-U)
    elif scheme=='cubic':
        wP[:]=0.5; corr=(-U+9*P+9*Nn-NN)/16-0.5*(P+Nn)
    elif scheme=='quadratic':      # unlimited quadratic-upwind (QUICK polynomial)
        corr=0.75*P+0.375*Nn-0.125*U-P
    elif scheme in ('vanLeer','QUICK'):
        d=Nn-P
        den=np.where(np.abs(d)<tiny,np.sign(d)*tiny+(d==0)*tiny,d)
        if scheme=='vanLeer':
            r=(P-U)/den  # = 2 d.gradcP/(N-P) - 1 on a uniform mesh
            lim=(r+np.abs(r))/(1+np.abs(r))
        else:
            r=(P-U)/den
            phif=0.75*P+0.375*Nn-0.125*U
            Q=(phif-P)/(0.5*den)
            lim=np.maximum(np.minimum(np.minimum(2*r,Q),2),0)
        wP=lim*0.5+(1-lim)*1.0
    else: raise ValueError(scheme)
    return wP,corr

def run(scheme='upwind',u=1.0,DT=0.0,dt=1e-3,tend=5.0,save=(0,1,2,3,4,5)):
    T=init(); out={0.0:T.copy()}; nsteps=int(round(tend/dt)); a=dt/dx; dif=DT*dt/dx**2
    for n in range(1,nsteps+1):
        ab=np.zeros((3,N)); rhs=T.copy()
        ab[1]+=1.0
        # diffusion (zeroGradient walls)
        ab[1,1:]+=dif; ab[0,1:]-=dif      # coupling i<->i-1
        ab[1,:-1]+=dif; ab[2,:-1]-=dif
        if u!=0:
            wP,corr=face_terms(T,scheme)
            # interior face j between cell j-1 and j: flux F = u*(wP T_{j-1}+(1-wP)T_j + corr)
            j=np.arange(1,N)
            c=a*u
            # out of cell j-1
            ab[1,j-1]+=c*wP; ab[0,j]+=c*(1-wP)   # A[j-1,j]
            rhs[j-1]-=c*corr
            # into cell j
            ab[2,j-1]-=c*wP; ab[1,j]-=c*(1-wP)   # A[j,j-1]
            rhs[j]+=c*corr
            # inlet face 0: T_f = T_0 (zeroGradient) -> inflow +c*T0 ; outlet face N: -c*T_{N-1}
            ab[1,0]-=c; ab[1,N-1]+=c
        T=solve_banded((1,1),ab,rhs)
        t=n*dt
        for s in save:
            if abs(t-s)<dt/2: out[float(s)]=T.copy()
    return out
