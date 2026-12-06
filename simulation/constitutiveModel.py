import numpy as np,sys,time
import numba as nb
import matplotlib.pyplot as plt
from numba import jit,njit,vectorize,prange

from matplotlib import figure
from matplotlib.collections import LineCollection
#import matplotlib
#matplotlib.use('Agg')

from .geomProps import calcFibSegmentLength,nodes_wrt_bins

def runSimulationParallel(L,W,dr,fiberData,simParams,sampleFolder,imageEvery=1):
    print("\t\t [ sim started | Parallel : ON ]")
    
    x0          = fiberData[0] ; y0                 = fiberData[1] ; fibers             = fiberData[2] ;
    segLengths  = fiberData[3] ; crossLinkedPairs   = fiberData[4] ; crossLinksLengths  = fiberData[5] ;
    nodeLengths = fiberData[6] ; boundaryNodes      = fiberData[7] ;
    
    " simParams is the dictionary built by simulation.params.buildSimParams "
    ks   = simParams["ks"]   ; kb       = simParams["kb"]       ; epm = simParams["epm"] ;
    drag = simParams["drag"] ; Nt       = simParams["Nt"]       ; dt  = simParams["dt"]  ;
    T    = simParams["T"]    ; saveFreq = simParams["saveFreq"] ; f0  = simParams["f0"]  ;
    fcyc = simParams["fcycle"] ; kc     = simParams["kc"]       ; rho = simParams["rho"] ;
    spongeWidth = simParams["spongeWidth"] ; spongeDragMax = simParams["spongeDragMax"] ; patchRadius = simParams["patchRadius"] ;
    arfSigma    = simParams["arfSigma"]    ; arfWaveform   = simParams["arfWaveform"]   ;
    
    vxt = np.zeros((x0.shape[0],int(Nt/saveFreq)+1)) ; vyt = np.zeros((y0.shape[0],int(Nt/saveFreq)+1))
    xst = np.zeros((x0.shape[0],int(Nt/saveFreq)+1)) ; yst = np.zeros((x0.shape[0],int(Nt/saveFreq)+1))
    
    " No. of nodes in each fibers "
    NfibNums = []
    for fib in fibers:
        NfibNums.append(len(fib))
    NfibNums = np.array(NfibNums)
    Nfib = len(fibers)
    Nps  = max(NfibNums)
    fibersNew = nb.typed.List(fibers)

    " Vectorizing network related variables "
    nodeMask  = np.zeros((Nfib,Nps),dtype=np.bool_)
    segMask   = np.zeros((Nfib,Nps-1),dtype=np.bool_)
    fibFrac   = np.zeros((Nfib,Nps))
    nodeLen   = np.zeros((Nfib,Nps))
    xn        = np.ones((Nfib,Nps))
    yn        = np.ones((Nfib,Nps))
    dl0       = np.ones((Nfib,Nps-1))*np.inf
    
    leftMask  = np.ones((Nfib,Nps),dtype=np.bool_)
    topMask   = np.ones((Nfib,Nps),dtype=np.bool_)
    rightMask = np.ones((Nfib,Nps),dtype=np.bool_)
    botMask   = np.ones((Nfib,Nps),dtype=np.bool_)
    
    for fi,fib in enumerate(fibers):
        nodeMask[fi,:len(fib)]  = True
        fibFrac[fi,:len(fib)]   = 1.0/(rho*nodeLengths[fib])   # inverse node mass
        nodeLen[fi,:len(fib)]   = nodeLengths[fib]
        xn[fi,:len(fib)]        = x0[fib]
        yn[fi,:len(fib)]        = y0[fib]
        dl0[fi,:len(fib)-1]     = segLengths[fi]
        segMask[fi,:len(fib)-1] = True
        left  = np.where(boundaryNodes[fib] == 1)[0]
        top   = np.where(boundaryNodes[fib] == 2)[0]
        right = np.where(boundaryNodes[fib] == 3)[0]
        bot   = np.where(boundaryNodes[fib] == 4)[0]
        
        if len(left) > 0:
            for l in left:
                leftMask[fi,l]  = False 
        if len(top) > 0:
            for t in top:
                topMask[fi,t]   = False 
        if len(right) > 0:
            for r in right:
                rightMask[fi,r] = False 
        if len(bot) > 0:
            for b in bot:
                botMask[fi,b]   = False 
    
    " Per-hinge bending constant: kb is the bending rigidity EI, a hinge of rest length l carries EI/l "
    kbHinge = kb/(0.5*dl0[:,:-1] + 0.5*dl0[:,1:])   # padded hinges have infinite length -> 0
    
    " Per-node drag: background drag plus absorbing sponge layers along all four edges, from initial positions "
    edgeDist = np.minimum(np.minimum(xn, W - xn), np.minimum(yn, L - yn))
    spongeDepth = np.clip(1.0 - edgeDist/spongeWidth, 0.0, 1.0)     # 0 in the interior, 1 at the edge
    dragNode = drag + spongeDragMax*spongeDepth**2
    
    " ARF spatial profile from initial positions: Gaussian with peak f0 (load per length), cut off at 3 sigma (< 1.2% of peak) "
    r0 = np.sqrt((xn - W/2)**2 + (yn - L/2)**2)
    arfProfile = f0*np.exp(-0.5*(r0/arfSigma)**2)*(r0 < 3*arfSigma)*nodeLen
    print(f"\t\t [ ARF: sigma = {arfSigma:.4g}, waveform = {arfWaveform}, total force amplitude = {np.sum(arfProfile):.4g} ]")
    
    " Vectorizing crosslink related variables "
    Ncross = crossLinkedPairs.shape[0]
    crossLinkData = np.zeros((Ncross,5))*np.nan
    " node -> (fiber, first index in that fiber); a node found in several fibers keeps the last fiber "
    nodeAt = {}
    for f,fib in enumerate(fibers):
        for i in range(len(fib)-1,-1,-1):
            nodeAt[int(fib[i])] = (f,i)
    for c,cf in enumerate(crossLinkedPairs):
        p1 = int(cf[0]) ; p2 = int(cf[1])
        crossLinkData[c,4] = crossLinksLengths[c]           ## storing crosslinklength
        if p1 in nodeAt:
            crossLinkData[c,0],crossLinkData[c,1] = nodeAt[p1]  ## fiber index in which p1 lies, index of the node inside that fiber
        if p2 in nodeAt:
            crossLinkData[c,2],crossLinkData[c,3] = nodeAt[p2]  ## same for p2
    if np.sum(np.isnan(crossLinkData)):
        print("Error in crosslink data")
        sys.exit()
    
    " Initializing necessary arrays "
    vx  = np.zeros((Nfib,Nps)) ; vy  = np.zeros((Nfib,Nps))
    vx_ = np.zeros((Nfib,Nps)) ; vy_ = np.zeros((Nfib,Nps)) 
    
    fxc = np.zeros((Nfib,Nps)) ; fyc = np.zeros((Nfib,Nps))
    ARFmask = np.zeros(Nt,dtype=np.bool_)
    ARFmask = np.where(np.arange(Nt)<fcyc*T/dt,True,False)
    if arfWaveform not in ("sin","arf"):
        print(f"Unknown arfWaveform '{arfWaveform}', use 'sin' or 'arf'")
        sys.exit()
    " Frame k is the state at time k*saveFreq*dt (k = 0 is the initial state) "
    def saveFrame(ni,Nsave):
        " converting data from 2D to 1D -> for saving "
        xtemp,ytemp,vxtemp,vytemp = convert2DTo1DFibNodesAndVel(xn,yn,vx,vy,NfibNums)

        " Saving image, every imageEvery-th frame (0 = none); all fibers are drawn as one collection "
        if imageEvery > 0 and Nsave%imageEvery == 0:
            fig = figure.Figure()
            ax = fig.subplots(1)
            ax.add_collection(LineCollection([np.column_stack((xtemp[fib],ytemp[fib])) for fib in fibers],lw=0.2,colors="k"))
            ax.autoscale_view()
            ax.axis("equal")
            fig.savefig(sampleFolder+f"/Images/T{Nsave}.png",dpi=200)

        print("Iteration ",ni,"/",Nt,"|",round((ni/Nt)*100,2),f"% completed [ {np.round((time.time()-ti)/60,3)} mins ]")

        " Storing data at savefreq "
        xst[:,Nsave] = xtemp  ; yst[:,Nsave] = ytemp
        vxt[:,Nsave] = vxtemp ; vyt[:,Nsave] = vytemp

    Nsave = 0 ; ti = time.time()
    for ni in range(Nt):
        if ni%saveFreq == 0:
            saveFrame(ni,Nsave)
            Nsave += 1

        " ARF time waveform: 'sin' = zero-mean push/pull at f, 'arf' = non-negative intensity-like push with oscillation at 2f "
        if arfWaveform == "sin":
            arfNow = np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]
        else:
            arfNow = 0.5*(1.0 - np.cos(4*np.pi*ni*dt/T))*ARFmask[ni]

        " Calc total forces "
        fxc *= 0 ; fyc *= 0
        fxc,fyc = parallelizeCrossLinkForceCalc(xn,yn,fxc,fyc,Nfib,Nps,Ncross,crossLinkData,kc,ni)

        xn,yn,vx,vy = parallelizeSolver(W,L,xn,yn,vx,vy,vx_,vy_,fxc,fyc,Nfib,Nps,dl0,segMask,ks,kbHinge,epm,arfProfile,arfNow,dragNode,ni,T,dt,fibFrac, leftMask,topMask,rightMask,botMask)

    " final state, at t = Nt*dt "
    if Nt%saveFreq == 0:
        saveFrame(Nt,Nsave)
        Nsave += 1

    return vxt,vyt,xst,yst

@njit(fastmath=False,parallel=True,cache=True)
def parallelizeSolver(W,L,xn,yn,vx,vy,vx_,vy_,fxc,fyc,Nfib,Nps,dl0,segMask,ks,kbHinge,epm,arfProfile,arfNow,dragNode,ni,T,dt,fibFrac, leftMask,topMask,rightMask,botMask):
    for fi in prange(Nfib):
        dx = xn[fi,1:] - xn[fi,:-1]
        dy = yn[fi,1:] - yn[fi,:-1]
        dl = np.sqrt(dx*dx + dy*dy)*segMask[fi,:]
        
        " Stretching force calc "
        eps = dl/dl0[fi,:] - 1.0*segMask[fi,:]
        fs  = ks*eps/(1-(eps/epm)**2)
        dl  = np.where(segMask[fi,:],dl,np.inf)
        
        fxs = np.zeros(Nps) ; fys = np.zeros(Nps); 
        fxs[1:  ] += -fs*dx/dl
        fys[1:  ] += -fs*dy/dl
        fxs[ :-1] +=  fs*dx/dl
        fys[ :-1] +=  fs*dy/dl
        
        " Bending force calc "
        dlm1 = dl[:-1]; dlp1 = dl[1:]
        dxm1 = dx[:-1]; dxp1 = dx[1:]
        dym1 = dy[:-1]; dyp1 = dy[1:]
        kbh  = kbHinge[fi,:]

        fxb = np.zeros(Nps) ; fyb = np.zeros(Nps); 
        fxb[1:-1] += kbh*((dxp1-dxm1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(-dxp1/dlp1) + (1/dlp1)*(-1/(dlm1*dlm1))*(+dxm1/dlm1))*(dxm1*dxp1+dym1*dyp1))
        fyb[1:-1] += kbh*((dyp1-dym1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(-dyp1/dlp1) + (1/dlp1)*(-1/(dlm1*dlm1))*(+dym1/dlm1))*(dxm1*dxp1+dym1*dyp1))

        fxb[ :-2] += kbh*((-dxp1)/(dlp1*dlm1) + ((1/dlp1)*(-1/(dlm1*dlm1))*(-dxm1/dlm1))*(dxm1*dxp1+dym1*dyp1))
        fyb[ :-2] += kbh*((-dyp1)/(dlp1*dlm1) + ((1/dlp1)*(-1/(dlm1*dlm1))*(-dym1/dlm1))*(dxm1*dxp1+dym1*dyp1))
        
        fxb[2:  ] += kbh*((+dxm1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(+dxp1/dlp1))*(dxm1*dxp1+dym1*dyp1))
        fyb[2:  ] += kbh*((+dym1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(+dyp1/dlp1))*(dxm1*dxp1+dym1*dyp1))
        
        fx = fxs + fxb
        fy = fys + fyb
        
        " Add cross link force "
        fx += fxc[fi,:]
        fy += fyc[fi,:]
        
        " Apply ARF "
        fx	     += arfProfile[fi,:]*arfNow
        
        " Calc Velocity "
        vx[fi,:] += dt*(-dragNode[fi,:]*vx[fi,:] + fibFrac[fi,:]*fx)
        vy[fi,:] += dt*(-dragNode[fi,:]*vy[fi,:] + fibFrac[fi,:]*fy)

        " Apply BC "
        vx[fi,:] = np.where(leftMask[fi,:] ,vx[fi,:],0.0)
        vy[fi,:] = np.where(leftMask[fi,:] ,vy[fi,:],0.0)
        vx[fi,:] = np.where(topMask[fi,:]  ,vx[fi,:],0.0)
        vy[fi,:] = np.where(topMask[fi,:]  ,vy[fi,:],0.0)
        vx[fi,:] = np.where(rightMask[fi,:],vx[fi,:],0.0)
        vy[fi,:] = np.where(rightMask[fi,:],vy[fi,:],0.0)
        vx[fi,:] = np.where(botMask[fi,:]  ,vx[fi,:],0.0)
        vy[fi,:] = np.where(botMask[fi,:]  ,vy[fi,:],0.0)
        
        " Eulers method "
        xn[fi,:] += dt * vx[fi,:]
        yn[fi,:] += dt * vy[fi,:]
        
        " AdamBashforth 2 "
#        xn[fi,:] += (3/2)*dt*vx[fi,:] - (1/2)*dt*vx_[fi,:]
#        yn[fi,:] += (3/2)*dt*vy[fi,:] - (1/2)*dt*vy_[fi,:]
#        vx_[fi,:] = vx[fi,:] ; vy_[fi,:] = vy[fi,:]

    return xn,yn,vx,vy

@njit(cache=True)
def parallelizeCrossLinkForceCalc(xn,yn,fxc,fyc,Nfib,Nps,Ncross,crossLinkData,kc,ni):
    for p in prange(Ncross):
        fi1  = int(crossLinkData[p,0]) ; p1   = int(crossLinkData[p,1])
        fi2  = int(crossLinkData[p,2]) ; p2   = int(crossLinkData[p,3])
        cdl0 = crossLinkData[p,4]
        
        dx = xn[fi1,p1] - xn[fi2,p2]
        dy = yn[fi1,p1] - yn[fi2,p2]
        
        " linear spring, kc in force per length; most links have zero rest length "
        if cdl0 > 0.0:
            dl  = np.sqrt(dx*dx + dy*dy)
            fac = kc*(1.0 - cdl0/dl)
        else:
            fac = kc

        fxc[fi1,p1] += -fac*dx
        fyc[fi1,p1] += -fac*dy
        fxc[fi2,p2] +=  fac*dx
        fyc[fi2,p2] +=  fac*dy
        
    return fxc,fyc

@njit(parallel=True)
def maskingPatchAndARFv2(W,L,xn,yn,Nfib,Nps,f0):
    cx = W/2 ; cy = L/2 ; patchDia  = W/3
    stdev = 0.2
    dist 	  = np.zeros((Nfib,Nps))
    patchMask = np.zeros((Nfib,Nps),dtype=np.bool_)
    ARF 	  = np.zeros((Nfib,Nps))
    for fi in prange(Nfib):
        dist[fi,:]      = np.sqrt((xn[fi,:] - cx)**2 + (yn[fi,:] - cy)**2)
        patchMask[fi,:] = np.where(dist[fi,:] < patchDia/2,True,False)
        ARF[fi,:]	    = f0*np.exp(-0.5*(dist[fi,:]/(stdev))**2)
    return patchMask,ARF

@njit(cache=True)
def convert2DTo1DFibNodesAndVel(xn,yn,vx,vy,NfibNums):
    N = 0
    for fib in NfibNums:
        N += fib
    xn_ = np.empty(N) ; yn_ = np.empty(N) ; vx_ = np.empty(N) ; vy_ = np.empty(N)
    k = 0
    for f,fib in enumerate(NfibNums):
        xn_[k:k+fib] = xn[f,:fib]
        yn_[k:k+fib] = yn[f,:fib]
        vx_[k:k+fib] = vx[f,:fib]
        vy_[k:k+fib] = vy[f,:fib]
        k += fib
    return (xn_,yn_,vx_,vy_)
    