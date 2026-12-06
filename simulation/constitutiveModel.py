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
    
    ARFmask = np.zeros(Nt,dtype=np.bool_)
    ARFmask = np.where(np.arange(Nt)<fcyc*T/dt,True,False)
    if arfWaveform not in ("sin","arf"):
        print(f"Unknown arfWaveform '{arfWaveform}', use 'sin' or 'arf'")
        sys.exit()

    " ARF time waveform: 'sin' = zero-mean push/pull at f, 'arf' = non-negative intensity-like push with oscillation at 2f "
    " evaluated one step at a time with numpy (not inside numba), so every value is the same as in the step-by-step loop "
    arfSeries = np.zeros(Nt)
    for ni in range(Nt):
        if arfWaveform == "sin":
            arfSeries[ni] = np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]
        else:
            arfSeries[ni] = 0.5*(1.0 - np.cos(4*np.pi*ni*dt/T))*ARFmask[ni]

    " Flat layout: the real nodes of all fibers one after another, in the order of the saved frames (no padding) "
    start = np.zeros(Nfib+1,dtype=np.int64) ; start[1:] = np.cumsum(NfibNums)
    N     = int(start[-1])
    x  = xn[nodeMask].copy()    ; y  = yn[nodeMask].copy()
    vx = np.zeros(N)            ; vy = np.zeros(N)
    fracF  = fibFrac[nodeMask].copy() ; dragF = dragNode[nodeMask].copy() ; arfF = arfProfile[nodeMask].copy()
    freeF  = (leftMask & topMask & rightMask & botMask)[nodeMask].copy()
    dl0F   = np.full(N,np.inf)  ; kbF = np.zeros(N)       # segment j joins nodes j and j+1; hinge c sits on node c
    for fi in range(Nfib):
        s0 = start[fi] ; n = NfibNums[fi]
        dl0F[s0:s0+n-1] = dl0[fi,:n-1]
        kbF[s0+1:s0+n-1] = kbHinge[fi,:n-2]
    cross = np.zeros((Ncross,2),dtype=np.int64) ; crossL = crossLinkData[:,4].copy()
    cross[:,0] = start[crossLinkData[:,0].astype(np.int64)] + crossLinkData[:,1].astype(np.int64)
    cross[:,1] = start[crossLinkData[:,2].astype(np.int64)] + crossLinkData[:,3].astype(np.int64)

    " Fibers are split into contiguous blocks of about equal node count, so threads get equal work "
    nBlocks = max(1,min(Nfib,8*nb.get_num_threads()))
    blockStart = np.searchsorted(start, np.linspace(0,N,nBlocks+1)[:-1], side="right") - 1
    blockStart = np.unique(np.append(blockStart,Nfib)).astype(np.int64)

    fxc = np.zeros(N) ; fyc = np.zeros(N)
    work = np.zeros((11,N))         # per-segment and per-hinge values of the current step
    print(f"\t\t [ flat solver: {N} nodes, {len(blockStart)-1} blocks on {nb.get_num_threads()} threads ]")

    " Frame k is the state at time k*saveFreq*dt (k = 0 is the initial state) "
    def saveFrame(ni,Nsave):
        xtemp,ytemp,vxtemp,vytemp = x,y,vx,vy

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

    " the steps between two saved frames run inside one compiled call "
    sf = int(saveFreq)
    Nsave = 0 ; ti = time.time() ; ni = 0
    while ni < Nt:
        if ni%sf == 0:
            saveFrame(ni,Nsave)
            Nsave += 1
        nNext = min(Nt,(ni//sf + 1)*sf)
        advance(ni,nNext,x,y,vx,vy,fxc,fyc,cross,crossL,kc,start,blockStart,dl0F,kbF,ks,epm,arfF,arfSeries,dragF,fracF,freeF,dt,work)
        ni = nNext

    " final state, at t = Nt*dt "
    if Nt%saveFreq == 0:
        saveFrame(Nt,Nsave)
        Nsave += 1

    return vxt,vyt,xst,yst

@njit(fastmath=False,parallel=True,cache=True)
def advance(n0,n1,x,y,vx,vy,fxc,fyc,cross,crossL,kc,start,blockStart,dl0F,kbF,ks,epm,arfF,arfSeries,dragF,fracF,freeF,dt,work):
    """
    Time steps n0 .. n1-1 on the flat node arrays. Each force term is the same expression, and the terms on a node are
    added in the same order, as in the padded per-fiber version, so the results agree bit for bit.
    """
    sdx = work[0] ; sdy = work[1] ; sdl = work[2] ; tx = work[3] ; ty = work[4]
    hcx = work[5] ; hcy = work[6] ; hlx = work[7] ; hly = work[8] ; hrx = work[9] ; hry = work[10]
    Ncross = cross.shape[0] ; nBlocks = blockStart.shape[0] - 1
    for ni in range(n0,n1):
        " crosslink forces, serial in crosslink order (sets the order of the sums on shared nodes) "
        for j in range(x.shape[0]):
            fxc[j] = 0.0 ; fyc[j] = 0.0
        for p in range(Ncross):
            g1 = cross[p,0] ; g2 = cross[p,1] ; cdl0 = crossL[p]
            dx = x[g1] - x[g2]
            dy = y[g1] - y[g2]
            " linear spring, kc in force per length; most links have zero rest length "
            if cdl0 > 0.0:
                dl  = np.sqrt(dx*dx + dy*dy)
                fac = kc*(1.0 - cdl0/dl)
            else:
                fac = kc
            fxc[g1] += -fac*dx
            fyc[g1] += -fac*dy
            fxc[g2] +=  fac*dx
            fyc[g2] +=  fac*dy

        arfNow = arfSeries[ni]
        for b in prange(nBlocks):
            for fi in range(blockStart[b],blockStart[b+1]):
                s0 = start[fi] ; s1 = start[fi+1]

                " Stretching: segment j joins nodes j and j+1 "
                for j in range(s0,s1-1):
                    dx = x[j+1] - x[j]
                    dy = y[j+1] - y[j]
                    dl = np.sqrt(dx*dx + dy*dy)
                    eps = dl/dl0F[j] - 1.0
                    fs  = ks*eps/(1-(eps/epm)**2)
                    sdx[j] = dx ; sdy[j] = dy ; sdl[j] = dl
                    tx[j]  = fs*dx/dl
                    ty[j]  = fs*dy/dl

                " Bending: hinge c between segments c-1 and c; force on nodes c (centre), c-1 (left) and c+1 (right) "
                for c in range(s0+1,s1-1):
                    dlm1 = sdl[c-1]; dlp1 = sdl[c]
                    dxm1 = sdx[c-1]; dxp1 = sdx[c]
                    dym1 = sdy[c-1]; dyp1 = sdy[c]
                    kbh  = kbF[c]
                    dot  = dxm1*dxp1+dym1*dyp1
                    hcx[c] = kbh*((dxp1-dxm1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(-dxp1/dlp1) + (1/dlp1)*(-1/(dlm1*dlm1))*(+dxm1/dlm1))*dot)
                    hcy[c] = kbh*((dyp1-dym1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(-dyp1/dlp1) + (1/dlp1)*(-1/(dlm1*dlm1))*(+dym1/dlm1))*dot)
                    hlx[c] = kbh*((-dxp1)/(dlp1*dlm1) + ((1/dlp1)*(-1/(dlm1*dlm1))*(-dxm1/dlm1))*dot)
                    hly[c] = kbh*((-dyp1)/(dlp1*dlm1) + ((1/dlp1)*(-1/(dlm1*dlm1))*(-dym1/dlm1))*dot)
                    hrx[c] = kbh*((+dxm1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(+dxp1/dlp1))*dot)
                    hry[c] = kbh*((+dym1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(+dyp1/dlp1))*dot)

                " Sum the forces in the order of the padded version, then velocity, BC and position "
                for j in range(s0,s1):
                    fxs = 0.0 ; fys = 0.0
                    if j > s0:
                        fxs += -tx[j-1] ; fys += -ty[j-1]
                    if j < s1-1:
                        fxs += tx[j]    ; fys += ty[j]
                    fxb = 0.0 ; fyb = 0.0
                    if j > s0 and j < s1-1:
                        fxb += hcx[j]   ; fyb += hcy[j]
                    if j+1 < s1-1:
                        fxb += hlx[j+1] ; fyb += hly[j+1]
                    if j-1 > s0:
                        fxb += hrx[j-1] ; fyb += hry[j-1]
                    fx = fxs + fxb
                    fy = fys + fyb
                    fx += fxc[j]
                    fy += fyc[j]
                    fx += arfF[j]*arfNow
                    vxj = vx[j] + dt*(-dragF[j]*vx[j] + fracF[j]*fx)
                    vyj = vy[j] + dt*(-dragF[j]*vy[j] + fracF[j]*fy)
                    if not freeF[j]:
                        vxj = 0.0 ; vyj = 0.0
                    vx[j] = vxj ; vy[j] = vyj
                    x[j] += dt * vxj
                    y[j] += dt * vyj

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
    