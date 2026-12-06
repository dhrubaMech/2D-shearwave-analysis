"""
GPU (CUDA) version of runSimulationParallel in constitutiveModel.py: same model, same time integration, same inputs and
outputs, all in float64. One CUDA thread per node and one kernel launch per time step.

Requires an NVIDIA GPU and the numba-cuda package:

    pip install "numba-cuda[cu12]"      (or [cu13]; must match the CUDA version of the GPU driver)

Float64 matters here: the strain is computed as dl/dl0 - 1 with strains of 1e-4 to 1e-3, so float32 would lose 3 to 4
of its 7 digits in that subtraction. GeForce/RTX cards run float64 at 1/32 to 1/64 of their float32 speed; data-centre
cards (A100, H100, V100) run it at full speed.

Every force term is the same expression, and the terms on a node are added in the same order, as on the CPU. NVVM
fuses a*b + c into one fused multiply-add by default, which rounds differently from the CPU, so this module turns
that off (fma=0); division and sqrt are IEEE-rounded as on the CPU. The crosslink forces are gathered per node in
crosslink order instead of using atomic adds, so the sums do not depend on thread timing. Compare a GPU run with a
CPU run of the same network before relying on it (scripts/compareRuns.py).
"""
import time, sys, math
import numpy as np
from matplotlib import figure
from matplotlib.collections import LineCollection

from numba import cuda
from numba.cuda.cudadrv import nvvm

_compileIR = nvvm.compile_ir
def _compileIRNoFMA(llvmir, **options):
    if not options.get("fastmath", False):
        options.setdefault("fma", False)
    return _compileIR(llvmir, **options)
nvvm.compile_ir = _compileIRNoFMA

THREADS = 256


@cuda.jit(device=True, inline=True)
def segment(x, y, dl0F, ks, epm, j):
    " segment j joins nodes j and j+1: returns dx, dy, dl and the stretching force components fs*dx/dl, fs*dy/dl "
    dx = x[j+1] - x[j]
    dy = y[j+1] - y[j]
    dl = math.sqrt(dx*dx + dy*dy)
    eps = dl/dl0F[j] - 1.0
    q   = eps/epm
    fs  = ks*eps/(1-q*q)            # numba evaluates (eps/epm)**2 on the CPU as this product; pow() on the GPU may round differently
    return dx, dy, dl, fs*dx/dl, fs*dy/dl

@cuda.jit(device=True, inline=True)
def hingeCentre(x, y, dl0F, ks, epm, kbF, c):
    dxm1, dym1, dlm1, _a, _b = segment(x, y, dl0F, ks, epm, c-1)
    dxp1, dyp1, dlp1, _c, _d = segment(x, y, dl0F, ks, epm, c)
    kbh = kbF[c] ; dot = dxm1*dxp1+dym1*dyp1
    fx = kbh*((dxp1-dxm1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(-dxp1/dlp1) + (1/dlp1)*(-1/(dlm1*dlm1))*(+dxm1/dlm1))*dot)
    fy = kbh*((dyp1-dym1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(-dyp1/dlp1) + (1/dlp1)*(-1/(dlm1*dlm1))*(+dym1/dlm1))*dot)
    return fx, fy

@cuda.jit(device=True, inline=True)
def hingeLeft(x, y, dl0F, ks, epm, kbF, c):
    " force of hinge c on node c-1 "
    dxm1, dym1, dlm1, _a, _b = segment(x, y, dl0F, ks, epm, c-1)
    dxp1, dyp1, dlp1, _c, _d = segment(x, y, dl0F, ks, epm, c)
    kbh = kbF[c] ; dot = dxm1*dxp1+dym1*dyp1
    fx = kbh*((-dxp1)/(dlp1*dlm1) + ((1/dlp1)*(-1/(dlm1*dlm1))*(-dxm1/dlm1))*dot)
    fy = kbh*((-dyp1)/(dlp1*dlm1) + ((1/dlp1)*(-1/(dlm1*dlm1))*(-dym1/dlm1))*dot)
    return fx, fy

@cuda.jit(device=True, inline=True)
def hingeRight(x, y, dl0F, ks, epm, kbF, c):
    " force of hinge c on node c+1 "
    dxm1, dym1, dlm1, _a, _b = segment(x, y, dl0F, ks, epm, c-1)
    dxp1, dyp1, dlp1, _c, _d = segment(x, y, dl0F, ks, epm, c)
    kbh = kbF[c] ; dot = dxm1*dxp1+dym1*dyp1
    fx = kbh*((+dxm1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(+dxp1/dlp1))*dot)
    fy = kbh*((+dym1)/(dlp1*dlm1) + ((1/dlm1)*(-1/(dlp1*dlp1))*(+dyp1/dlp1))*dot)
    return fx, fy

@cuda.jit(fastmath=False)
def step(x, y, xNew, yNew, vx, vy, s0F, s1F, dl0F, kbF, ks, epm, linkStart, linkId, linkSide, cross, crossL, kc,
         arfF, arfNow, dragF, fracF, freeF, dt):
    " one time step for node j; reads positions from x, y and writes them to xNew, yNew "
    j = cuda.grid(1)
    if j >= x.shape[0]:
        return
    s0 = s0F[j] ; s1 = s1F[j]

    " stretching, summed as on the CPU: segment j-1 first, then segment j "
    fxs = 0.0 ; fys = 0.0
    if j > s0:
        _a, _b, _c, tx, ty = segment(x, y, dl0F, ks, epm, j-1)
        fxs += -tx ; fys += -ty
    if j < s1-1:
        _a, _b, _c, tx, ty = segment(x, y, dl0F, ks, epm, j)
        fxs += tx ; fys += ty

    " bending: centre term of hinge j, left term of hinge j+1, right term of hinge j-1 "
    fxb = 0.0 ; fyb = 0.0
    if j > s0 and j < s1-1:
        hx, hy = hingeCentre(x, y, dl0F, ks, epm, kbF, j)
        fxb += hx ; fyb += hy
    if j+1 < s1-1:
        hx, hy = hingeLeft(x, y, dl0F, ks, epm, kbF, j+1)
        fxb += hx ; fyb += hy
    if j-1 > s0:
        hx, hy = hingeRight(x, y, dl0F, ks, epm, kbF, j-1)
        fxb += hx ; fyb += hy

    " crosslinks on this node, in crosslink order "
    fxc = 0.0 ; fyc = 0.0
    for k in range(linkStart[j], linkStart[j+1]):
        p = linkId[k]
        g1 = cross[p,0] ; g2 = cross[p,1] ; cdl0 = crossL[p]
        dx = x[g1] - x[g2]
        dy = y[g1] - y[g2]
        if cdl0 > 0.0:
            dl  = math.sqrt(dx*dx + dy*dy)
            fac = kc*(1.0 - cdl0/dl)
        else:
            fac = kc
        if linkSide[k] == 0:
            fxc += -fac*dx ; fyc += -fac*dy
        else:
            fxc +=  fac*dx ; fyc +=  fac*dy

    fx = fxs + fxb
    fy = fys + fyb
    fx += fxc
    fy += fyc
    fx += arfF[j]*arfNow
    vxj = vx[j] + dt*(-dragF[j]*vx[j] + fracF[j]*fx)
    vyj = vy[j] + dt*(-dragF[j]*vy[j] + fracF[j]*fy)
    if not freeF[j]:
        vxj = 0.0 ; vyj = 0.0
    vx[j] = vxj ; vy[j] = vyj
    xNew[j] = x[j] + dt * vxj
    yNew[j] = y[j] + dt * vyj


def runSimulationGPU(L,W,dr,fiberData,simParams,sampleFolder,imageEvery=1):
    print("\t\t [ sim started | GPU (CUDA, float64) ]")

    x0          = fiberData[0] ; y0                 = fiberData[1] ; fibers             = fiberData[2] ;
    segLengths  = fiberData[3] ; crossLinkedPairs   = fiberData[4] ; crossLinksLengths  = fiberData[5] ;
    nodeLengths = fiberData[6] ; boundaryNodes      = fiberData[7] ;

    ks   = simParams["ks"]   ; kb       = simParams["kb"]       ; epm = simParams["epm"] ;
    drag = simParams["drag"] ; Nt       = simParams["Nt"]       ; dt  = simParams["dt"]  ;
    T    = simParams["T"]    ; saveFreq = simParams["saveFreq"] ; f0  = simParams["f0"]  ;
    fcyc = simParams["fcycle"] ; kc     = simParams["kc"]       ; rho = simParams["rho"] ;
    spongeWidth = simParams["spongeWidth"] ; spongeDragMax = simParams["spongeDragMax"] ;
    arfSigma    = simParams["arfSigma"]    ; arfWaveform   = simParams["arfWaveform"]   ;
    if arfWaveform not in ("sin","arf"):
        print(f"Unknown arfWaveform '{arfWaveform}', use 'sin' or 'arf'")
        sys.exit()

    " The per-node inputs are built on the padded (fiber, node) grid exactly as in runSimulationParallel, then flattened "
    NfibNums = np.array([len(fib) for fib in fibers])
    Nfib = len(fibers) ; Nps = max(NfibNums)
    nodeMask = np.zeros((Nfib,Nps),dtype=np.bool_)
    fibFrac  = np.zeros((Nfib,Nps)) ; nodeLen = np.zeros((Nfib,Nps))
    xn = np.ones((Nfib,Nps)) ; yn = np.ones((Nfib,Nps))
    dl0 = np.ones((Nfib,Nps-1))*np.inf
    fixed = np.zeros((Nfib,Nps),dtype=np.bool_)
    for fi,fib in enumerate(fibers):
        nodeMask[fi,:len(fib)] = True
        fibFrac[fi,:len(fib)]  = 1.0/(rho*nodeLengths[fib])   # inverse node mass
        nodeLen[fi,:len(fib)]  = nodeLengths[fib]
        xn[fi,:len(fib)]       = x0[fib]
        yn[fi,:len(fib)]       = y0[fib]
        dl0[fi,:len(fib)-1]    = segLengths[fi]
        fixed[fi,:len(fib)]    = np.isin(boundaryNodes[fib],(1,2,3,4))
    kbHinge = kb/(0.5*dl0[:,:-1] + 0.5*dl0[:,1:])
    edgeDist = np.minimum(np.minimum(xn, W - xn), np.minimum(yn, L - yn))
    spongeDepth = np.clip(1.0 - edgeDist/spongeWidth, 0.0, 1.0)
    dragNode = drag + spongeDragMax*spongeDepth**2
    r0 = np.sqrt((xn - W/2)**2 + (yn - L/2)**2)
    arfProfile = f0*np.exp(-0.5*(r0/arfSigma)**2)*(r0 < 3*arfSigma)*nodeLen
    print(f"\t\t [ ARF: sigma = {arfSigma:.4g}, waveform = {arfWaveform}, total force amplitude = {np.sum(arfProfile):.4g} ]")

    start = np.zeros(Nfib+1,dtype=np.int64) ; start[1:] = np.cumsum(NfibNums)
    N = int(start[-1])
    s0F = np.repeat(start[:-1],NfibNums) ; s1F = np.repeat(start[1:],NfibNums)
    dl0F = np.full(N,np.inf) ; kbF = np.zeros(N)
    for fi in range(Nfib):
        s0 = start[fi] ; n = NfibNums[fi]
        dl0F[s0:s0+n-1]  = dl0[fi,:n-1]
        kbF[s0+1:s0+n-1] = kbHinge[fi,:n-2]

    " crosslinks: global flat node of each end; per node, the links on it in crosslink order (side 0 = first end) "
    nodeAt = {}
    for f,fib in enumerate(fibers):
        for i in range(len(fib)-1,-1,-1):
            nodeAt[int(fib[i])] = start[f] + i
    Ncross = crossLinkedPairs.shape[0]
    cross = np.zeros((max(Ncross,1),2),dtype=np.int64) ; crossL = np.zeros(max(Ncross,1))
    for c,cf in enumerate(crossLinkedPairs):
        if int(cf[0]) not in nodeAt or int(cf[1]) not in nodeAt:
            print("Error in crosslink data")
            sys.exit()
        cross[c,0] = nodeAt[int(cf[0])] ; cross[c,1] = nodeAt[int(cf[1])] ; crossL[c] = crossLinksLengths[c]
    ends  = cross[:Ncross].ravel()                       # end 2p is side 0 of link p, end 2p+1 is side 1
    order = np.argsort(ends,kind="stable")
    linkId = (order//2).astype(np.int64) ; linkSide = (order%2).astype(np.int64)
    linkStart = np.zeros(N+1,dtype=np.int64) ; linkStart[1:] = np.cumsum(np.bincount(ends,minlength=N))

    " ARF time waveform, evaluated with numpy one step at a time as in runSimulationParallel "
    ARFmask = np.where(np.arange(Nt)<fcyc*T/dt,True,False)
    arfSeries = np.zeros(Nt)
    for ni in range(Nt):
        if arfWaveform == "sin":
            arfSeries[ni] = np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]
        else:
            arfSeries[ni] = 0.5*(1.0 - np.cos(4*np.pi*ni*dt/T))*ARFmask[ni]

    " device arrays "
    d = {name: cuda.to_device(np.ascontiguousarray(a)) for name,a in dict(
        x=xn[nodeMask], y=yn[nodeMask], xNew=np.zeros(N), yNew=np.zeros(N), vx=np.zeros(N), vy=np.zeros(N),
        s0F=s0F, s1F=s1F, dl0F=dl0F, kbF=kbF, linkStart=linkStart, linkId=linkId, linkSide=linkSide,
        cross=cross, crossL=crossL, arfF=arfProfile[nodeMask], dragF=dragNode[nodeMask], fracF=fibFrac[nodeMask],
        freeF=~fixed[nodeMask]).items()}
    blocks = (N + THREADS - 1)//THREADS
    print(f"\t\t [ GPU: {getattr(cuda.get_current_device(),'name','CUDA simulator')}, {N} nodes, {blocks} blocks of {THREADS} threads ]")

    nFrames = int(Nt/saveFreq)+1
    vxt = np.zeros((N,nFrames)) ; vyt = np.zeros((N,nFrames))
    xst = np.zeros((N,nFrames)) ; yst = np.zeros((N,nFrames))

    def saveFrame(ni,Nsave):
        xtemp = d["x"].copy_to_host()  ; ytemp = d["y"].copy_to_host()
        vxtemp = d["vx"].copy_to_host() ; vytemp = d["vy"].copy_to_host()
        if imageEvery > 0 and Nsave%imageEvery == 0:
            fig = figure.Figure()
            ax = fig.subplots(1)
            ax.add_collection(LineCollection([np.column_stack((xtemp[fib],ytemp[fib])) for fib in fibers],lw=0.2,colors="k"))
            ax.autoscale_view()
            ax.axis("equal")
            fig.savefig(sampleFolder+f"/Images/T{Nsave}.png",dpi=200)
        print("Iteration ",ni,"/",Nt,"|",round((ni/Nt)*100,2),f"% completed [ {np.round((time.time()-ti)/60,3)} mins ]")
        xst[:,Nsave] = xtemp  ; yst[:,Nsave] = ytemp
        vxt[:,Nsave] = vxtemp ; vyt[:,Nsave] = vytemp

    sf = int(saveFreq)
    Nsave = 0 ; ti = time.time()
    for ni in range(Nt):
        if ni%sf == 0:
            saveFrame(ni,Nsave)
            Nsave += 1
        step[blocks,THREADS](d["x"],d["y"],d["xNew"],d["yNew"],d["vx"],d["vy"],d["s0F"],d["s1F"],d["dl0F"],d["kbF"],ks,epm,
                             d["linkStart"],d["linkId"],d["linkSide"],d["cross"],d["crossL"],kc,
                             d["arfF"],arfSeries[ni],d["dragF"],d["fracF"],d["freeF"],dt)
        d["x"],d["xNew"] = d["xNew"],d["x"]
        d["y"],d["yNew"] = d["yNew"],d["y"]

    " final state, at t = Nt*dt "
    if Nt%sf == 0:
        saveFrame(Nt,Nsave)
        Nsave += 1
    cuda.synchronize()

    return vxt,vyt,xst,yst
