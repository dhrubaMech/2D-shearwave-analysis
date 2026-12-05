"""
Kymograph of the x displacement, averaged over a strip through the push centre, against y and time.

NOTE: superseded by analyzeSWV.py (same kymograph, plus the speed fit, a swv.json and the results table). This script
builds the run paths by hand and only knows the old folder layout (no kb or settings hash in the path), so it does not
find runs saved by the current run.py. Kept for reference.

    python scripts/postprocessing/plotKymograph.py

Reads saved runs from resultsDir in configs/default.py. Set the frequency, pf, orientation, samples and
dr values below. SAVED = False computes the averages and saves them; SAVED = True only re-plots the saved data.
"""
import os, sys, glob, importlib
import numpy as np , time
import matplotlib.pyplot as plt
import pickle as pkl
from numba import njit

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from simulation import units

from matplotlib import rc 
plt.rcParams["font.family"] = "serif"   
plt.rcParams["mathtext.fontset"] = "stix"
rc('text', usetex=True)

tickFontSize = 14
labelSize    = 17

" order of the old tuple-style SimParams files written by legacy/main.py "
OLD_SIMPARAMS_ORDER = ["ks","kb","epm","drag","Nt","dt","T","saveFreq","f0","fcycle","kc","rho",
                       "spongeWidth","spongeDragMax","patchRadius","arfSigma","arfWaveform"]


def inBin(lo, hi, v, last):
	" half-open bins [lo, hi), the last bin also includes hi, so a node on an edge is counted once "
	return (lo <= v) & ((v <= hi) if last else (v < hi))

def getBinID(xc,yc,xbinVal,ybinVal,NbinRows,NbinCols):
	binID   = -np.ones(xc.shape[0],dtype=int)
	for r in range(ybinVal.shape[0]-1):
		indy = np.where(inBin(ybinVal[r], ybinVal[r+1], yc, r == NbinRows-1))[0]
		if indy.shape[0] > 0:
			for c in range(xbinVal.shape[0]-1):
				indx = np.where(inBin(xbinVal[c], xbinVal[c+1], xc[indy], c == NbinCols-1))[0]
				if indx.shape[0] > 0:
					binID[indy[indx]] = c + r*NbinCols
	return binID

def BinWiseAvg(NbinRows,NbinCols,binID,vx,dx):
	binWiseMeanVel  = np.zeros((NbinRows,NbinCols))
	binWiseMeanDisp = np.zeros((NbinRows,NbinCols))
	for r in range(NbinRows):
		for c in range(NbinCols):
			bId = c + r*NbinCols
			if vx[binID==bId].shape[0] > 0:
				binWiseMeanVel[r,c] = np.mean(vx[binID==bId])
				binWiseMeanDisp[r,c] = np.mean(dx[binID==bId])
	return binWiseMeanVel,binWiseMeanDisp

@njit
def calcPatchAvg(x0, y0, data, lim, Lbins):
    nbin = Lbins.shape[0] - 1
    meanVal = np.zeros(nbin)
    occupied = np.zeros(nbin)
    indx = np.where((lim[0] <= x0) & (x0 <= lim[1]))[0]
    y = y0[indx]
    for row in range(nbin):
        ll = Lbins[row]
        ul = Lbins[row + 1]
        if row < nbin - 1:
            indy = np.where((ll <= y) & (y < ul))[0]
        else:
            indy = np.where((ll <= y) & (y <= ul))[0]
        if indy.shape[0] > 0:
            meanVal[row] = np.mean(data[indx[indy]])
            occupied[row] = 1.0
    return meanVal, occupied

def loadSimParams(sampleFolder):
	files = glob.glob(os.path.join(sampleFolder, "SimParams_*.pkl"))
	sp = pkl.load(open(files[0], "rb"))
	return sp if isinstance(sp, dict) else dict(zip(OLD_SIMPARAMS_ORDER, sp))
    

if __name__ == "__main__":
	cfg = importlib.import_module("configs.default")

	freqMHz       = 1.0                                                  # push frequency to plot
	crossLinkDens = 0.2
	angle         = "random"
	Lfib          = 100000
	Nsamp         = 10
	Dr            = [0.0075, 0.005, 0.0025, 0.001, 0.0005]               # one row per dr; dr values with no saved runs are skipped
	ks            = round(units.ksFromFrequency(freqMHz*1e6, cfg.T), 4)  # as in the folder names, e.g. 0.9615 at 2 MHz
	rootDir       = os.path.join(ROOT, cfg.resultsDir)
	outDir        = os.path.dirname(os.path.abspath(__file__))           # output files are written next to this script

	L = cfg.L ; W = cfg.W                                                # sample length and width (code units)
	
	" binsize estimation wrt to the reference discretization, so bins are the same for every dr "
	binsize  = 4*cfg.drRef
	NbinRows = int(L/binsize)                                            # bin's rows
	Lbins    = np.linspace(0,L,NbinRows+1)
	yc       = 0.5*(Lbins[:-1] + Lbins[1:])                              # bin centres
	stripHalfWidth = 0.125                                               # averaging strip: x within W/2 +- this, centred on the push
	patchLim = (W/2 - stripHalfWidth, W/2 + stripHalfWidth)

#	dataFile = os.path.join(f"kymograph_Nsamples{Nsamp}_{freqMHz}MHz_pf{crossLinkDens}_{angle}_rho{cfg.rho}_drag{cfg.drag}_strip{2*stripHalfWidth}.pkl")
	dataFile = os.path.join(f"kymograph_Nsamples{Nsamp}_{freqMHz}MHz_pf{crossLinkDens}_{angle}_Lfib{Lfib}_rho{cfg.rho}_drag{cfg.drag}_strip{2*stripHalfWidth}.pkl")
	SAVED = False
	
	if not SAVED:
		data = []
		tag  = f"Ks{ks}_Fusion{crossLinkDens}_{angle}Orientation"

		for dr in Dr:
			sumDisp = None ; nOcc = None ; nFound = 0

			for samp in range(Nsamp):
				#sampleFolder = os.path.join(rootDir, f"pf{crossLinkDens}-orientation-{angle}", f"dr{dr}", f"rho{cfg.rho}-drag{cfg.drag}", f"sample {samp}", f"ks {ks}")
				sampleFolder = os.path.join(rootDir, f"pf{crossLinkDens}-orientation-{angle}-Lfib{int(Lfib)}", f"dr{dr}", f"rho{cfg.rho}-drag{cfg.drag}", f"sample {samp}", f"ks {ks}")
				nodeFile = os.path.join(sampleFolder, f"AllTimeNodesData_{tag}_sample{samp}.pkl")
				if not os.path.exists(nodeFile):
					print(f"[ missing, skipped: {nodeFile} ]")
					continue

				fiberData = pkl.load(open(os.path.join(sampleFolder, f"FiberData_{tag}_Sample{samp}.pkl"), "rb"))
				x0        = fiberData[0]
				y0        = fiberData[1]

				Nodedata  = pkl.load(open(nodeFile, "rb"))
				xt        = Nodedata[0]             ### shape -> (nodes,t)
				sp        = loadSimParams(sampleFolder)
				Nsave     = xt.shape[1]

				if sumDisp is None:
					sumDisp = np.zeros((NbinRows, Nsave))
					nOcc    = np.zeros((NbinRows, Nsave))
					xtime   = np.arange(Nsave)*sp["dt"]*sp["saveFreq"]   # code time of each saved frame
				
				" cal average data inside the strip through the push centre "
				for t in range(Nsave):
					dx = xt[:, t] - xt[:, 0]
					meandisp, occupied = calcPatchAvg(x0, y0, dx, patchLim, Lbins)
					sumDisp[:, t] += meandisp * occupied
					nOcc[:, t] += occupied

				nFound += 1
				print(f"sample {samp} | pf {crossLinkDens} | ks {ks} | dr {dr}")

			if nFound == 0:
				print(f"[ no saved runs for dr {dr}, skipped ]")
				continue

			avgDisp = np.divide(sumDisp, nOcc, out=np.zeros_like(sumDisp), where=nOcc > 0)
			data.append({"dr": dr, "Nsamp": nFound, "xtime": xtime, "avgDisp": avgDisp,
			             "ks": sp["ks"], "T": sp["T"], "spongeWidth": sp.get("spongeWidth", None)})
			np.savetxt(os.path.join(f"Dx_dr{dr}_Nsamp{nFound}_pf{crossLinkDens}_ks{ks}.txt"), avgDisp)
			print()

		if not data:
			print(f"No saved runs found under {rootDir}")
			sys.exit(1)
		pkl.dump(data, open("pkls/"+dataFile, "wb"))
		print(f"[ saved {dataFile} ]")
	
	data = pkl.load(open("pkls/"+dataFile,"rb"))
	
	f,ax = plt.subplots(nrows=len(data),ncols=1,figsize=(7,2*len(data)+1),sharex=True,sharey=True,squeeze=False,gridspec_kw={'hspace':0.25,'wspace':0.15})
	ax = ax[:,0]
	maxx = 0 ; minn = 0
	vmax = 0.05 ; vmin = -vmax ; cmap = 'seismic'
	lvl = np.linspace(vmin,vmax,100)
	
	for d,run in enumerate(data):
		avgDisp = run["avgDisp"]
		maxx = max(maxx, avgDisp.max())
		minn = min(minn, avgDisp.min())
		
		" code time -> physical time: t = t~ * Tc, Tc = 1/(T f) "
		t_us = run["xtime"]*units.timeScale(run["ks"])*1e6
		xx,yy = np.meshgrid(t_us,yc)
		cc = ax[d].contourf(xx,yy,np.clip(avgDisp,vmin,vmax),cmap=cmap,levels=lvl)

		" absorbing sponge layers at both ends: the wave is damped there on purpose "
		if run["spongeWidth"] is not None:
			for ys in (run["spongeWidth"], L - run["spongeWidth"]):
				ax[d].axhline(ys, c="k", lw=0.8, ls="--")
		
		ax[d].tick_params(which="both",labelsize=tickFontSize)
		ax[d].text(0.85,0.9,"$\\Delta{\\ell}=$"+f" {run['dr']}",ha="center",va="center",fontsize=tickFontSize, rotation=0, transform=ax[d].transAxes)
		ax[d].set_ylabel("$\\tilde{L}$",fontsize=labelSize)

	fMHz = units.frequencyFromKs(data[0]["ks"], data[0]["T"])/1e6
	ax[0].set_title("$p_{_f}$="+f" {crossLinkDens} ; "+f"$f={fMHz:.3g}$ MHz ; {angle} network",fontsize=labelSize)
	ax[-1].set_xlabel("$t$ ($\\mu$s)",fontsize=labelSize)
	
	print("displacement range:", maxx, minn, "| colour scale clipped to", vmin, vmax)
	
	f.subplots_adjust(right=0.8)
	cbar_ax = f.add_axes([0.85, 0.2, 0.017, 0.55])
	f.colorbar(cc, cax=cbar_ax)
	cbar_ax.set_yticks([vmin,0,vmax])
	cbar_ax.tick_params(which="both",labelsize=tickFontSize)
	cbar_ax.text(0.8,1.1,"$\\langle \\tilde{\\delta}_x \\rangle$", ha="center", fontsize=labelSize, transform=cbar_ax.transAxes)
	
	figFile = dataFile.replace(".pkl", ".png")
	plt.savefig("kymographs/"+figFile,dpi=600,bbox_inches = 'tight')
	print(f"[ saved {figFile} ]")
	plt.close()

