# The original driver script, kept for reference only. It was replaced by run.py and configs/default.py,
# and won't run from this folder.
import sys,time,os
import numpy as np
import pickle as pkl
import matplotlib.pyplot as plt

def makeDIR(path):
    if not os.path.exists(path):
        os.makedirs(path)

if __name__ == "__main__":
	from dropFibers import generateNetwork,dropFibers,cutSample,networkCleaner,fiberDiscretize
	from geomProps import getFiberSegmentLengths,identifyBoundaryNodes,generateCrossLinks
	from constitutiveModel import runSimulationParallel

	#Ks          = [15.3846 , 6.8376 , 3.8462 , 0.9615]
	Ks			= [0.9615]
	fusion      = [0.2]
	orientation = ["random"]
	Nsamp       = 10
	
	Tc = [1/(2*1e6)]
	dt = 1e-4  ; T = 10
	framesPerPeriod = 50                       # saved frames per ARF period; T/dt must be divisible by it
	
	#saveFreq4_in_dim = saveFreq4*dt*Tc[3]
	#saveFreq1 = int(saveFreq4_in_dim/(dt*Tc[0]))+1
	#saveFreq2 = int(saveFreq4_in_dim/(dt*Tc[1]))+1
	#saveFreq3 = int(saveFreq4_in_dim/(dt*Tc[2]))+1
	#NsaveInterval = [saveFreq1,saveFreq2,saveFreq3,saveFreq4]
	#rootDir = "Results/Validate/"
	rootDir = "NewReusltMeshconvergence/"
	
	Dr = [0.0075, 0.005, 0.0025, 0.001, 0.0005]
	dr = Dr[1]
	drRef = 0.0075                             # reference resolution: kb and f0 reproduce the earlier per-node values at this dr; keep fixed when varying dr
	lmin  = 4*drRef                            # fibers shorter than lmin are dropped; fixed length so the network is the same for every dr

	for crossLinkDens in fusion:
		pfdir = rootDir+f"pf {crossLinkDens}/"
		makeDIR(pfdir)
		for angle in orientation:
			thdir = pfdir + f"orientation {angle}/"
			makeDIR(thdir)
			for samp in range(Nsamp):
				sampdir = thdir + f"dr {dr}/sample {samp}/"
				makeDIR(sampdir)
				print(f"\n\t\t [ Sample no {samp} ]")

				" folder for current sample "
				scale = 1
				if angle == "random":
					th0  = 45*np.pi/180                          # mean orientation direction 
					thw  = 10*np.pi                              # orietation dispersion or std deviation
					Lfib = 2000*30*scale**(1.1)
				else:
					th0   = angle*np.pi/180                       # mean orientation direction 
					thw   = 1*np.pi/20                            # orietation dispersion or std deviation
					Lfib  = 2000*50*scale**(1.1)

				Domain = 20*scale                      # initial domain size for fiber deposition
				L      = 2.0*scale                     # Sample length
				W      = 1.0*scale                     # sample width; must fit 2*(sponge + clean region) at the longest wavelength
				l0     = 100*scale                     # fiber lengths
				#dr     = 0.0075                        # discretization DO NOT CHANGE THIS
				
				" Generating Network " 
				np.random.seed(samp)                   # same network and crosslinks for every dr
				(x0, y0, fibers, crossLinkedPairs, crossLinksLengths) = generateNetwork(Domain, L, W, l0, th0, thw, Lfib, dr, crossLinkDens, scale, lmin, fiberGen="isotropic")   # "square" = original generator
				print(x0.shape,crossLinkedPairs.shape,len(fibers))
#				for fib in fibers:
#					plt.plot(x0[fib],y0[fib],c="k",lw=0.5)
#				for pair in crossLinkedPairs:
#					plt.plot(x0[pair],y0[pair],c="r",lw=1.0)
#				plt.axis("equal")
#				plt.show()
#				exit()
				
				" Calculating fiber lengths and boundaries "
				(nodeLengths, segLengths) = getFiberSegmentLengths(x0, y0, fibers)
				boundaryNodes = identifyBoundaryNodes(x0, y0, L, W)
            	
				for kk,ks in enumerate(Ks):
					kdir = sampdir + f"ks {ks}" 
					makeDIR(kdir)
					print(f"\t\t [ Ks : {ks} | FUSION : {crossLinkDens} | ORIENTATION : {angle} ]")

					" params related to fiber props "
					epm  = 10.0                            # FENE strain
					kb   = (1e-6)*ks                       # bending rigidity EI = Ks*I/(A*Lc^2) (per-hinge constant is kb/hinge length)
					kc   = 1.0*ks/drRef                    # crosslink spring stiffness, force per length (links have zero rest length)
					drag = 0.05                            # drag coefficient
					rho  = 1.0                             # fiber linear mass density; reference mass = rho*A*Lc, so 1 in non-dim units

					" params related to simulation "
					f0      = ks*(0.5*0.5)*0.05/drRef #forceDict[f"ks{ks}"]                         # ARF amplitude, force per unit fiber length (magnitude of the earlier W = 0.5 setup)
					fcycle  = 5                            # No. of cycles of ARF
					dt      = 1e-4                         # timestep
					T       = 10                           # time period of applied wave; f = 1/(T*Tc), Ks = 3.846e12/f^2 (see NON_DIMENSIONALIZATION.md)
					patchRadius = 0.5/6                    # ARF patch radius, independent of W (radius of the earlier W = 0.5 setup)
					arfSigma    = patchRadius/2            # Gaussian width of the ARF; force is f0 at the centre, 13.5% at patchRadius, cut off at 3*sigma
					arfWaveform = "sin"                    # "sin": zero-mean push/pull at f | "arf": (1-cos(2wt))/2, non-negative, oscillates at 2f

					" absorbing sponge layers on all four edges "
					csRatio       = 0.005                  # ASSUMED shear wave speed / bar wave speed (~10 m/s); replace with the measured value
					lam           = T*csRatio*np.sqrt(ks)  # dimensionless shear wavelength
					spongeWidth   = lam                    # sponge thickness ~ one wavelength
					spongeDragMax = 14.0/T                 # ~99% amplitude loss over a round trip through the sponge
					Nt      = int(round(2*fcycle*T/dt))    # Total no of simulation steps
					#saveFreq= int((T/dt)/20)               # Saving every 20 interval of time period
					stepsPerPeriod = int(round(T/dt))
					if stepsPerPeriod % framesPerPeriod != 0:
						raise ValueError(f"T/dt = {stepsPerPeriod} is not divisible by framesPerPeriod = {framesPerPeriod}")
					saveFreq= stepsPerPeriod//framesPerPeriod   # frame k is at time k*saveFreq*dt, k = 0 is the initial state

					" saving network data "
					pkl.dump((x0,y0,fibers,crossLinkedPairs,crossLinksLengths,nodeLengths,segLengths,boundaryNodes),open(kdir+f"/NetworkDataSample{samp}.pkl","wb"))

					" storing data inside tuple "
					fiberData = (x0,y0,fibers,segLengths,crossLinkedPairs,crossLinksLengths,nodeLengths,boundaryNodes)
					simParams = (ks,kb,epm,drag,Nt,dt,T,saveFreq,f0,fcycle,kc,rho,spongeWidth,spongeDragMax,patchRadius,arfSigma,arfWaveform)

					" saving data for current simulation "
					pkl.dump(fiberData,open(kdir + f"/FiberData_Ks{ks}_Fusion{crossLinkDens}_{angle}Orientation_Sample{samp}.pkl","wb"))
					pkl.dump(simParams,open(kdir + f"/SimParams_Ks{ks}_Fusion{crossLinkDens}_{angle}Orientation_Sample{samp}.pkl","wb"))
					makeDIR(kdir+"/Images")

					" main simulation starts here "
					ti = time.time()
					vxt,vyt,xst,yst = runSimulationParallel(L,W,dr,fiberData,simParams,kdir)
					print(f"[ Simulation complete for sample {samp} | Time elapsed :",np.round((time.time()-ti)/60,4),"mins ] \n")

					" saving co-ordinate and velocity at savefreqs "
					pkl.dump((xst,yst), open(kdir + f"/AllTimeNodesData_Ks{ks}_Fusion{crossLinkDens}_{angle}Orientation_sample{samp}.pkl", "wb"))
					pkl.dump((vxt,vyt), open(kdir + f"/AllTimeVelocityData_Ks{ks}_Fusion{crossLinkDens}_{angle}Orientation_sample{samp}.pkl", "wb"))
