def splitSample(vx,vy,fibers,splitx=0.5):
    # vx: x-coordinates of all fiber nodes
    # vy: y-coordinates of all fiber nodes
    # fibers: indices of the nodes constituting of a single fiber
    # splitx: x-coordinate of the location at which sample is to be cut
    
    # TO RETURN
    # vxleft, vyleft: x and y-coordinates of left sub-network
    # vxright, vyright: x and y-coordinates of right sub-network
    # fibersleft, fibersright: fibers of two sub-networks

    import numpy as np

    vx = np.array(vx)
    vy = np.array(vy)
    fibersleft = [] # left sub-network, that is x<=splitx
    fibersright = [] # right sub-network, that is x>=splitx
    for fi in range(len(fibers)):
        finodes = fibers[fi]
        xf = vx[finodes]
        yf = vy[finodes]

        divides = np.where(xf>splitx)[0]
        if len(divides) == 0: # whole fiber is in left side
            fibersleft.append(finodes)
            continue

        divides = np.where(xf<splitx)[0]
        if len(divides) == 0: # whole fiber is on right side
            fibersright.append(finodes)
            continue
        
        # if the fiber is on the boundary between two sub-networks
        # Note that due to the fibers being straight, in this case its two end are going to be in different sub-networks
        if xf[0]>splitx:
            finodes = np.flipud(finodes) # reverse the fiber so that its first end is in the left side and last end on the right side
            xf = np.flipud(xf)
            yf = np.flipud(yf)

        divides = np.where(xf>splitx)[0][0]
        xl = xf[divides-1]
        yl = yf[divides-1]
        xr = xf[divides]
        yr = yf[divides]
        

        xi = splitx
        yi = (xi-xl)*(yr-yl)/(xr-xl) + yl

        vx = np.append(vx,xi)
        vy = np.append(vy,yi)

        fl = list(finodes[:divides+1])
        fr = list(finodes[divides-1:])

        fl[-1] = len(vx)-1
        fr[0] = len(vx)-1

        fibersleft.append(fl)
        fibersright.append(fr)

    return (vx,vy,fibersleft,fibersright)

def cutSample(vx,vy,fibers,Lx,Ly,Wsup,Lsup,Lfib,l0,th0,thw):
    # vx: x-coordinates of all fiber nodes
    # vy: y-coordinates of all fiber nodes
    # fibers: indices of the nodes constituting of a single fiber
    # Lx: Length of the final sample
    # Ly: Height of the final sample
    # Lsup: length of super-sample
    # Wsup: width of super-sample

    # TO RETURN
    # vxf, vyf: x and y-coordinates of final network
    # fibersf: fibers of final network
    
    vx0 = vx.copy()
    vy0 = vy.copy()
    fibers0 = fibers.copy()
    
    # print('Cutting the sample out of mat')
    import numpy as np
    from .dropFibers import addExtraFibers

    # FIRST CUT THE width PART
    (vx,vy,fibersleft,fibersright) = splitSample(vx,vy,fibers,splitx=Wsup/2-Lx/2)
    (vx,vy,fibersleft,fibersright) = splitSample(vx,vy,fibersright,splitx=Wsup/2+Lx/2)
    #plotFibers(vx,vy,fibersleft,vx,vy,fibersright,vx,vy,fibersright,vx,vy,fibersright)    

    # NOW CUT THE length PART
    (vx,vy,fibersleft,fibersright) = splitSample(vy,vx,fibersleft,splitx=Lsup/2-Ly/2)
    (vy,vx,fibersleft,fibersright) = splitSample(vx,vy,fibersright,splitx=Lsup/2+Ly/2)
    
    print('Sample cut')
    return (vx,vy,np.array(fibersleft))
    
    #plotFibers(vx,vy,fibersleft,vx,vy,fibersright,vx,vy,fibersright,vx,vy,fibersright)    
    #exit()

    # if len(fibersleft) > numfibers:
    #     print('Sample cut')
    #     return (vx,vy,np.array(fibersleft))
    # else:
    #     newLfib = Lfib + 0.01*Lfib 
    #     vxc,vyc,fibsc,ltot,FiberCount = addExtraFibers(vx0,vy0,fibers0,Lfib,newLfib,Wsup,Lsup,l0,th0,thw)
    #     return cutSample(vxc,vyc,fibsc,Lx,Ly,Wsup,Lsup,newLfib,numfibers,l0,th0,thw)

if __name__ == "__main__":
    import matplotlib.pyplot as plt
    import numpy as np
    from dropFibers import dropFibers
    from percolation import checkPercolation

    L = 1
    W = 1
    l0 = 0.5
    th0 = 0*np.pi/4
    thw = 2*np.pi
    fuseprob = 0.5 # fusion coordination number 
    Lfib = 100*L*W
    splitx = 0.5

    (vx,vy,fibers,l,fc) = dropFibers(L,W,l0,th0,thw,fuseprob,Lfib)
    print( 'original matrix: ',checkPercolation(vx,vy,fibers,L,W))

    (vx,vy,fibersleft,fibersright) = splitSample(vx,vy,fibers,splitx=splitx)
    print( 'left matrix: ', checkPercolation(vx,vy,fibersleft,L,W))
    print( 'right matrix: ', checkPercolation(vx,vy,fibersright,L,W))

    for fi in range(len(fibersleft)):
        finodes = fibersleft[fi]
        xf = vx[finodes]
        yf = vy[finodes]
        plt.plot(xf-0.02,yf,'r-')

    for fi in range(len(fibersright)):
        finodes = fibersright[fi]
        xf = vx[finodes]
        yf = vy[finodes]
        plt.plot(xf+0.02,yf,'g-')

    plt.axis('equal')
    plt.show()