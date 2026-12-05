import numpy as np, sys,time
import matplotlib.pyplot as plt

from .splitSample import cutSample
from .fiberDiscretize import fiberDiscretize

trapezoid = getattr(np, "trapezoid", None) or np.trapz     # np.trapz was removed in NumPy 2; np.trapezoid does not exist before it


def generateNetwork(Domain,L,W,l0,th0,thw,Lfib,dr,crossLinkDens,scale,lmin,fiberGen="isotropic"):
    # fiberGen: "isotropic" -> dropFibersIsotropic (fibers centred in a disk around the sample, no clipping)
    #           "square"    -> dropFibers (original: fibers clipped to the Domain x Domain square)
   
    #### generating/droppping fibers around the sample
    if fiberGen == "isotropic":
        (x0,y0,fibers,l,fc) = dropFibersIsotropic(Domain,L,W,l0,th0,thw,Lfib)
    else:
        (x0,y0,fibers,l,fc) = dropFibers(Domain,Domain,l0,th0,thw,0.0,Lfib)
   
    #### extracting WxL sample from that region
    (x0,y0,fibers) = cutSample(x0,y0,fibers,W,L,Domain,Domain,Lfib,l0,th0,thw)
   
    #### cleaning nodes or fibers overhanging
    (x0,y0,fibers) = networkCleaner(x0,y0,fibers)
   
    #### dividing every single fibers into multiple points, with crosslinks at fiber crossings
    ti = time.time()
    (x0,y0,fibers,crossLinkedPairs,crossLinksLengths) = fiberDiscretize(x0,y0,fibers,dr,crossLinkDens,lmin)
    print("Time to discretize and calculate fusion ",(time.time()-ti)/60,"mins")
    
    x0 = x0 - Domain/2 + W/2.0
    y0 = y0 - Domain/2 + L/2.0
    
    return (x0,y0,fibers,crossLinkedPairs,crossLinksLengths)

def dropFibersIsotropic(Domain,L,W,l0,th0,thw,Lfib):
    # Drops straight fibers of length l0 whose centres are uniform in a disk around the sample centre
    # (Domain/2, Domain/2), with orientations drawn from getPDF(th0,thw). Fibers are not clipped, so
    # no orientation is favoured by the shape of the deposition region (see CODE_REVIEW item 8).
    #
    # Domain: only used for the sample centre and the fiber density Lfib/Domain^2
    # L, W: sample length (y) and width (x); l0: fiber length; Lfib: total fiber length in Domain x Domain
    # returns the same format as dropFibers: (vx, vy, fibs, ltot, FiberCount)

    rhoL     = Lfib/(Domain*Domain)                  # fiber length per area
    halfDiag = 0.5*np.sqrt(L*L + W*W)
    R        = halfDiag + 0.5*l0                     # every fiber that can reach the sample has its centre in this disk
    Nfib     = int(np.rint(rhoL*np.pi*R*R/l0))

    (ths,pdf) = getPDF(th0,thw); dths = ths[1]-ths[0]; pdf = pdf*dths/sum(pdf*dths) # converting pdf to probabilities
    theta = np.random.choice(ths,size=Nfib,p=pdf)
    rc    = R*np.sqrt(np.random.rand(Nfib))
    phi   = 2*np.pi*np.random.rand(Nfib)
    xc    = Domain/2 + rc*np.cos(phi)
    yc    = Domain/2 + rc*np.sin(phi)

    x1 = xc - 0.5*l0*np.cos(theta) ; x2 = xc + 0.5*l0*np.cos(theta)
    y1 = yc - 0.5*l0*np.sin(theta) ; y2 = yc + 0.5*l0*np.sin(theta)

    " keep only fibers that come within halfDiag of the sample centre; the rest cannot touch the sample "
    px = Domain/2 - x1 ; py = Domain/2 - y1
    dx = x2 - x1       ; dy = y2 - y1
    tproj = np.clip((px*dx + py*dy)/(l0*l0), 0.0, 1.0)
    dist  = np.sqrt((px - tproj*dx)**2 + (py - tproj*dy)**2)
    near  = dist <= halfDiag

    vx = np.column_stack((x1[near],x2[near])).ravel().tolist()
    vy = np.column_stack((y1[near],y2[near])).ravel().tolist()
    fibs = [[2*i,2*i+1] for i in range(int(np.sum(near)))]
    ltot = Nfib*l0

    print('Fibers dropped (isotropic): ',Nfib,' near sample: ',len(fibs),' disk radius: ',R)
    return (vx,vy,fibs,ltot,len(fibs))

def dropFibers(L,W,l0,th0,thw,fuseprob,Lfib):
    # This function randomly drops fibers of arbitrary lengths in a given region.
    # The given fibers is then checked for its flakning parts which may be lying outside of the rectangular box.
    # Those parts are cut and the remaining part of the fiber which lies in the specified domain is retained.
    # Then, its intersections are identified with other fibers

    # L: sample length
    # W: sample width
    #l0: fiber segment length
    #th0: mean fiber orientation
    #thw: width of the angle distribution
    #fuseprob: probability of fiber fusion
    #Lfib: Total length of all the fibesrs

    import numpy as np
    import matplotlib.pyplot as plt
    
    vx = []
    vy = []
    fibs = []
    ltot = 0.0
    end2end = 0
    FiberCount = 0.0
    (ths,pdf) = getPDF(th0,thw); dths = ths[1]-ths[0]; pdf = pdf*dths/sum(pdf*dths) # converting pdf to probabilities
    while 1:
        (x1,y1,x2,y2,li) = getFiber(L,W,l0,th0,thw,ths,pdf) # first fiber
        vx += [x1,x2]
        vy += [y1,y2]
        fibs.append([len(vx)-2,len(vx)-1])
        ltot = ltot + li
        
        FiberCount += 1
        if (y1 == L and y2 == 0) or (y1 == 0 and y2 == L):
            end2end += 1
        #    le2e += li

        if ltot >= Lfib:
            break 

    print( 'Ltot/W: ',ltot/(W),' W: ', W,'end2end: ', end2end, 'Fiber count: ',FiberCount, 'end2end/Fibercount: ', end2end/FiberCount,'end2end/W: ',end2end/W)
    # fibers generated
    print( 'Fiber generation successful')
    
    return (vx,vy,fibs,ltot,FiberCount)

def addExtraFibers(vx,vy,fibs,oldLfib,newLfib,L,W,l0,th0,thw):
    ltot = 0.0
    end2end = 0
    FiberCount = 0.0
    (ths,pdf) = getPDF(th0,thw); dths = ths[1]-ths[0]; pdf = pdf*dths/sum(pdf*dths) # converting pdf to probabilities
    while 1:
        (x1,y1,x2,y2,li) = getFiber(L,W,l0,th0,thw,ths,pdf) # first fiber
        vx += [x1,x2]
        vy += [y1,y2]
        fibs.append([len(vx)-2,len(vx)-1])
        ltot = ltot + li
        
        FiberCount += 1
        if (y1 == L and y2 == 0) or (y1 == 0 and y2 == L):
            end2end += 1
        #    le2e += li

        if ltot+oldLfib >= newLfib:
            break 
    
    return (vx,vy,fibs,ltot,FiberCount)

def fuseFibers(vx,vy,fibs,fuseprob):
    import numpy as np

    print('Fusing fibers at junctions')
    vx = vx.tolist()
    vy = vy.tolist()

    if fuseprob==0:
        print( 'fusion probability is zero. So there is no need to detect the fusions.')
        (conn,fibers) = generateConnectivity(fibs,vx,vy)
        vx = np.array(vx)
        vy = np.array(vy)
        return (vx,vy,conn,fibers)   

    ###### IF FUSION IS NEEDED ###############
    # detect intersection
    for fi in range(len(fibs)):
        fi1 = fibs[fi][0] # one end of fiber
        fi2 = fibs[fi][1] # other end of fiber
        p1 = [vx[fi1],vx[fi2],vy[fi1],vy[fi2]]
#        for fii in range(fi+1,len(fibs)):
        for fii in range(fi+1,min(fi+50,len(fibs))):
            fii1 = fibs[fii][0]
            fii2 = fibs[fii][1]
            p2 = [vx[fii1],vx[fii2],vy[fii1],vy[fii2]]
            
            (xi,yi) = doTheyIntersect(p1,p2)
            if xi != None:
                isIntersectionFusion = np.random.rand(1) <= fuseprob
                if isIntersectionFusion == 0: # intersection is not fusion
                    continue
                # if it is a fusion
                vx.append(xi)
                vy.append(yi)
                fibs[fi].append(len(vx)-1)
                fibs[fii].append(len(vx)-1)
    # fusion points identified
    print( 'Fusion points identified')
    # generating connectivity information
    conn = []
    fibers = []
    for fi in fibs:
        x = [vx[i] for i in fi]
        y = [vy[i] for i in fi]
        d = [np.sqrt( (x[i]-x[0])**2+(y[i]-y[0])**2) for i in range(len(x))] # distance of each point on fiber from one end
        
        di = np.argsort(np.array(d))
        fi_ordered = np.array(fi)[di]

        if len(fi_ordered) > 1:
            fibers.append(fi_ordered)
            for i in range(len(fi_ordered)-1):
                conn.append([fi_ordered[i],fi_ordered[i+1]])

    print( 'Connectivity generated')
    vx = np.array(vx)
    vy = np.array(vy)

    return (vx,vy,conn,fibers)   
                        
def generateConnectivity(fibs,vx,vy):
    import numpy as np
    conn = []
    fibers = []
    for fi in fibs:
        x = [vx[i] for i in fi]
        y = [vy[i] for i in fi]
        d = [np.sqrt( (x[i]-x[0])**2+(y[i]-y[0])**2) for i in range(len(x))] # distance of each point on fiber from one end
        
        di = np.argsort(np.array(d))
        fi_ordered = np.array(fi)[di]
        
        if len(fi_ordered) > 1:
            fibers.append(fi_ordered)
            for i in range(len(fi_ordered)-1):
                conn.append([fi_ordered[i],fi_ordered[i+1]])

    print( 'Connectivity generated')
    return (conn,fibers)

def doTheyIntersect(p1,p2):
    
    Ax = p1[0]
    Bx = p1[1]
    Ay = p1[2]
    By = p1[3]

    Cx = p2[0]
    Dx = p2[1]
    Cy = p2[2]
    Dy = p2[3]
    
    #http://stackoverflow.com/questions/563198/how-do-you-detect-where-two-line-segments-intersect
    Ex = Bx-Ax
    Ey = By-Ay
    Fx = Dx-Cx
    Fy = Dy-Cy
    Px = -Ey
    Py = Ex
    Qx = -Fy
    Qy = Fx

    if Fx*Px+Fy*Py == 0:
        return (None,None)

    h = ((Ax-Cx)*Px + (Ay-Cy)*Py)/(Fx*Px+Fy*Py)
    s = ((Cx-Ax)*Qx + (Cy-Ay)*Qy)/(Ex*Qx+Ey*Qy)

    if h < 0 or h > 1:
        return (None,None)
    if s < 0 or s > 1:
        return (None,None)
    
    return (Cx+Fx*h,Cy+Fy*h)
    
        
def getPDF_old(th0,thw):
    import numpy as np
    import matplotlib.pyplot as plt

    # gaussian
    th0 = th0+np.pi
    ths = np.linspace(0,2*np.pi,100)
    pdf = 1.0/np.sqrt(2*np.pi*thw*thw)*np.exp(-(ths-np.pi)*(ths-np.pi)/(2*thw*thw))
    pdf = pdf/trapezoid(pdf,ths)

    thsdiff =  ths-th0
    meanloc = np.where(thsdiff>=0)[0][0]
    pdf = np.roll(pdf,meanloc+len(ths)/2)

    return (ths-np.pi,pdf)

def getPDF(th0,thw):
    import numpy as np
    import matplotlib.pyplot as plt

    # gaussian
    ths = np.linspace(-np.pi/2,np.pi/2,500)
    pdf = 1.0/np.sqrt(2*np.pi*thw*thw)*np.exp(-ths*ths/(2*thw*thw))
    pdf = pdf/trapezoid(pdf,ths)

    # pdf
    halfL = int(len(ths)/2)
    zero2pi2 = pdf[halfL:-1]
    minuspi22zero = pdf[1:halfL]
    pdf = np.array(zero2pi2.tolist() + pdf.tolist() + minuspi22zero.tolist())

    # ths
    zero2pi2 = ths[halfL:-1] - np.pi
    minuspi22zero = ths[1:halfL] + np.pi
    ths = np.array(zero2pi2.tolist() + ths.tolist() + minuspi22zero.tolist())

    # findmeanloc = np.where(ths>th0)[0][0] - halfL
    findmeanloc = np.where(ths>th0)[0][0]
    
    pdf = np.roll(pdf,findmeanloc)

#    plt.plot(ths/np.pi,pdf,'.-'); plt.ylim([0,1.2*max(pdf)]); plt.show();# exit()
    return (ths,pdf)

def getFiber(L,W,l0,th0,thw,ths,pdf):
    import numpy as np
    
    x0 = W*np.random.rand()
    y0 = L*np.random.rand()

#    theta = th0 + thw*np.random.rand() - thw/2.0
    theta = np.random.choice(ths,p=pdf)
    
    fibfrac = np.random.rand() # the fraction of fiber on the two sides of (x0,y0)
    x1 = x0 -    fibfrac*l0*np.cos(theta)
    x2 = x0 + (1-fibfrac)*l0*np.cos(theta)
    y1 = y0 -    fibfrac*l0*np.sin(theta)
    y2 = y0 + (1-fibfrac)*l0*np.sin(theta)
    # x1 = x0 -    fibfrac*l0*np.sin(theta)
    # x2 = x0 + (1-fibfrac)*l0*np.sin(theta)
    # y1 = y0 -    fibfrac*l0*np.cos(theta)
    # y2 = y0 + (1-fibfrac)*l0*np.cos(theta)

    # if both are in the region
    if x1 >= 0 and x1 <= W and x2 >= 0 and x2 <= W and y1 >= 0 and y1 <= L and y2 >= 0 and y2 <= L:
        li = np.sqrt((x1-x2)*(x1-x2) + (y1-y2)*(y1-y2))
        return (x1,y1,x2,y2,li)
    
    if x1 < 0:
        y1 = y1 + (0 - x1)*(y2-y1)/(x2-x1)
        x1 = 0

    if y1 < 0:
        x1 = x1 + (0 - y1)*(x2-x1)/(y2-y1)
        y1 = 0

    if x2 < 0:
        y2 = y2 + (0 - x2)*(y1-y2)/(x1-x2)
        x2 = 0

    if y2 < 0:
        x2 = x2 + (0 - y2)*(x1-x2)/(y1-y2)
        y2 = 0

    if x1 > W:
        y1 = y1 + (W - x1)*(y2-y1)/(x2-x1)
        x1 = W

    if y1 > L:
        x1 = x1 + (L - y1)*(x2-x1)/(y2-y1)
        y1 = L

    if x2 > W:
        y2 = y2 + (W - x2)*(y1-y2)/(x1-x2)
        x2 = W

    if y2 > L:
        x2 = x2 + (L - y2)*(x1-x2)/(y1-y2)
        y2 = L
    
    li = np.sqrt((x1-x2)*(x1-x2) + (y1-y2)*(y1-y2))
    return (x1,y1,x2,y2,li)
        
def networkCleaner(vx,vy,fibers):
    import operator
    import numpy as np

    print('Cleaning the network')
    #uniquepoints = np.unique(reduce(operator.concat, fibers)).tolist()
    fibernodes = []
    for fib in fibers:
        fibernodes += fib.tolist()
    uniquepoints = np.unique(fibernodes).tolist()

    vxnew = vx[uniquepoints]
    vynew = vy[uniquepoints]
    fibnew = []
    for fi,fib in enumerate(fibers):
#        fibnew.append(map(uniquepoints.index, fib))
        fibnew.append(list(map(uniquepoints.index, fib)))

    print('Network cleaned.')
    return (vxnew,vynew,fibnew)

def networkProps(vx,vy,fibers,L,W):
    import numpy as np

    # returns lengths of fiber segments
    ls = []
    for fi,fib in enumerate(fibers):
        if len(fib) > 2:
            xi = vx[fib]
            yi = vy[fib]
            
            lsi = np.sqrt((xi[:-1]-xi[1:])**2+(yi[:-1]-yi[1:])**2)
            if len(fib)>2:
                if xi[0] == 0 or yi[0] == 0 or xi[0] == W or yi[0] == L:
                    lsi = lsi[1:]
                if xi[-1] == 0 or yi[-1] == 0 or xi[-1] == W or yi[-1] == L:
                    lsi = lsi[:-1]

            ls += lsi.tolist()

    return np.array(ls)



if __name__ == "__main__":
    import matplotlib.pyplot as plt
    import numpy as np
    from plotFibers import plotFibers

    L = 1
    W = 1
    l0 = 5*np.sqrt(L*L+W*W)
    th0 = 1*np.pi/4
    thw = 10*np.pi/1.0
    fuseprob = 1.0 # fusion coordination number 
    Lfib = 300*L*W

    (ths,pdf) = getPDF(th0,thw)
    plt.plot(ths/np.pi,pdf); plt.ylim([0,1.0]); plt.show(); #exit()

    (vx,vy,fibers,l,fc) = dropFibers(L,W,l0,th0,thw,fuseprob,Lfib)
    plotFibers(vx,vy,fibers,vx,vy,[],vx,vy,[],vx,vy,fibers)

    exit()

    print( len(conn))
    ds = []
    for c in conn:
        xs = vx[c]
        ys = vy[c]
        for i in range(len(xs)-1):
            d = np.sqrt((xs[i]-xs[i+1])**2+(ys[i]-ys[i+1])**2)
            ds.append(d)
        plt.plot(xs,ys,'-')
        plt.plot(xs,ys,'ro')
    plt.axis('equal')
    plt.show()

    bincount = 10
    print (min(ds), max(ds))
    hist, binedges = np.histogram(ds, l0*np.arange(bincount)/(4*bincount))
    bincenters = [0.5*(binedges[i]+binedges[i+1]) for i in range(len(binedges)-1)]
    print (hist)
    plt.semilogy(bincenters,hist,'o-')
    plt.show()
