import numpy as np
from numba import jit,prange

@jit(nopython=True)
def calcFibSegmentLength(fx,fy):
    dx = fx[1:] - fx[:-1]
    dy = fy[1:] - fy[:-1]
    dl = np.sqrt(dx*dx + dy*dy)
    dseg = 0*fx
    dseg[1:-1] = 0.5*dl[:-1] + 0.5*dl[1:]
    dseg[0] = 0.5*dl[0]
    dseg[-1] = 0.5*dl[-1]

    return (dx,dy,dl,dseg)

def calcCurvature(fx,fy):
    dx = fx[1:] - fx[:-1]
    dy = fy[1:] - fy[:-1]
    dl = np.sqrt(dx*dx + dy*dy)

    tx = dx/dl
    ty = dy/dl

    dlnode = 0.5*dl[1:] + 0.5*dl[:-1]
    costheta = tx[1:]*tx[:-1] + ty[1:]*ty[:-1]

    costheta[costheta>1.0] = 1.0
    costheta[costheta<-1.0] = -1.0

    theta = np.arccos(costheta)

    kappa = theta/dlnode
    return kappa

def getFiberSegmentLengths(x0,y0,fibers):
    nodeLengths = 0*x0
    for fi, fib in enumerate(fibers):
        (dx,dy,dl,dseg) = calcFibSegmentLength(x0[fib],y0[fib])
        nodeLengths[fib] = dseg
        if fi == 0:
            segLengths = [dl]
        else:
            segLengths += [dl]
    return (nodeLengths,segLengths)

def identifyBoundaryNodes(x0,y0,L,W):
    boundaryNodes = np.empty(len(x0))
    boundaryNodes[:] = None
    boundaryNodes[np.abs(x0)  <1e-10] = 1   # left boundary
    boundaryNodes[np.abs(y0-L)<1e-10] = 2   # top boundary    
    boundaryNodes[np.abs(x0-W)<1e-10] = 3   # right boundary    
    boundaryNodes[np.abs(y0)  <1e-10] = 4   # bottom boundary
    print("Boundaries Identified")
    return boundaryNodes

@jit(nopython=True)
def calcNeighborV1(x0, y0, dr):
    num_points = len(x0)
    neighbors1 = [0]
    neighbors2 = [0]
    for i in range(num_points):
        for j in range(i+1, num_points):
            dist = np.sqrt((x0[i] - x0[j])**2 + (y0[i] - y0[j])**2)
            if dr/10 < dist < dr/2:
                neighbors1 += [i]
                neighbors2 += [j]
    return np.array(neighbors1[1:]),np.array(neighbors2[1:])

def calcNeighborV2(x,y,dr):
    from scipy.spatial.distance import cdist

    Ndiv = 15
    numpoints = int(x.shape[0]/Ndiv)
    n1 = []
    n2 = []

    if Ndiv*numpoints == x.shape[0]:
        extra = 0
    else:
        extra = 1

    for p1 in range(Ndiv+extra):
        s1 = p1*numpoints ; e1 = min(p1*numpoints + numpoints,x.shape[0])
        x1 = x[s1:e1] ; y1 = y[s1:e1]
        points1 = np.vstack((x1,y1)).T
        for p2 in range(p1,Ndiv+extra):
            s2 = p2*numpoints ; e2 = min(p2*numpoints + numpoints,x.shape[0])
            
            x2 = x[s2:e2] ; y2 = y[s2:e2]
            points2 = np.vstack((x2,y2)).T
            
            dist_ = cdist(points1, points2)
            if s1 == s2 and e1 == e2:
                neighbors_ = np.where((np.triu(dist_,1)<dr/2) & (np.triu(dist_,1)>dr/10))
            else:
                neighbors_ = np.where((dist_<dr/2) & (dist_>dr/10))
            
            ng0 = neighbors_[0] + s1
            ng1 = neighbors_[1] + s2
            if ng0.shape[0] > 0:
                n1 += ng0.tolist() ; n2 += ng1.tolist()

    n1 = np.array(n1)
    n2 = np.array(n2)
    indx = np.argsort(n1)
    n1 = n1[indx]
    n2 = n2[indx]
    neighbors = (n1,n2)
    return neighbors

def findFiberCrossings(xa,ya,xb,yb):
    # xa,ya / xb,yb: start / end points of straight fibers
    # returns (i, j, s, t): fibers i and j cross at start_i + s*(end_i-start_i) = start_j + t*(end_j-start_j)
    dx = xb - xa
    dy = yb - ya
    i,j = np.triu_indices(len(xa),1)

    den = dx[i]*dy[j] - dy[i]*dx[j]
    rx  = xa[j] - xa[i]
    ry  = ya[j] - ya[i]
    with np.errstate(divide="ignore",invalid="ignore"):
        s = (rx*dy[j] - ry*dx[j])/den
        t = (rx*dy[i] - ry*dx[i])/den

    ok = (den != 0) & (s >= 0) & (s <= 1) & (t >= 0) & (t <= 1)
    return (i[ok], j[ok], s[ok], t[ok])

def generateCrossLinksOld(x0,y0,fibers,dr,crossLinkDens):
    points = np.vstack((x0,y0)).T;
    dist = cdist(points, points)
    neighbors = np.where((np.triu(dist,1)<dr/2) & (np.triu(dist,1)>dr/10))

    crossLinkCount = int(len(neighbors[0])*crossLinkDens)
    crossLinkedPairIndex = np.random.choice(np.arange(len(neighbors[0])),crossLinkCount,replace=False)

    crossLinkedPairs = np.vstack((neighbors[0][crossLinkedPairIndex],neighbors[1][crossLinkedPairIndex])).T
    crossLinksLengths = np.sqrt((x0[crossLinkedPairs[:,0]]-x0[crossLinkedPairs[:,1]])**2 + (y0[crossLinkedPairs[:,0]]-y0[crossLinkedPairs[:,1]])**2)

    return (crossLinkedPairs,crossLinksLengths)

def generateCrossLinks(x0,y0,fibers,dr,crossLinkDens):
    n1,n2 = calcNeighborV2(x0,y0,dr)
    neighbors = (n1,n2)

    crossLinkCount = int(len(neighbors[0])*crossLinkDens)
    crossLinkedPairIndex = np.random.choice(np.arange(len(neighbors[0])),crossLinkCount,replace=False)

    crossLinkedPairs = np.vstack((neighbors[0][crossLinkedPairIndex],neighbors[1][crossLinkedPairIndex])).T
    crossLinksLengths = np.sqrt((x0[crossLinkedPairs[:,0]]-x0[crossLinkedPairs[:,1]])**2 + (y0[crossLinkedPairs[:,0]]-y0[crossLinkedPairs[:,1]])**2)

    return (crossLinkedPairs,crossLinksLengths)

def generateCrossLinksNew(x0,y0,fibers,dr,crossLinkDens):
    neighbors = calcNeighborV2(x0,y0,dr)

    crossLinkCount = int(len(neighbors[0])*crossLinkDens)
    crossLinkedPairIndex = np.random.choice(np.arange(len(neighbors[0])),crossLinkCount,replace=False)

    crossLinkedPairs = np.vstack((neighbors[0][crossLinkedPairIndex],neighbors[1][crossLinkedPairIndex])).T
    crossLinksLengths = np.sqrt((x0[crossLinkedPairs[:,0]]-x0[crossLinkedPairs[:,1]])**2 + (y0[crossLinkedPairs[:,0]]-y0[crossLinkedPairs[:,1]])**2)

    return (crossLinkedPairs,crossLinksLengths)

@jit(nopython=True)
def nodes_wrt_bins(binsRow,binsCol,divW,divL,x1,y1):
    # bins are half-open [lo, hi) so a point on a shared edge is counted once; the last row/column also includes its upper edge
    # BinIndex = col + row*divW, or -1 for points outside all bins
    numPoints = np.zeros((divL,divW))
    BinIndex = -np.ones(x1.shape[0])
    for row in range(divL):
        if row == divL-1:
            indW = np.where((binsRow[row] <= y1) & (y1 <= binsRow[row+1]))[0]
        else:
            indW = np.where((binsRow[row] <= y1) & (y1 < binsRow[row+1]))[0]
        for col in range(divW):
            if col == divW-1:
                indL = np.where((binsCol[col] <= x1[indW]) & (x1[indW] <= binsCol[col+1]))[0]
            else:
                indL = np.where((binsCol[col] <= x1[indW]) & (x1[indW] < binsCol[col+1]))[0]
            BinIndex[indW[indL]] = col + row*divW
            numPoints[row][col] = len(indW[indL])
           
    return BinIndex,numPoints
