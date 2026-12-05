def fiberDiscretize(x0,y0,fibers,dr,crossLinkDens,lmin):
    # Discretizes straight 2-node fibers with spacing ~dr and places crosslinks at true fiber crossings.
    # A fraction crossLinkDens of the crossings is linked: each linked crossing gets a node at the
    # crossing point on both fibers, and the two nodes are joined by a crosslink spring.
    #
    # TO RETURN
    # xdis, ydis: node coordinates
    # discretizedFibers: node indices of each fiber
    # crossLinkedPairs: (Nc,2) node index pairs, crossLinksLengths: rest lengths (0 unless a node is shared)
    # lmin: fibers shorter than lmin are dropped; it is a fixed length so the network is the same for every dr
    import numpy as np
    from .geomProps import findFiberCrossings

    if dr > lmin/4:
        raise ValueError(f"dr = {dr} is too coarse for lmin = {lmin}: the shortest kept fiber needs at least 5 nodes (dr <= lmin/4)")

    xa = np.array([x0[fib[0]] for fib in fibers]) ; ya = np.array([y0[fib[0]] for fib in fibers])
    xb = np.array([x0[fib[1]] for fib in fibers]) ; yb = np.array([y0[fib[1]] for fib in fibers])
    fiblen = np.sqrt((xb-xa)**2 + (yb-ya)**2)
    Nsegs  = (fiblen/dr).astype(int)
    keep   = fiblen >= lmin
    h      = fiblen/np.maximum(Nsegs,1)         # actual node spacing of each fiber

    " crossings are found on the undiscretized fibers, so the crossings and their random draws do not depend on dr "
    (fa,fb,sa,sb) = findFiberCrossings(xa,ya,xb,yb)
    u = np.random.rand(len(fa))

    " a crossing within half a spacing of a fiber end (a clamped boundary node) cannot be linked "
    ka = np.rint(sa*Nsegs[fa]) ; kb = np.rint(sb*Nsegs[fb])
    valid = keep[fa] & keep[fb] & (ka > 0) & (ka < Nsegs[fa]) & (kb > 0) & (kb < Nsegs[fb]) & (u < crossLinkDens)
    fa = fa[valid] ; fb = fb[valid] ; sa = sa[valid] ; sb = sb[valid]
    xc = xa[fa] + sa*(xb[fa]-xa[fa])
    yc = ya[fa] + sa*(yb[fa]-ya[fa])
    Nc = len(fa)

    fiberCrossings = [[] for _ in fibers]       # (s, crossing id, side) on each fiber
    for c in range(Nc):
        fiberCrossings[fa[c]].append((sa[c],c,0))
        fiberCrossings[fb[c]].append((sb[c],c,1))

    crossNode = -np.ones((Nc,2),dtype=int)
    xdis = [] ; ydis = [] ; discretizedFibers = []
    offset = 0
    for fi in range(len(fibers)):
        if not keep[fi]:
            continue
        N = Nsegs[fi]
        sBase = np.linspace(0,1,N+1)
        removed = np.zeros(N+1,dtype=bool)

        " each crossing replaces its nearest base node; if that node is already taken, the crossing is inserted as an extra node "
        " a crossing closer than h/4 to the previous crossing node shares it, to avoid very short segments "
        crossS = [] ; crossTags = []
        for (s,c,side) in sorted(fiberCrossings[fi]):
            if len(crossS) > 0 and (s - crossS[-1])*fiblen[fi] < 0.25*h[fi]:
                crossTags[-1].append((c,side))
                continue
            k = int(np.rint(s*N))
            removed[k] = True
            crossS.append(s)
            crossTags.append([(c,side)])

        sNodes = np.concatenate((sBase[~removed],np.array(crossS)))
        tags   = [None]*int(np.sum(~removed)) + crossTags
        order  = np.argsort(sNodes,kind="stable")

        xs = xa[fi] + sNodes[order]*(xb[fi]-xa[fi])
        ys = ya[fi] + sNodes[order]*(yb[fi]-ya[fi])
        xs[0] = xa[fi] ; xs[-1] = xb[fi] ; ys[0] = ya[fi] ; ys[-1] = yb[fi]
        for n,o in enumerate(order):
            if tags[o] is None:
                continue
            c0,side0 = tags[o][0]
            xs[n] = xc[c0] ; ys[n] = yc[c0]     # exact crossing coordinates, identical on both fibers
            for (c,side) in tags[o]:
                crossNode[c,side] = offset + n

        xdis += xs.tolist() ; ydis += ys.tolist()
        discretizedFibers += [offset + np.arange(len(xs))]
        offset += len(xs)

    xdis = np.array(xdis) ; ydis = np.array(ydis)
    crossLinkedPairs  = crossNode
    crossLinksLengths = np.sqrt((xdis[crossNode[:,0]]-xdis[crossNode[:,1]])**2 + (ydis[crossNode[:,0]]-ydis[crossNode[:,1]])**2) if Nc > 0 else np.zeros(0)
    print("Crossings:",len(valid),"| linked:",Nc)

    return (xdis,ydis,discretizedFibers,crossLinkedPairs,crossLinksLengths)
