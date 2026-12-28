"""Refined torus grids for gaps in the limsup spectra, standard library only."""

def certificate(a,b,H,depth):
    # If both limsups are below H/600, a sufficiently late orbit must
    # stay in each surviving grid. Every old cell has four children.
    cells=None
    counts=[]
    shifts=[(p,q) for p in range(11) for q in range(19)
            if -7<7*p-4*q<5 and -7<7*q-12*p<13]
    for r in range(depth+1):
        N=600<<r
        if cells is None:
            start=((i,j) for i in range(N) for j in range(N))
        else:
            start=((2*i+h,2*j+k) for i,j in cells for h in (0,1) for k in (0,1))
        def left(i,j,d):
            return (a*i+d*j+min(d,0))%N
        def allowed(x):
            return x<(H<<r) or x+a+b>=N
        cells={(i,j) for i,j in start if allowed(left(i,j,b)) and allowed(left(i,j,-b))}
        edges=[]
        for i,j in cells:
            u,v=7*i+4*j,12*i+7*j
            for p,q in shifts:
                target=((u+p)%N,(v+q)%N)
                if target in cells:
                    edges.append(((i,j),target))
        while True:
            keep={x for x,y in edges} & {y for x,y in edges}
            if keep==cells:
                break
            cells=keep
            edges=[(x,y) for x,y in edges if x in keep and y in keep]
        counts.append(len(cells))
    # A wrapping cell can only meet the allowed arc on its short initial piece.
    maxend=max((x+a+b if x+a+b<N else x+a+b-N)
               for i,j in cells for x in (left(i,j,b),left(i,j,-b)))
    print((a,b),H,counts,(maxend,N))
    return maxend,N

if __name__ == "__main__":
    for a,b,H,depth,bound in [
        (7,3,139,5,4296), (7,3,179,5,4785),
        (7,3,217,6,12810), (13,5,258,3,2018),
    ]:
        if certificate(a,b,H,depth) != (bound,600<<depth):
            raise ArithmeticError("spectral gap certificate")
