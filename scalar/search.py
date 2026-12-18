"""Search for a positive Bellman storage on a uniform grid."""
def generate(n,q,steps):
    xs=[i/n for i in range(-n,n+1)]
    c=[(1-x*x)/4 for x in xs]
    g=[q+1+u/2-abs(u+0.5) for u in xs]
    for step in range(steps):
        hull=[]
        for x,b,h in zip(xs,c,g):
            a=b/h
            while hull:
                w,z,r=hull[-1]
                split=(z-a)/(x-w)
                if split>r: break
                hull.pop()
            hull.append((x,a,split if hull else -float('inf')))
        new=[]
        k=0
        for u in xs:
            while k+1<len(hull) and hull[k+1][2]<=u+0.5:
                k+=1
            x,a,_=hull[k]
            new.append(q+1+u/2-(x*(u+0.5)+a))
        delta=max(a-b for a,b in zip(g,new))
        g=new
        if step in (1,10,50,100,200,500,1000) or delta<1e-13 or step+1==steps:
            print(step,delta,g[0],g[n],g[-1],len(hull))
        if min(g)<=0 or delta<1e-13: break
    return g

if __name__ == '__main__':
    import sys
    from pathlib import Path
    n=int(sys.argv[1])
    vals=generate(n,0.250875384514,300)
    Path(sys.argv[2]).write_text(''.join(f'{round(v*10**15)}\n' for v in vals))
