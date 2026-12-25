"""Optional speed-up for the minimum of many nonnegative integer dot products.

Each test dot is either computed with all its digits or bounded below
by the current least strictly positive value. Empty intersections of
supports have exactly zero dot product. This optimization can be omitted.
"""


class Batch:
    def __init__(self,columns):
        self.X=list(columns)
        self.Q=1<<29
        self.H=1<<63
        self.R=1+max(map(sum,self.X))//self.Q
        assert self.R>0 and min(map(min,self.X))>=0
        def pack(entries):
            return sum(x<<(64*i) for i,x in enumerate(entries))
        R=self.R
        self.ones=pack([1]*len(self.X))
        self.data=[(pack(a//R for a in col),pack(-(-a//R) for a in col),
                    pack((self.H if a else 0) for a in col)) for col in zip(*self.X,strict=True)]
        self.pairs=0;self.direct=0

    def update(self,y,least):
        self.pairs+=len(self.X)
        H=self.H
        S=1+max(map(abs,y))//self.Q
        bound=H if least is None else -(-least//(self.R*S))
        raw=alive=0
        for a,t in zip(self.data,y,strict=True):
            if t:
                alive|=a[2]
                v=t//S
                raw+=v*a[v<0]
        # The packed lower bounds have absolute value <= Q(Q+n).
        # Subtracting at most H/2 and then adding H keeps final digits
        # strictly between 0 and 2H. Hence a set top bit proves the
        # corresponding dot product is at least 'least'.
        if bound<=H//2:alive&=~(raw+(H-bound)*self.ones)
        while alive:
            i=(alive.bit_length()-1)//64
            v=sum(u*w for u,w in zip(self.X[i],y,strict=True))
            self.direct+=1
            if v<0:raise ValueError("negative pairing",v)
            if v and (least is None or v<least):least=v
            alive^=H<<(64*i)
        return least
