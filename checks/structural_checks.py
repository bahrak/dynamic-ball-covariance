#!/usr/bin/env python3
"""Independent small-instance checks of the packing/extraction and probe identities.

This is an executable sanity check, not a proof and not part of the timed C++
benchmark. Standard library only; deterministic random trials; includes ties.
"""
import argparse
import random
from fractions import Fraction


def rank_aggs(points):
    """For a single center layer return its A/B/C inclusive leaf ranks."""
    out=[]
    for x,y in points:
        A=sum(a<=x for a,b in points)
        B=sum(b<=y for a,b in points)
        C=sum(a<=x and b<=y for a,b in points)
        out.append((A,B,C))
    return out


def ne_energy(points):
    return sum(sum(a>x and b>y for a,b in points)**2 for x,y in points)


def sw_energy(points):
    return sum(sum(a<x and b<y for a,b in points)**2 for x,y in points)


def packed_G(layers,k):
    """Directly compute the cleared scalar BCov numerator on two packed metrics."""
    r=len(layers); m=len(layers[0]); assert all(len(L)==m for L in layers)
    xvalues=[x for L in layers for x,y in L]
    yvalues=[y for L in layers for x,y in L]
    xlo=min(xvalues); ylo=min(yvalues)
    K=max(max(xvalues)-xlo,max(yvalues)-ylo)+1
    M0=10*K*r
    # Center copies co-locate; each leaf has its own metric identity.
    sample=[('c',h) for h in range(r) for _ in range(k)] + [('z',z) for z in range(m)]
    n=len(sample)
    def dist(p,q,which):
        tp,ip=p; tq,iq=q
        if tp==tq=='c': return 0 if ip==iq else 3*M0
        if tp==tq=='z': return 0 if ip==iq else 3*M0
        h,z=(ip,iq) if tp=='c' else (iq,ip)
        v=layers[h][z][which]
        return 2*M0+2*K*(h+1)+(v-(xlo if which==0 else ylo))
    dx=[[dist(p,q,0) for q in sample] for p in sample]
    dy=[[dist(p,q,1) for q in sample] for p in sample]
    # Metric triangle inequality on every sample point triple.
    for d in (dx,dy):
        assert all(d[i][j]==d[j][i] for i in range(n) for j in range(n))
        assert all(d[i][j]<=d[i][l]+d[l][j] for i in range(n) for j in range(n) for l in range(n))
    # Reverse center-distance orders are identical in x and y for each leaf.
    for z in range(m):
        idx=r*k+z
        assert all(dx[idx][(h-1)*k] < dx[idx][h*k] and dy[idx][(h-1)*k] < dy[idx][h*k] for h in range(1,r))
    G=0
    for i in range(n):
        for j in range(n):
            A=sum(dx[i][l]<=dx[i][j] for l in range(n))
            B=sum(dy[i][l]<=dy[i][j] for l in range(n))
            C=sum(dx[i][l]<=dx[i][j] and dy[i][l]<=dy[i][j] for l in range(n))
            G+=(n*C-A*B)**2
    return G


def baseline(r,k,m):
    n=r*k+m
    return r*k**4*(n-k)**2 + m*k*sum((1+h*k)**2*(n-1-h*k)**2 for h in range(1,r+1)) + m*(n-1)**2


def scalar_extraction(layers):
    r=len(layers); m=len(layers[0])
    gs=[]
    for s in (0,1,2):
        # The same increasing southwest chain is inserted into every layer.
        # Original coordinates here are nonnegative, so padding is strictly SW.
        pads=[(-10+sidx,-10+sidx) for sidx in range(s)]
        withpads=[pads+layer for layer in layers]
        R=[packed_G(withpads,k)-baseline(r,k,m+s) for k in (1,2,3,4,5)]
        phi=5*R[0]-5*R[1]+Fraction(10,3)*R[2]-Fraction(5,4)*R[3]+Fraction(1,5)*R[4]
        assert phi.denominator==1
        expected_phi=0
        for L in withpads:
            for A,B,C in rank_aggs(L):
                expected_phi+=((m+s)*C-A*B)**2
        assert phi==expected_phi, ('multiplicity extraction',phi,expected_phi)
        Z=sum(ell**2*(m+s-ell)**2 for ell in range(1,s+1))
        gs.append(phi-r*Z)
    recovered=(gs[2]-2*gs[1]+gs[0])/2
    expected=sum(ne_energy(L) for L in layers)
    assert recovered==expected, ('padding extraction',recovered,expected)
    # Inclusive-rank inclusion/exclusion, including ties.
    for L in layers:
        for p,(A,B,C) in zip(L,rank_aggs(L)):
            assert m+C-A-B==sum(x>p[0] and y>p[1] for x,y in L)


def source_probe_check(rng,t):
    r=t*t; B=100*t*t
    M=[[[rng.randrange(2) for b in range(t)] for a in range(t)] for h in range(r)]
    u=[[rng.randrange(2) for a in range(t)] for h in range(r)]
    def T(a,b): return (B*(a+2)+2*t+(b+1), B*(b+2)+2*t+(a+1))
    def S(a): return (B*(a+2)+t,-10*B-(a+1))
    def Q(b): return (-10*B-(b+1),B*(b+2)+t)
    def Z(j): return (10*B*t+j,-10*B*t-j)
    worlds=[[],[]]
    for h in range(r):
        targets=[T(a,b) if M[h][a][b] else Z(a*t+b+1) for a in range(t) for b in range(t)]
        worlds[0].append(targets[:]); worlds[1].append(targets[:])
    for a in range(t):
        for h in range(r):
            diff=u[h][a]-(u[h][a-1] if a else 0)
            worlds[0][h].append(S(a) if diff>0 else Z(t*t+a+1))
            worlds[1][h].append(S(a) if diff<0 else Z(t*t+a+1))
    suffix=[]
    for b in range(t):
        E0=sum(sw_energy(worlds[0][h]) for h in range(r))
        E1=sum(sw_energy(worlds[1][h]) for h in range(r))
        for h in range(r):
            worlds[0][h].append(Q(b)); worlds[1][h].append(Q(b))
        D0=sum(sw_energy(worlds[0][h]) for h in range(r))-E0
        D1=sum(sw_energy(worlds[1][h]) for h in range(r))-E1
        assert (D0-D1)%2==0
        sb=(D0-D1)//2
        expected=sum(u[h][a]*M[h][a][ell] for h in range(r) for a in range(t) for ell in range(b,t))
        assert sb==expected, ('probe suffix',sb,expected)
        suffix.append(sb)
    suffix.append(0)
    for b in range(t):
        expected_col=sum(u[h][a]*M[h][a][b] for h in range(r) for a in range(t))
        assert suffix[b]-suffix[b+1]==expected_col


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--packing-trials',type=int,default=30)
    p.add_argument('--gadget-trials',type=int,default=100)
    args=p.parse_args()
    rng=random.Random(0xBC0F2027)
    for i in range(args.packing_trials):
        r=rng.choice((1,2,3))
        m=rng.choice((2,3,4,5))
        layers=[[(rng.randrange(4),rng.randrange(4)) for z in range(m)] for h in range(r)]
        scalar_extraction(layers)
    for i in range(args.gadget_trials):
        source_probe_check(rng,rng.choice((2,3)))
    print(f'PASS: {args.packing_trials} packed-metric and scalar-extraction tests (with ties); '
          f'{args.gadget_trials} source/probe checks.')

if __name__=='__main__':main()
