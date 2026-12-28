# Step 040b. Upside-down light curves near the ecliptic: asteroids crossing a star brighten it for hours, and upside down that is a dip. Prints rates by distance from the ecliptic.
import sys
import numpy as np,os
A='planet_data/processed/dips/all/'
def lat(ra,de): e=np.radians(23.4393); a,d=np.radians(ra),np.radians(de); return np.degrees(np.arcsin(np.sin(d)*np.cos(e)-np.cos(d)*np.sin(e)*np.sin(a)))
B=[0,8,12,16,20,25,30,40,60,90]
for S in (map(int, sys.argv[1:]) if len(sys.argv) > 1 else (4, 30, 14, 40)):
    if not os.path.exists(f'{A}{S}_upside.npz'): continue
    st=np.load(f'{A}{S}_stars.npz'); b=np.abs(lat(st['meta'][:,3],st['meta'][:,4])); print('sector',S)
    R={}
    for m in ('upside','real'):
        z=np.load(f'{A}{S}_{m}.npz'); 
        for L in (8,10):
            q=z['ok']&(z['signal']>=L); one=np.bincount(z['star'][q],minlength=len(b))==1; R[m,L]=one
            if m=='upside': 
                k=z['star'][q]; R['len']=np.median(z['len'][q][b[k]<20]) if (b[k]<20).any() else 0
    for lo,hi in zip(B[:-1],B[1:]):
        q=(b>=lo)&(b<hi)
        if q.sum()>500: print(f'  {lo:2d}-{hi} deg: {q.sum():6d} stars; stars with one lone dip per 1,000: upside down {1000*R["upside",8][q].mean():6.2f} at 8, {1000*R["upside",10][q].mean():6.2f} at 10 | real {1000*R["real",8][q].mean():5.2f} at 8, {1000*R["real",10][q].mean():5.2f} at 10')
