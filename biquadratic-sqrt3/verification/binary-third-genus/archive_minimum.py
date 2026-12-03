"""Recompute actual minima of every emitted finite candidate by the 75-point theorem."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct
import numpy as np
from minimum import Y_BOXES,evaluate

HERE=Path(__file__).parent
COVER=HERE.parent/"binary-third-cover"


def run():
    records=json.loads((COVER/"results.json").read_bytes())
    expected={tuple(r[:2]):r for r in records["head_results"]}
    coeff=np.array([[evaluate(f,p,q,s,t) for s,t,px,qx in Y_BOXES for p in range(-px,px+1)
                     for q in range(-qx,qx+1)] for f in np.eye(6,dtype=np.int64)])
    digest=sha256()
    points=attained=actual_window=0
    archive=COVER/"witnesses.bin.gz"
    with gzip.open(archive,"rb") as fh:
        assert fh.read(8)==b"SQ6RAY01"
        heads,=struct.unpack("<I",fh.read(4))
        assert heads==len(expected)
        for _ in range(heads):
            a,h,length=struct.unpack("<HHI",fh.read(8))
            row=expected.pop((a,h))
            assert row[4]==length
            digest.update(struct.pack("<HH",a,h))
            if not length:
                assert row[6]==row[9]==0
                continue
            rays=np.frombuffer(fh.read(length*18),dtype="<i2").reshape((-1,9)).astype(np.int64)
            counts=rays[:,4]
            assert (counts>0).all()
            u,v,start,e=np.repeat(rays[:,:4],counts,axis=0).T
            c=start+4*(np.arange(len(start))-np.repeat(np.cumsum(counts)-counts,counts))
            assert row[6]==len(c)
            n=a*a-12*h*h
            F=np.column_stack((np.full_like(u,a),np.full_like(u,h),u,v,c,e))
            d=a*c+12*h*e-u*u-3*v*v
            f=2*(a*e+h*c-u*v)
            nd=d*d-3*f*f
            assert (16*nd>=n*n).all()
            assert (d*(a*a+12*h*h)-12*a*h*f>=2*np.abs(f*(a*a+12*h*h)-4*a*h*d)).all()
            assert (2*np.abs(a*u-6*h*v)<=n).all() and (2*np.abs(a*v-2*h*u)<=n).all()
            minimum=[]
            for i in range(0,len(F),2048):
                real=F[i:i+2048]@coeff[:,:,0]
                rad=F[i:i+2048]@coeff[:,:,1]
                values=real*real-3*rad*rad
                assert (values>0).all()
                minimum.append(np.minimum(n,values.min(axis=1)))
            mu=np.concatenate(minimum)
            equal=int(np.count_nonzero(mu==n))
            assert row[9]==equal
            points+=len(F)
            attained+=equal
            actual_window+=int(np.count_nonzero((mu>1200)&(mu<129600)&(16*nd>=mu*mu)&(nd<8100*mu)))
            digest.update(np.column_stack((F[:,2:],mu)).astype("<i8").tobytes())
        assert not expected and fh.read(1)==b""
    out=dict(status="PASS",checked_heads=heads,all_targets=points,minimum_is_head=attained,
             in_true_numeric_window=actual_window,full_minimum_stream_sha256=digest.hexdigest(),
             witness_archive_sha256=sha256(archive.read_bytes()).hexdigest(),
             minimum_source_sha256=sha256((HERE/"minimum.py").read_bytes()).hexdigest())
    (HERE/"archive-minimum.json").write_bytes((json.dumps(out,indent=2)+"\n").encode())
    print(out)


if __name__=="__main__":
    run()
