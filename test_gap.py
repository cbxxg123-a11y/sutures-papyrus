import unittest
import numpy as np
from span import Neighbors,unit,norm
from curves import generate,T,LABELS
from traces import chain
import defusedxml.ElementTree as ET

def toy():
    x=np.linspace(-48.,144.,49)
    p=np.stack([x,5*np.sin(x*np.pi/96.),0*x],axis=1)
    return p[12::-1],p[36:],{1:p+[0,8,0],2:p+[0,-9,0],3:p+[0,0,15]}

class Geometry(unittest.TestCase):
    def test_order(self):
        xml='<thing><nodes>'+''.join(f'<node id="{i}" x="{i}" y="1" z="2"/>' for i in (1,0,2))
        xml+='</nodes><edges><edge source="1" target="0"/><edge source="1" target="2"/></edges></thing>'
        p,k=chain(ET.fromstring(xml))
        self.assertEqual(k.tolist(),[0,1,2])
        self.assertEqual(p[:,0].tolist(),[0.,1.,2.])
    def test_frozen_endpoints_and_shape(self):
        a,b,r=toy()
        out,ref=generate(a,b,Neighbors(r))
        self.assertEqual(tuple(out),LABELS)
        for p in out.values():
            self.assertEqual(p.shape,(33,3))
            np.testing.assert_array_equal(p[[0,-1]],[a[0],b[0]])
            self.assertTrue(np.all(np.isfinite(p)))
        self.assertEqual(len(ref.names),3)
        self.assertGreater(out['joint'][16,1],3.)
        self.assertLess(out['joint'][16,1],7.)
    def test_translation_and_orthogonal_motion(self):
        a,b,r=toy()
        R=np.linalg.qr(np.random.default_rng(90).normal(size=(3,3)))[0]
        transform=lambda s:s@R+[114,351,-744]
        x,_=generate(a,b,Neighbors(r))
        y,_=generate(transform(a),transform(b),Neighbors({k:transform(s) for k,s in r.items()}))
        for k in x:
            np.testing.assert_allclose(transform(x[k]),y[k],atol=1.e-8)
    def test_orientation_of_supports(self):
        a,b,r=toy()
        x,u=generate(a,b,Neighbors(r))
        y,v=generate(a,b,Neighbors({k:s[::-1]for k,s in r.items()}))
        np.testing.assert_array_equal(u.names,v.names)
        for k in x:
            np.testing.assert_allclose(x[k],y[k],atol=1.e-9)
    def test_left_right(self):
        a,b,r=toy()
        x,_=generate(a,b,Neighbors(r))
        y,_=generate(b,a,Neighbors(r))
        for k in x:
            np.testing.assert_allclose(x[k],y[k][::-1],atol=1.e-9)
    def test_invisible_target(self):
        a,b,r=toy()
        x,_=generate(a,b,Neighbors(r))
        for f in (0.,10.,2000.):
            m=np.column_stack([96*T,f*np.sin(3*T),15*T])
            y,ref=generate(a,b,Neighbors({**r,5:m}),ignore={5})
            self.assertNotIn(5,ref.names)
            for k in x:
                np.testing.assert_array_equal(x[k],y[k])
    def test_no_support_fallback(self):
        a,b,r=toy()
        x,_=generate(a,b,Neighbors({}))
        np.testing.assert_allclose(x['joint'],x['tuned_ends'])
        y,v=generate(a,b,Neighbors(r),ignore=set(r))
        self.assertEqual(len(v.names),0)
        np.testing.assert_allclose(x['joint'],y['joint'])
    def test_nonmonotone_reference_is_rejected(self):
        a,b,r=toy()
        s=r[1].copy()
        s[19,0]=s[16,0]
        _,ref=generate(a,b,Neighbors({9:s}))
        self.assertEqual(len(ref.names),0)
    def test_reject_input(self):
        a,b,r=toy()
        for p,q in [(a,a),(a[:1],b),(a*.0+np.nan,b)]:
            with self.assertRaises(ValueError):
                generate(p,q,Neighbors(r))

if __name__=="__main__":unittest.main()
