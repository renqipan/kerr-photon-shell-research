"""Keep the original BV; integrate the cap half-width on finer phase slabs."""
from stage24_common import *
import bv_integral as kernel
from bv_kernel import beta_box
BaseFunctional=kernel.Functional


class Functional(BaseFunctional):
    def cell(self,kind,a,b,ta,tb,sign,path):
        saved=kernel.field;capture={}
        def wrapped(*args,**kwargs):
            data=saved(*args,**kwargs);capture['A']=data['A'];return data
        kernel.field=wrapped
        try:r=super().cell(kind,a,b,ta,tb,sign,path)
        finally:kernel.field=saved
        if kind=='mid' or r['status']=='zero_cap_latitude':return r
        assert self.scene.fold
        x,w=arb(r['x_box']),arb(r['w_box']);A=capture['A'];mass=arb(0);slabs=[]
        for j in range(8):
            lo=arb(ta)+(arb(tb)-arb(ta))*j/8;hi=arb(ta)+(arb(tb)-arb(ta))*(j+1)/8
            beta=beta_box(self.scene.k,x,w,B.interval(lo,hi));mass+=beta*(hi-lo)
            slabs.append(dict(t_low_exact=encode(lo),t_high_exact=encode(hi),beta_exact=encode(beta)))
        value=A*mass/arb.pi()*(self.uhi-self.ulo)*(arb(b)-arb(a))
        old={k:r[k] for k in ['average_lower','average_upper']}
        r['average_lower']=str(max(arb(r['average_lower']).lower(),value.lower()))
        r['average_upper']=str(min(arb(r['average_upper']).upper(),value.upper()))
        assert arb(r['average_lower'])<=arb(r['average_upper'])
        r['average_quadrature']=dict(original_bounds=old,density_exact=encode(A),beta_integral_exact=encode(mass),slabs=slabs)
        return r
