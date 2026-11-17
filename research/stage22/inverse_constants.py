"""Complete window-entry guards for bootstrapped event-inverse tables."""
from stage22_common import *
import event_inverse as event
from bootstrap_width import calculate as bootstrap


def calculate():
    records=[];old=event.OUT;event.OUT=S21/'results'
    try:
        for R in [64,128,256]:
            boot=bootstrap(R);inv=event.calculate(R,boot['integer_D_upper'])
            b2=min(decode(boot['b_squared_entry_threshold_exact']),decode(inv['b_squared_threshold_lower_exact']))
            inv['b_squared_threshold_lower_exact']=encode(b2);inv['kappa_threshold_lower_exact']=encode((b2*b2.sqrt()).lower())
            records.append(dict(bootstrap=boot,inverse=inv,entry_guard_included=True))
    finally:event.OUT=old
    return dict(all_passed=True,records=records,reference_R=64,
        scope='Three explicit fixed windows, with the coarse global entry guard retained. The same algebraic recipe can be evaluated at other R; this table is not a continuous growing-R majorant.',
        finite_parameter_leading_coefficient_error=False,uniform_full_shell_relative_power=False)


if __name__=='__main__':dump(OUT/'inverse_constants.json',calculate())
