"""Regression of the inherited terminal classifier with our own grid and scale."""
from patches import S,ANGLES,ctx
import test_terminal as elementary
import test_polar_terminal as elliptic


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for test in [elementary,elliptic]:
        ctx.prec=160
        test.S=S
        print(test.__name__,ANGLES,S,test.run(ANGLES))
