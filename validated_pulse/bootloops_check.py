"""Repeat the enclosure with another time mesh and Taylor order via BootLoops."""
from flint import ctx, fmpq
import baller
from certify import outcome, q

def gap(dps):
    with ctx.workdps(dps):
        centered=outcome(fmpq(5),28,96)
        shifted=outcome(fmpq(626,125),28,96)
        value=centered-shifted
        assert q(186492453,10**15)<value<q(186492454,10**15)
        return value

if __name__=='__main__':
    baller.verify()
    print(baller.solve(gap,target_digits=12,start_dps=70,max_dps=140))
