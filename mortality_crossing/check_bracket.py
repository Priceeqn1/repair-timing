"""Check the bracket independently using the finite-n phase matrices."""
from flint import ctx,fmpq
import baller
from phase_matrices import displacement
from certify_crossing import ROOT_LO,ROOT_HI,slope,ball

if __name__=='__main__':
    baller.verify()
    for endpoint,sign in ((ROOT_LO,-1),(ROOT_HI,1)):
        # The phase generator takes its mortality multiplier in hundredths.
        mortality = 100*fmpq(endpoint.numerator,endpoint.denominator)
        def residual(dps):
            with ctx.workdps(dps):
                return (displacement(3,mortality,dps)
                        -displacement(2,mortality,dps))
        result=baller.solve(residual,target_digits=20,start_dps=75)
        with ctx.workdps(75):
            assert sign*result.ball>0
            assert result.ball.overlaps(slope(ball(endpoint)))
        print(endpoint,result)
