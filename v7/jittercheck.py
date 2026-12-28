"""Exact finite binomial tails and the odd/even second-order coefficients."""
import math
from scipy.optimize import brentq
from scipy.stats import binom, norm

def one(T,n):
    a=brentq(lambda a: a*math.tanh(a)-T/n,0.0,1.0,xtol=1e-16,rtol=1e-15)
    p=(1+math.tanh(a))/2
    value=2*binom.sf(n//2,n,p)-1
    if n%2==0:
        value+=binom.pmf(n//2,n,p)
    # h = a and T = n b(a), so this also probes the odd schedule at equality.
    baseline=2*norm.cdf(math.sqrt(T))-1
    scale=math.exp(-T/2)*norm.pdf(0,scale=math.sqrt(T))
    limit=scale*(T+(3 if n%2 else -3))/6
    return (value-baseline)/a**2,limit

def main():
    cases=0
    for T in (0.125, 0.5, 1.0, 2.0, 3.0, 5.0):
        for odd in (0,1):
            for n in (256+odd,1024+odd,4096+odd,16384+odd,65536+odd):
                observed,predicted=one(T,n)
                assert abs(observed-predicted) < 3/n
                cases+=1
    print('Fixed schedules: %d binomial comparisons at six budgets, even and odd.'%cases)
    print('All |(V-G)/a^2 - limiting coefficient| < 3/n on the stated grid.')
    for n in (65536,65537):
        print('T=1, n=%d: measured %.5f, predicted %.5f.'%(n,*one(1.0,n)))

if __name__ == '__main__':
    main()
