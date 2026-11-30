"""Make the 13-to-10 comparison from the binomial expression in the paper."""
import math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def ternary_gain(p):
    if p == 0:
        return 0.0
    a, b = 1-p, p/2
    capacity = math.log2(3) + a*math.log2(a) + p*math.log2(b)
    row_divergence = (a-b)*math.log2(a/b)
    divergence = 0.0
    for w in range(14):
        prob = math.comb(13,w)*p**w*a**(13-w)
        ratio = (1+2*(13-w)*b/a+w*(a/b+1))/27
        divergence += prob*ratio*math.log2(ratio)
    return 3*capacity-(26/27)*row_divergence+divergence

if __name__ == '__main__':
    pts = [i/1200 for i in range(601)]
    fig, ax = plt.subplots(figsize=(6.25, 2.72), layout='constrained')
    ax.spines[['right','top']].set_visible(False)
    ax.plot(pts,[ternary_gain(p) for p in pts],color='#215C81',linewidth=2.1,label='Three states: Hamming-cell readout')
    ax.axhline(0,color='#31343A',linewidth=1.3,linestyle='--',label='Two states: optimum')
    y=ternary_gain(1/3)
    ax.plot(1/3,y,'o',color='#215C81',ms=4)
    ax.annotate('p = 1/3', xy=(1/3,y), xytext=(7,8), textcoords='offset points',fontsize=9)
    ax.set(xlim=(0,.5),ylim=(-.045,.16),xlabel='Symbol error probability',ylabel='Gain over coordinate readout (bit)')
    ax.legend(loc='upper right',fontsize=8,frameon=False)
    fig.savefig(Path(__file__).with_name('gain.pdf'))
