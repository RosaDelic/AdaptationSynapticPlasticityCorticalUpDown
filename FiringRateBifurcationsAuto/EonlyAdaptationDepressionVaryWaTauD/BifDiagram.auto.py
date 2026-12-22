# NOTE: AUTO CONTINUATION ISSUES
# DS = 0.00001, DSMIN = 0.00001
# DSMAX = 0.9 (Canard explosion), DSMAX = 0.2 (Subcritical Hopf)


# 3. Plot results
# 3a. Some imports
import matplotlib.pyplot as plt
from matplotlib import colormaps
from matplotlib.colors import BoundaryNorm
from matplotlib.transforms import Bbox
import numpy as np
import matplotlib.colors as mcolors
dict_color = mcolors.CSS4_COLORS

# 3b. Auxiliary functions
def pt_vals(f):
    return np.array([f[0][i]['PT'] for i in range(len(f[0]))])

def bifs(f,par):
    exceptions = ['No Label', 'RG', 'EP', 'UZ','LP']  # List of exceptions
    return [[f[0][i]['TY name'],f[0][i][par]] for i in range(len(f[0])) if f[0][i]['TY name'] not in exceptions]

col_map = colormaps['Purples']
boundary = BoundaryNorm([0,col_map.N],col_map.N)
Ntons = col_map.N


# Enable LaTeX rendering
plt.rcParams.update({
    "text.usetex": True,  # Use LaTeX for all text
    "font.family": "serif",
    "font.serif": ["Computer Modern"],
})

#  ===========================   1D Bifurcation Diagram   ======================

# Initializing and exploring one-parameter line bifurcations from a fixed point:
# 1. Use Euler integrator up to steady state to initialize the diagram
w_a=2
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'tau_D':100, 'w_a' : w_a})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],DS="-")

#3. If label HB is found, continue the limit cycle solutions (ISW=1,IPS=2) emerging from the first Hopf. (2 Period Doubling appear)
hb=fp1('HB1')
lc1=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=20000,ISW=1,DSMAX=1)#,UZSTOP = {'w_a' : 10})




# ===================   Figure: 1D Bifurcation Diagram   ===================
fig1=plt.figure(figsize=(15,7))
ax=plt.axes()
plt.title(r'$I_{ext}^E =$ '+str(Iext_e),fontsize=60,fontname='Times New Roman',pad=60)
plt.xlabel(r'$\tau_D$',fontsize=60,fontname='Times New Roman')
plt.ylabel('$r_E$',fontsize=60,fontname='Times New Roman')
plt.xticks(fontsize=60)
plt.yticks(fontsize=60)
# General case
plt.scatter(fp1['tau_D'],fp1['r_e'], c=Ntons * (pt_vals(fp1) < 0) + 2 * (pt_vals(fp1) > 0), cmap='PuRd', s=12,norm=boundary)

plt.scatter(lc1['tau_D'],lc1['y_max'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc1['tau_D'],lc1['y_min'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)

ax.text(0.95, 0.05, r'$w_{Na} = '+str(w_a)+'$',transform=ax.transAxes,ha='right',va='bottom',fontsize=60,zorder=100,bbox=dict(facecolor='white',edgecolor='none',alpha=1.0,boxstyle='round,pad=0.1'))

plt.xlim([0,60])
plt.ylim([0,25])
plt.yticks([0,10,20,30])
plt.savefig('Depression_'+str(w_a)+'.pdf', dpi=600,bbox_inches='tight')
plt.show()


#  ===========================   2D Bifurcation Diagram   ======================

# Initializing and exploring one-parameter line bifurcations from a fixed point:
# 1. Use Euler integrator up to steady state to initialize the diagram
w_a=1.25
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'tau_D':100, 'w_a' : w_a})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],DS="-")
hb=fp1('HB1')
lc1=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=100000,ISW=1,DSMAX=0.1)

#3. If label LP is found in Eq. Point, continue equilibrium point
hom_point = lc1('LP4')
hom1 = run(hom_point,ISW=1,ICP=[1,2,11],ISP=0)
hom2 = run(hom_point,ISW=1,ICP=[1,2,11],ISP=0,DS="-")
hom = merge(hom1+hom2)

#4. If label HB is found, continue the limit cycle solutions (ISW=1,IPS=2) emerging from the first Hopf
hb=fp1('HB1')
lc1a_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
lc1b_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
lc1_2d=merge(lc1a_2d+lc1b_2d)
lc1_2d_rel=relabel(lc1_2d)

# 4. If label LP is found in limit cycle, continue in 2D to find bistability part
lp1 = lc1('LP3')
sd_lc=run(lp1,IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc_bifa=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc=run(lp1,IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sd_lc_bifb=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc=merge(sd_lc_bifa+sd_lc_bifb)
sd_lc_rel=relabel(sd_lc)


# ===================   Figure: 2D Bifurcation Diagram No filled   ===================

fig2=plt.figure(figsize=(15,12))
#Customize axis
ax=plt.axes()
plt.xlabel(r'$\tau_D$',fontsize=30,fontname='Times New Roman')
plt.ylabel(r'$w_{Na}$',fontsize=30,fontname='Times New Roman')
plt.xticks(fontsize=20)
plt.yticks(fontsize=20)
# Homoclinic --> DarkRed
plt.plot(hom['tau_D'],hom['w_a'],linewidth=2, color = dict_color["firebrick"])
# Hopf Bifurcation (UP) --> Purple
plt.plot(lc1_2d['tau_D'],lc1_2d['w_a'],linewidth=2, color = dict_color["indigo"])
#Fold of limit cycles
plt.plot(sd_lc['tau_D'],sd_lc['w_a'],linewidth=2, color = dict_color["seagreen"])
plt.xticks([0,10,20,30],fontsize=30)
plt.yticks([0,0.5,1,1.5,2,2.5,3],fontsize=30)
plt.xlim([0,32])
plt.ylim([0,3])

from matplotlib.lines import Line2D

legend_handles = [
    Line2D([0], [0],
           color='purple',
           linewidth=3,
           linestyle='-',
           label='Supercritical Hopf'),

    Line2D([0], [0],
           color='purple',
           linewidth=3,
           linestyle='--',
           label='Subcritical Hopf'),

    Line2D([0], [0],
           color='seagreen',
           linewidth=3,
           linestyle='-',
           label='Fold of Limit Cycles'),

    Line2D([0], [0],
           color='firebrick',
           linewidth=3,
           linestyle='-',
           label='Homoclinic')
]

ax.legend(
    handles=legend_handles,
    loc='lower left',
    bbox_to_anchor=(0.05, -0.02),
    fontsize=30,
    frameon=False,
    ncol=1
)

plt.savefig('2D.pdf', dpi=600,bbox_inches='tight')

