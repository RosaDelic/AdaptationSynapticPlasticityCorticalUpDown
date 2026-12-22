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
se = 1
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'w_a':0, 'se' : se})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (1 Hopf)
ic=init(201)
fp=run(ic,IPS=1,NMX=50000,ISW=1,ICP=[1,2],DSMAX=0.1)#,DS="-")#,UZSTOP={'w_a' : 20})
#3. If label HB is found, ontinue the limit cycle solutions (ISW=1,IPS=2) emerging from the first Hopf. (1 Period Doubling and 1 Torus Bifurcation appear)
hb=fp('HB1')
lc1=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=100000,ISW=1,DSMAX=0.1)#,UZSTOP = {'w_a' : 10})
#4. Branch switch for period-doubling (This connects with the second Period Doubling found before) --> (new Period Doubling appear)
bsw_1=lc1('PD1')
bsw_bif_1=run(bsw_1,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=100000,ISW=-1, DSMAX=0.1,UZSTOP={})

# -------------------    4. Try to continue from periodic orbit  ----------------
#Each time we need to change in c.wc.1 the .dat file that we import
#And in the fortran file change the parameters in initial condition
# =========  w_a = 3  =========  (1^2 pattern)
lc1_a=run('WCmodel', c='wc.3')
lc2_a=run('WCmodel', c='wc.3',DS="-")
lc_w3 = merge(lc1_a+lc2_a)

# =========  w_a = 2.8  =========  (1^3 pattern)
lc1_a=run('WCmodel', c='wc.2_8')
lc2_a=run('WCmodel', c='wc.2_8',DS="-")
lc_w2_8 = merge(lc1_a+lc2_a)

# =========  w_a = 2.5  =========  (1^4 pattern)
lc1_a=run('WCmodel', c='wc.2_5')
lc2_a=run('WCmodel', c='wc.2_5',DS="-")
lc_w2_5 = merge(lc1_a+lc2_a)

# =========  w_a = 2.3  =========  (1^5 pattern)
lc1_a=run('WCmodel', c='wc.2_3')
lc2_a=run('WCmodel', c='wc.2_3',DS="-")
lc_w2_3 = merge(lc1_a+lc2_a)

# =========  w_a = 2.1  =========  (1^6 pattern)
lc1_a=run('WCmodel', c='wc.2_1')
lc2_a=run('WCmodel', c='wc.2_1',DS="-")
lc_w2_1 = merge(lc1_a+lc2_a)

# =========  w_a = 2  =========  (1^7 pattern)
lc1_a=run('WCmodel', c='wc.2')
lc2_a=run('WCmodel', c='wc.2',DS="-")
lc_w2_0 = merge(lc1_a+lc2_a)

# =========  w_a = 1.9  =========  (1^8 pattern)
lc1_a=run('WCmodel', c='wc.1_9')
lc2_a=run('WCmodel', c='wc.1_9',DS="-")
lc_w1_9 = merge(lc1_a+lc2_a)

# =========  w_a = 1.8  =========  (1^9 pattern)
lc1_a=run('WCmodel', c='wc.1_8')
lc2_a=run('WCmodel', c='wc.1_8',DS="-")
lc_w1_8 = merge(lc1_a+lc2_a)

# =========  w_a = 1.5  =========  (1^15 pattern)
lc1_a=run('WCmodel', c='wc.1_5')
lc2_a=run('WCmodel', c='wc.1_5',DS="-")
lc_w1_5 = merge(lc1_a+lc2_a)

# w_a = 1.25  ==>  (1^31 pattern)


# ===================   Figure: 1D Bifurcation Diagram   ===================
fig1=plt.figure(figsize=(15,7))
ax=plt.axes()
plt.xlabel(r'$w_{Na}$',fontsize=60,fontname='Times New Roman')
plt.ylabel(r'$r_E$',fontsize=60,fontname='Times New Roman')
plt.xticks(fontsize=60)
plt.yticks(fontsize=60)
# General case
plt.scatter(fp['w_a'],fp['r_e'], c=Ntons * (pt_vals(fp) < 0) + 2 * (pt_vals(fp) > 0), cmap='PuRd', s=12,norm=boundary)
# Original limit cycle
plt.scatter(lc1['w_a'],lc1['y_max'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc1['w_a'],lc1['y_min'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)
#First PD originated at limit cycle: 1^0 pattern
plt.scatter(bsw_bif_1['w_a'],bsw_bif_1['y_max'], c=Ntons * (pt_vals(bsw_bif_1) < 0) + 2 * (pt_vals(bsw_bif_1) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(bsw_bif_1['w_a'],bsw_bif_1['y_min'], c=Ntons * (pt_vals(bsw_bif_1) < 0) + 2 * (pt_vals(bsw_bif_1) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^2 pattern
plt.scatter(lc_w3['w_a'],lc_w3['y_max'], c=Ntons * (pt_vals(lc_w3) < 0) + 2 * (pt_vals(lc_w3) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w3['w_a'],lc_w3['y_min'], c=Ntons * (pt_vals(lc_w3) < 0) + 2 * (pt_vals(lc_w3) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^3 pattern
plt.scatter(lc_w2_8['w_a'],lc_w2_8['y_max'], c=Ntons * (pt_vals(lc_w2_8) < 0) + 2 * (pt_vals(lc_w2_8) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w2_8['w_a'],lc_w2_8['y_min'], c=Ntons * (pt_vals(lc_w2_8) < 0) + 2 * (pt_vals(lc_w2_8) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^4 pattern
plt.scatter(lc_w2_5['w_a'],lc_w2_5['y_max'], c=Ntons * (pt_vals(lc_w2_5) < 0) + 2 * (pt_vals(lc_w2_5) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w2_5['w_a'],lc_w2_5['y_min'], c=Ntons * (pt_vals(lc_w2_5) < 0) + 2 * (pt_vals(lc_w2_5) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^5 pattern
plt.scatter(lc_w2_3['w_a'],lc_w2_3['y_max'], c=Ntons * (pt_vals(lc_w2_3) < 0) + 2 * (pt_vals(lc_w2_3) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w2_3['w_a'],lc_w2_3['y_min'], c=Ntons * (pt_vals(lc_w2_3) < 0) + 2 * (pt_vals(lc_w2_3) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^6 pattern
plt.scatter(lc_w2_1['w_a'],lc_w2_1['y_max'], c=Ntons * (pt_vals(lc_w2_1) < 0) + 2 * (pt_vals(lc_w2_1) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w2_1['w_a'],lc_w2_1['y_min'], c=Ntons * (pt_vals(lc_w2_1) < 0) + 2 * (pt_vals(lc_w2_1) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^7 pattern
plt.scatter(lc_w2_0['w_a'],lc_w2_0['y_max'], c=Ntons * (pt_vals(lc_w2_0) < 0) + 2 * (pt_vals(lc_w2_0) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w2_0['w_a'],lc_w2_0['y_min'], c=Ntons * (pt_vals(lc_w2_0) < 0) + 2 * (pt_vals(lc_w2_0) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^8 pattern
plt.scatter(lc_w1_9['w_a'],lc_w1_9['y_max'], c=Ntons * (pt_vals(lc_w1_9) < 0) + 2 * (pt_vals(lc_w1_9) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w1_9['w_a'],lc_w1_9['y_min'], c=Ntons * (pt_vals(lc_w1_9) < 0) + 2 * (pt_vals(lc_w1_9) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^9 pattern
plt.scatter(lc_w1_8['w_a'],lc_w1_8['y_max'], c=Ntons * (pt_vals(lc_w1_8) < 0) + 2 * (pt_vals(lc_w1_8) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w1_8['w_a'],lc_w1_8['y_min'], c=Ntons * (pt_vals(lc_w1_8) < 0) + 2 * (pt_vals(lc_w1_8) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^15 pattern
plt.scatter(lc_w1_5['w_a'],lc_w1_5['y_max'], c=Ntons * (pt_vals(lc_w1_5) < 0) + 2 * (pt_vals(lc_w1_5) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc_w1_5['w_a'],lc_w1_5['y_min'], c=Ntons * (pt_vals(lc_w1_5) < 0) + 2 * (pt_vals(lc_w1_5) > 0), cmap='Purples', s=12,norm=boundary)

hb_point = fp('HB1')['w_a']
tr_point = lc1('TR1')['w_a']
pd_point =  lc1('PD2')['w_a']

ax.axvline(x=hb_point, color='black', linestyle='--', linewidth=2)
ax.axvline(x=tr_point, color='black', linestyle='--', linewidth=2)
ax.axvline(x=pd_point, color='black', linestyle='--', linewidth=2)

# Labels outside the plot, on the right
ax.text(pd_point, 1.01, 'PD',
        transform=ax.get_xaxis_transform(),
        ha='center', va='bottom',
        fontsize=50, clip_on=False)

ax.text(tr_point+0.1, 1.01, 'TR',
        transform=ax.get_xaxis_transform(),
        ha='center', va='bottom',
        fontsize=50, clip_on=False)
        
ax.text(hb_point-0.2, 1.01, 'HB',
        transform=ax.get_xaxis_transform(),
        ha='center', va='bottom',
        fontsize=50, clip_on=False)


ax.text(0.95, 0.15, r'$\tau_D \to 0$',transform=ax.transAxes,ha='right',va='bottom',fontsize=60,zorder=100,bbox=dict(facecolor='white',edgecolor='none',alpha=1.0,boxstyle='round,pad=0.1'))
plt.xlim([0,6])
plt.xticks([0,1,2,3,4,5,6])
plt.ylim([0,30])
plt.yticks([0,10,20,30])

plt.xlim([1,5])
plt.ylim([1,15])

plt.savefig('IsolasVaryWaDownsampled.pdf', dpi=600,bbox_inches='tight')


fig1=plt.figure(figsize=(15,7))
ax=plt.axes()
plt.xlabel(r'$w_{Na}$',fontsize=60,fontname='Times New Roman')
plt.ylabel('Period (T)',fontsize=60,fontname='Times New Roman')
plt.xticks(fontsize=60)
plt.yticks(fontsize=60)
# General case
#plt.scatter(fp['w_a'],fp['r_e'], c=Ntons * (pt_vals(fp) < 0) + 2 * (pt_vals(fp) > 0), cmap='PuRd', s=12,norm=boundary)
# Original limit cycle
plt.scatter(lc1['w_a'],lc1['PERIOD'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)

#First PD originated at limit cycle: 1^0 pattern
plt.scatter(bsw_bif_1['w_a'],bsw_bif_1['PERIOD'], c=Ntons * (pt_vals(bsw_bif_1) < 0) + 2 * (pt_vals(bsw_bif_1) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^2 pattern
plt.scatter(lc_w3['w_a'],lc_w3['PERIOD'], c=Ntons * (pt_vals(lc_w3) < 0) + 2 * (pt_vals(lc_w3) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^3 pattern
plt.scatter(lc_w2_8['w_a'],lc_w2_8['PERIOD'], c=Ntons * (pt_vals(lc_w2_8) < 0) + 2 * (pt_vals(lc_w2_8) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^4 pattern
plt.scatter(lc_w2_5['w_a'],lc_w2_5['PERIOD'], c=Ntons * (pt_vals(lc_w2_5) < 0) + 2 * (pt_vals(lc_w2_5) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^5 pattern
plt.scatter(lc_w2_3['w_a'],lc_w2_3['PERIOD'], c=Ntons * (pt_vals(lc_w2_3) < 0) + 2 * (pt_vals(lc_w2_3) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^6 pattern
plt.scatter(lc_w2_1['w_a'],lc_w2_1['PERIOD'], c=Ntons * (pt_vals(lc_w2_1) < 0) + 2 * (pt_vals(lc_w2_1) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^7 pattern
plt.scatter(lc_w2_0['w_a'],lc_w2_0['PERIOD'], c=Ntons * (pt_vals(lc_w2_0) < 0) + 2 * (pt_vals(lc_w2_0) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^8 pattern
plt.scatter(lc_w1_9['w_a'],lc_w1_9['PERIOD'], c=Ntons * (pt_vals(lc_w1_9) < 0) + 2 * (pt_vals(lc_w1_9) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^9 pattern
plt.scatter(lc_w1_8['w_a'],lc_w1_8['PERIOD'], c=Ntons * (pt_vals(lc_w1_8) < 0) + 2 * (pt_vals(lc_w1_8) > 0), cmap='Purples', s=12,norm=boundary)

#Continue from external limit cycle: 1^15 pattern
plt.scatter(lc_w1_5['w_a'],lc_w1_5['PERIOD'], c=Ntons * (pt_vals(lc_w1_5) < 0) + 2 * (pt_vals(lc_w1_5) > 0), cmap='Purples', s=12,norm=boundary)


ax.text(0.95, 0.15, r'$\tau_D = 0$',transform=ax.transAxes,ha='right',va='bottom',fontsize=60,zorder=100,bbox=dict(facecolor='white',edgecolor='none',alpha=1.0,boxstyle='round,pad=0.1'))
plt.xlim([0,6])
plt.ylim([0,25])

plt.xlim([0,6])
plt.ylim([0,8000])

plt.savefig('PeriodIsolas.png', dpi=600,bbox_inches='tight')
