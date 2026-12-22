#Initial conditions to continue periodic orbit
# For wNa = 2:
    # For U0 = 0.2,0.4,0.6, 0.8  --> Use tau_F = 10
    # For U0 = 0.4  --> Use tau_F = 40
    # For U0 = 0.2  --> Use tau_F = 80
# For wNa = 1.53:
    # For U0 = 0.8,0.6  --> Use tau_F = 40
    # For U0 = 0.4
# For wNa = 1.4:
    # For U_0 = 0.8  --> Use tau_F = 1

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
U_0 = 0.4
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'tau_F':0.1, 'U_0' : U_0})

# 2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,ISP=2,NMX=100000,ISW=1,ICP=[1,2],DSMAX=0.1)
fp2=run(ic,IPS=1,ISP=2,NMX=100000,ISW=1,ICP=[1,2],DS="-",DSMAX=0.1)
fp = merge(fp1+fp2)

# 3. Continue the limit cycle solutions (ISW=1,IPS=2) emerging from the first Hopf.
hb=fp('HB1')
lc1=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=20000,ISW=1, UZSTOP={})
lc2=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=20000,ISW=1, UZSTOP={},DS="-")

lc1=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=20000,ISW=1, UZSTOP={'PERIOD' : 5e4},DSMAX=1)
lc2=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=20000,ISW=1, UZSTOP={'PERIOD' : 5e4},DS="-",DSMAX=1)
hom1 = run(lc2('UZ'),ISW=1,ICP=[1,2,11],ISP=0)
hom2 = run(lc2('UZ'),ISW=1,ICP=[1,2,11],ISP=0,DS="-")
hom = merge(hom1+hom2)

# -------------------    4. Try to continue from periodic orbit  ----------------
lc1=run('WCmodel', c='wc.1',DSMIN=0.5,DSMAX=5 ) #DSMAX=5
lc2=run('WCmodel', c='wc.1',DSMIN=0.5,DSMAX=5,DS="-",UZSTOP={'PERIOD' : 3e4})


# 3. Continue the limit cycle solutions (ISW=1,IPS=2), stop when period is huge to find homoclinics
lc2=run('WCmodel', c='wc.1',DS="-",UZSTOP = {'PERIOD' : 1.6e5})
hom1 = run(lc1('EP'),ISW=1,ICP=[1,2,11],ISP=0)
hom2 = run(lc1('EP'),ISW=1,ICP=[1,2,11],ISP=0,DS="-")
hom = merge(hom1+hom2)

# 4. If label LP is found, ontinue the saddle-node emerging from the first LP in 2D
sn=fp1('LP1')
sn1_bif=run(sn,IPS=1,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sn2_bif=run(sn,IPS=1,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sn_bif=merge(sn1_bif+sn2_bif)

# 4. Continue Hopf region in 2D (two branches needed)
lc1a_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
lc1b_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
lc1_2d=merge(lc1a_2d+lc1b_2d)

# ===================   Figure: 1D Bifurcation Diagram   ===================
fig1=plt.figure(figsize=(15,7))
ax=plt.axes()
plt.xlabel(r'$\tau_F$',fontsize=60,fontname='Times New Roman')
plt.ylabel('$r_E$',fontsize=60,fontname='Times New Roman')
plt.xticks([0,20,40,60,80])
plt.yticks([0,15,30])
plt.xlim([0,80])
plt.ylim([0,30])
plt.xticks(fontsize=60)
plt.yticks(fontsize=60)
# General case
plt.scatter(fp1['tau_F'],fp1['r_e'], c=Ntons * (pt_vals(fp1) < 0) + 2 * (pt_vals(fp1) > 0), cmap='PuRd', s=12,norm=boundary)
plt.scatter(fp2['tau_F'],fp2['r_e'], c=Ntons * (pt_vals(fp2) < 0) + 2 * (pt_vals(fp2) > 0), cmap='PuRd', s=12,norm=boundary)

plt.scatter(lc1['tau_F'],lc1['y_max'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc1['tau_F'],lc1['y_min'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)

plt.scatter(lc2['tau_F'],lc2['y_max'], c=Ntons * (pt_vals(lc2) < 0) + 2 * (pt_vals(lc2) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc2['tau_F'],lc2['y_min'], c=Ntons * (pt_vals(lc2) < 0) + 2 * (pt_vals(lc2) > 0), cmap='Purples', s=12,norm=boundary)

# Vertical dashed lines
snic_point = fp1('LP1')['tau_F']
sn_point = fp1('LP2')['tau_F']
hb_point = fp1('HB1')['tau_F']

ax.axvline(x=snic_point, color='black', linestyle='--', linewidth=2)
ax.axvline(x=sn_point, color='black', linestyle='--', linewidth=2)
ax.axvline(x=hb_point, color='black', linestyle='--', linewidth=2)

# Labels outside the plot, on the right
ax.text(snic_point, 1.01, 'SNIC',
        transform=ax.get_xaxis_transform(),
        ha='center', va='bottom',
        fontsize=60, clip_on=False)

ax.text(sn_point, 1.01, 'SN',
        transform=ax.get_xaxis_transform(),
        ha='center', va='bottom',
        fontsize=60, clip_on=False)
        
ax.text(hb_point, 1.01, 'HB',
        transform=ax.get_xaxis_transform(),
        ha='center', va='bottom',
        fontsize=60, clip_on=False)

ax.text(0.95, 0.09, r'$U_0 = '+str(U_0)+'$',transform=ax.transAxes,ha='right',va='bottom',fontsize=60,zorder=100,bbox=dict(facecolor='white',edgecolor='none',alpha=1.0,boxstyle='round,pad=0.1'))


plt.savefig('FacilitationwNa_1.4_U0_'+str(U_0)+'Downsampled.pdf', dpi=600,bbox_inches='tight')


# ===================   Figure: 2D Bifurcation Diagram   ===================

fig=plt.figure(figsize=(15,7))
#Customize axis
ax=plt.axes()
#ax.grid()
plt.xlabel(r'$\tau_F$',fontsize=30,fontname='Times New Roman')
plt.ylabel(r'$U_0$',fontsize=30,fontname='Times New Roman')
plt.xticks([0,20,40,60,80,100],fontsize=30)
plt.yticks([0,0.2,0.4,0.6,0.8,1],fontsize=30)
plt.xlim([0,100])
plt.ylim([0,1])

x = np.array(hom['tau_F'])
y = np.array(hom['U_0'])

mask = x <= 200
x_fill = x[mask]
y_fill = y[mask]


#----------------------------  Plot SNIC   ----------------------------
#SN/SNIC --> Blue
plt.plot(sn_bif['tau_F'],sn_bif['U_0'], linewidth=2, color=dict_color["dodgerblue"])
#----------------------------  Plot Hopf   ----------------------------
#Hopf --> Purple
plt.plot(lc1a_2d['tau_F'],lc1a_2d['U_0'], linewidth=2, color=dict_color["indigo"])
plt.plot(lc1b_2d['tau_F'],lc1b_2d['U_0'], linewidth=2, color=dict_color["indigo"])
#----------------------------  Plot Hopf   ----------------------------
#Homoclinic --> Brown
plt.plot(hom['tau_F'],hom['U_0'], linewidth=2, color=dict_color["firebrick"])

from matplotlib.lines import Line2D

legend_handles = [

    Line2D([0], [0],
           color='purple',
           linewidth=3,
           linestyle='-',
           label='Supercritical Hopf'),
           
    Line2D([0], [0],
           color='dodgerblue',
           linewidth=3,
           linestyle='-',
           label='Saddle-Node'),

    Line2D([0], [0],
           color='firebrick',
           linewidth=3,
           linestyle='-',
           label='Homoclinic')
]

ax.legend(
    handles=legend_handles,
    loc='upper right',
    #bbox_to_anchor=(0.05, -0.02),
    fontsize=30,
    frameon=False,
    ncol=1
)


plt.savefig('DefinitiveImages/2D'+str(U_0)+'.pdf', dpi=600,bbox_inches='tight')
