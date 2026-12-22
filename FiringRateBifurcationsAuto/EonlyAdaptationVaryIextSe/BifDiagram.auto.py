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

se_array = np.array([0.827,0.828, 0.829, 0.830,0.831,0.832,0.833,0.834,0.835,0.836,0.837, 0.838,0.839,0.84,0.841,0.842, 0.843,0.844,0.845,0.846,0.847,0.848,0.849, 0.85,0.851, 0.852, 0.853,0.854, 0.855, 0.856, 0.857, 0.859, 0.86])
flc_array1 = np.array([9.40695,9.42711, 9.4470, 9.46677, 9.48625,9.50549,9.52449,9.54325, 9.56175,9.57999, 9.59797,9.61568, 9.63312,9.65028,9.66716,9.68376,9.70007,9.71608,9.73179,9.74720,9.76231,9.77710,9.79158, 9.80573, 9.81957,9.83308,9.84625, 9.85909, 9.87160, 9.88376,9.89557,9.91814, 9.92889])

flc_array2 = np.array([np.nan,np.nan, np.nan, np.nan, np.nan,np.nan,np.nan,np.nan, np.nan,np.nan, np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan, np.nan, np.nan,np.nan,9.79791, 9.82668, 9.85078,9.87106,9.88830,9.91629, 9.92811])
#  ===========================   1D Bifurcation Diagram   ======================

# Initializing and exploring one-parameter line bifurcations from a fixed point:
# 1. Use Euler integrator up to steady state to initialize the diagram
se = 1
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'Iext_e':-500, 'se' : se})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DSMIN=0.00001,DSMAX=0.1)
fp2=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DS="-",DSMIN=0.00001,DSMAX=0.1)
fp = merge(fp1+fp2)

#3. If label HB is found, ontinue the limit cycle solutions (ISW=1,IPS=2) emerging from the first Hopf.
hb=fp('HB1')
lc1=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=1000000,ISW=1,DSMAX=0.01)
lc2=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=200000,ISW=1,DS="-",DSMAX=0.1)

#  ===========================   2D Bifurcation Diagram   ======================
# ----- se = 1 -----
se = 1
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'Iext_e':-500, 'se' : se})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DSMIN=0.00001,DSMAX=0.1)
fp2=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DS="-",DSMIN=0.00001,DSMAX=0.1)
fp = merge(fp1+fp2)
# 4. Continue Hopf region in 2D (two branches needed) --> Several GH and BT appear
hb=fp('HB1')
lc1a_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DSMAX=0.1)
lc1b_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
lc1_2d=merge(lc1a_2d+lc1b_2d)

# 5. Continue the Saddle-Node solutions (ISW=2,IPS=1) emerging from the LP --> Lables CP and BT appear
sn = fp('LP1')
sn1_bif=run(sn,IPS=1,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sn2_bif=run(sn,IPS=1,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sn_bif=merge(sn1_bif+sn2_bif)

# 6. Continue the limit cycle solutions (ISW=1,IPS=2) emerging from the first Hopf stop when period is huge to find homoclinics
hb=fp('HB1')
lc2=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=500000,ISW=1,DS="-")#,UZSTOP={'PERIOD' : 1500}
hom1 = run(lc2('EP'),ISW=1,ICP=[1,2,11],ISP=0)
hom2 = run(lc2('EP'),ISW=1,ICP=[1,2,11],ISP=0,DS="-")
hom = merge(hom1+hom2)

sd_lc_up_point= lc1('LP1')
sd_lc_up_run=run(sd_lc_up_point,IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=50000,ISW=2, UZSTOP={}, DS=0.05)
sd_lc_up_bif_a=run(sd_lc_up_run('MX'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc_bif_b=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sd_lc_bif = merge(sd_lc_bif_a+sd_lc_bif_b)

# ----- se = 0.83 -----
se = 0.84
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'Iext_e':-500, 'se' : se})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DSMIN=0.00001,DSMAX=0.1)
fp2=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DS="-",DSMIN=0.00001,DSMAX=0.1)
fp = merge(fp1+fp2)

# 4. Continue Hopf region in 2D (two branches needed) --> Several GH and BT appear
hb=fp('HB1')
lc2_1d=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=100000,ISW=1, UZSTOP = {'PERIOD' : 4000},DSMAX=0.1)


hom1 = run(lc2_1d('UZ'),ISW=1,ICP=[1,2,11],ISP=0)
hom2 = run(lc2_1d('UZ'),ISW=1,ICP=[1,2,11],ISP=0,DS="-")
hom_084 = merge(hom1+hom2)

sd_lc=run(lp1,IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc_bif_a=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DSMAX=0.1)
sd_lc_bif_b=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sd_lc_bif = merge(sd_lc_bif_a+sd_lc_bif_b)

# ----- se = 0.818 -----
se = 0.818
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'Iext_e':-500, 'se' : se})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DSMIN=0.00001,DSMAX=0.1)
fp2=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DS="-",DSMIN=0.00001,DSMAX=0.1)
fp = merge(fp1+fp2)

# 4. Continue Hopf region in 2D (two branches needed) --> Several GH and BT appear
hb=fp('HB1')
lc2_1d=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=100000,ISW=1,DSMAX=0.1) # UZSTOP = {'PERIOD' : 3200}


hom1 = run(lc2_1d('UZ'),ISW=1,ICP=[1,2,11],ISP=0)
hom2 = run(lc2_1d('UZ'),ISW=1,ICP=[1,2,11],ISP=0,DS="-")
hom_084 = merge(hom1+hom2)

lp1=lc2_1d('LP1')
sd_lc=run(lp1,IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=100000,ISW=2)
sd_lc_bif_a=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc_bif_b=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=40000,ISW=2, UZSTOP={},DS="-")
sd_lc_bif = merge(sd_lc_bif_a+sd_lc_bif_b)

# ----- se = 0.8 -----
se = 0.8
init=run('WCmodel',IPS=-2,NMX=100000,PAR={'Iext_e':-500, 'se' : se})
#2. Continue along eqPoint in 1D (Iext_e) and uncover the bifurcations (2 saddle-node
ic=init(201)
fp1=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DSMIN=0.00001,DSMAX=0.1)
fp2=run(ic,IPS=1,NMX=10000,ISW=1,ICP=[1,2],UZSTOP={},DS="-",DSMIN=0.00001,DSMAX=0.1)
fp = merge(fp1+fp2)

# saddle node eq. point
sn = fp('LP1')
sn1_bif=run(sn,IPS=1,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sn2_bif=run(sn,IPS=1,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sn_bif=merge(sn1_bif+sn2_bif)

# 4. Continue Hopf region in 2D (two branches needed) --> Several GH and BT appear
hb=fp('HB1')
lc2_1d=run(hb,IPS=2,ISP=2,ICP=[1,11,2,3,4],NMX=20000,ISW=1, UZSTOP={},DSMAX=1)

lc2a_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
lc2b_2d=run(hb,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
lc2_2d=merge(lc2a_2d+lc2b_2d)

lp1=lc2_1d('LP1')
sd_lc=run(lp1,IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc_bif_a=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={})
sd_lc_bif_b=run(sd_lc('EP1'),IPS=2,ISP=2,ICP=[1,2,11,3,4],NMX=20000,ISW=2, UZSTOP={},DS="-")
sd_lc_bif = merge(sd_lc_bif_a+sd_lc_bif_b)


# ===================   Figure: 1D Bifurcation Diagram   ===================
fig1=plt.figure(figsize=(15,7))
ax=plt.axes()
plt.xlabel(r'$I_{ext}^E$',fontsize=60,fontname='Times New Roman')
plt.ylabel(r'$r_E$',fontsize=60,fontname='Times New Roman')
# General case
plt.scatter(fp['Iext_e'],fp['r_e'], c=Ntons * (pt_vals(fp) < 0) + 2 * (pt_vals(fp) > 0), cmap='PuRd', s=12,norm=boundary)

# Draw the original limit cycle
plt.scatter(lc1['Iext_e'],lc1['y_max'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc1['Iext_e'],lc1['y_min'], c=Ntons * (pt_vals(lc1) < 0) + 2 * (pt_vals(lc1) > 0), cmap='Purples', s=12,norm=boundary)

plt.scatter(lc2['Iext_e'],lc2['y_max'], c=Ntons * (pt_vals(lc2) < 0) + 2 * (pt_vals(lc2) > 0), cmap='Purples', s=12,norm=boundary)
plt.scatter(lc2['Iext_e'],lc2['y_min'], c=Ntons * (pt_vals(lc2) < 0) + 2 * (pt_vals(lc2) > 0), cmap='Purples', s=12,norm=boundary)

ax.text(0.3, 0.8, r'$s_E = 0.9$',transform=ax.transAxes,ha='right',va='bottom',fontsize=60,zorder=100,bbox=dict(facecolor='white',edgecolor='none',alpha=1.0,boxstyle='round,pad=0.1'))
plt.xlim([-25,15])
plt.xticks([-20,-10,0,10,20],fontsize=60)
plt.ylim([0,30])
plt.yticks([0,10,20,30],fontsize=60)

fig1.savefig('1DBifDiagram_Se0.9.pdf',format='pdf',bbox_inches='tight')
#plt.savefig('ImagesCanardsParams3/SixthIextE'+str(Iext_e)+'.png', dpi=600,bbox_inches='tight')


# ===================   Figure: 2D Bifurcation Diagram   ===================
fig=plt.figure(figsize=(15,7))
ax=plt.axes()
plt.xlabel('$I_{ext}^E$',fontsize=20,fontname='Times New Roman')
plt.ylabel('$s_E$',fontsize=20,fontname='Times New Roman')
plt.xticks(fontsize=20)
plt.yticks(fontsize=20)

#Hopf --> Purple
plt.plot(lc1a_2d['Iext_e'],lc1a_2d['se'], linewidth=2, color=dict_color["indigo"])
plt.plot(lc1b_2d['Iext_e'],lc1b_2d['se'], linewidth=2, color=dict_color["indigo"])
#----------------------------  Plot Saddle-Node/SNIC (Blue)  ----------------------------
#SN/SNIC --> Blue
plt.plot(sn_bif['Iext_e'],sn_bif['se'], linewidth=2, color=dict_color["dodgerblue"])

#----------------------------  Plot Fold of Limit Cycles Upper part (Green)  ----------------------------
#SN-LC Down--> Green
plt.plot(sd_lc_bif_a['Iext_e'],sd_lc_bif_a['se'], linewidth=2, color=dict_color["seagreen"])
plt.plot(sd_lc_bif_b['Iext_e'],sd_lc_bif_b['se'], linewidth=2, color=dict_color["seagreen"])
#----------------------------  Plot Fold of Limit Cycles Bottom part (Green)  ----------------------------
plt.plot(flc_array1,se_array, linewidth=2, color=dict_color["seagreen"])
plt.plot(flc_array2,se_array, linewidth=2, color=dict_color["seagreen"])
#-------------------------------------  Plot Homoclinic region (eps=0.818)  ---------------------------------------
#Homoclinic --> Brown
plt.plot(hom['Iext_e'],hom['se'], linewidth=2, color=dict_color["firebrick"])

#Homoclinic --> Brown
#plt.plot(hom_084['Iext_e'],hom_084['se'], linewidth=2, color=dict_color["firebrick"])
plt.xlim([-35,15])
plt.xticks([-30,-20,-10,0,10])
plt.ylim([0.6,1])
plt.yticks([0.6,0.7,0.8,0.9,1])

from matplotlib.lines import Line2D

# ==============================================================
#                         LEGEND
# ==============================================================

legend_handles = [
    Line2D([0], [0],
           color=dict_color["indigo"],
           linewidth=3,
           linestyle='-',
           label='Supercritical Hopf'),

    Line2D([0], [0],
           color=dict_color["indigo"],
           linewidth=3,
           linestyle='--',
           label='Subcritical Hopf'),

    Line2D([0], [0],
           color=dict_color["seagreen"],
           linewidth=3,
           linestyle='-',
           label='Fold of Limit Cycles'),

    Line2D([0], [0],
           color=dict_color["dodgerblue"],
           linewidth=3,
           linestyle='-',
           label='Saddle-Node'),

    Line2D([0], [0],
           color=dict_color["firebrick"],
           linewidth=3,
           linestyle='-',
           label='SNIC')
]

#ax.legend(
#    handles=legend_handles,
#    loc='lower left',
#    fontsize=30,
#    frameon=False,
#    ncol=1
#)

ax.legend(
    handles=legend_handles,
    loc='lower right',
    bbox_to_anchor=(1, 0),
    fontsize=20,
    frameon=False,
    ncol=2
)


# Optional for plotting: with depression but no calcium adaptation
#plt.plot(Iext_5, R_5,linewidth=2, color=dict_color["red"])
#plt.plot(Iext_25, R_25,linewidth=2, color=dict_color["green"])
#plt.plot(Iext_30, R_30,linewidth=2, color=dict_color["orange"])

traj_colors = [
    "#54263D",  # deep wine
    "#7A465F",  # muted berry
    "#A36F84",  # dusty mauve
    "#C7A6B3",  # pale mauve
]
# Optional for plotting: with calcium adaptation but no depression
#plt.plot(-AdaptationCa, se_1, color='black', linewidth=2)

# Optional for plotting: with calcium adaptation and depression
plt.plot(-AdaptationCa_5_20, xe_5_20, color=traj_colors[0], linewidth=2)
plt.plot(-AdaptationCa_25_12, xe_25_12, color=traj_colors[1], linewidth=2)
plt.plot(-AdaptationCa_125_25, xe_125_25, color=traj_colors[2], linewidth=2)
#plt.plot(-AdaptationCa_12_500, ue_12_500, color=traj_colors[3], linewidth=2)

# --- Trajectory labels ---
ax.text(0.03, 0.90, r'$(w_{\mathrm{Na}},\tau_D)=(1.25,\,2.5)$',
        transform=ax.transAxes,
        color=traj_colors[2],
        fontsize=25,
        va='top')

ax.text(0.03, 0.80, r'$(w_{\mathrm{Na}},\tau_D)=(2.5,\,12)$',
        transform=ax.transAxes,
        color=traj_colors[1],
        fontsize=25,
        va='top')

ax.text(0.03, 0.70, r'$(w_{\mathrm{Na}},\tau_D)=(5,\,20)$',
        transform=ax.transAxes,
        color=traj_colors[0],
        fontsize=25,
        va='top')

#ax.text(0.03, 0.80, r'$(w_{\mathrm{Na}},\tau_F)=(1.2,\,10)$',
#        transform=ax.transAxes,
#        color=traj_colors[3],
#        fontsize=11,
#        va='top')

plt.savefig('BifurcationDiagram_2DJoined.pdf',format='pdf',bbox_inches='tight')


from matplotlib.patches import Rectangle
import matplotlib.colors as mcolors

darkorange_face = mcolors.to_rgba(dict_color["darkorange"], alpha=0.3)
indigo_face = mcolors.to_rgba(dict_color["indigo"], alpha=0.3)

# --- Legend position in figure coordinates ---
lx, ly = 0.45, 0.92   # bottom-left of legend area

# --- sizing ---
box_w = 0.05
box_h = 0.05
fs = 30

# --- COLUMN 1: Fixed-point ---
fig.patches.append(
    Rectangle((lx, ly),
              box_w, box_h,
              transform=fig.transFigure,
              facecolor=darkorange_face,
              edgecolor=dict_color["darkorange"],
              linewidth=2,
              zorder=10)
)

fig.text(lx + 0.07, ly,
         "Fixed-point",
         fontsize=fs,
         va='bottom',
         zorder=10)

# --- COLUMN 2: Oscillatory ---
fig.patches.append(
    Rectangle((lx + 0.25, ly),
              box_w, box_h,
              transform=fig.transFigure,
              facecolor=indigo_face,
              edgecolor=dict_color["indigo"],
              linewidth=2,
              zorder=10)
)

fig.text(lx + 0.25+0.07, ly,
         "Oscillations",
         fontsize=fs,
         va='bottom',
         zorder=10)
         


plt.xlim([-25,15])
plt.ylim([0.6,1.02])

plt.savefig('Definitive2D_wNaTauD_All.png', dpi=600,bbox_inches='tight')
