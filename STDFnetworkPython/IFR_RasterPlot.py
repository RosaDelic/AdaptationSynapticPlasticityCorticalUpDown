# -----------------------------------------------------------     0. Some imports.    -------------------------------------------------------

import random
import time as ti
import numpy as np
import scipy as sc
from scipy import signal
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import colormaps
import matplotlib.colors as mcolors
colordict = mcolors.CSS4_COLORS
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import matplotlib as mpl
#import pathos
#from pathos.pools import ProcessPool
from Tools import IFRnetwork,plot_IFRnetwork
from scipy.signal import find_peaks

# Run only if LaTeX installed in system
#import os
#os.environ["PATH"] += os.pathsep + "/Library/TeX/texbin"
#from matplotlib import rcParams

# Enable LaTeX for text rendering
#rcParams['text.usetex'] = True

# Set font family to serif and use Computer Modern
#rcParams['font.family'] = 'serif'
#rcParams['font.serif'] = ['Computer Modern']

# -----------------------------------------------------------     1. Run simulation.    -------------------------------------------------------

from NetworkSTDallPhD2 import NetworkSTDall2


Dnumber = 1
Fnumber = 1
P0_STF = 1
t0 = 0
tf = 150000
h=0.05
store_step = 1
STP_rule = "TM"
Ivalue=0

#file_name = "fD"+str(Dnumber)+"_fF"+str(Fnumber)+".npz". time: #200000
if STP_rule == "TM":
    [ti, voltage, adaptation_current,calcium_current, firing_matrix, total_IFR, smoothed_rE, smoothed_rI, Iext_array, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist] = NetworkSTDall2(Dnumber,Fnumber,P0_STF,t0,tf,h, store_step,STP_rule,Ivalue)
elif STP_rule == "TM_save":
    [ti, voltage, wi, adaptation_current, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist] = TM_rk45SaveAll(NetworkField2, t0, tf, x0, N, h, neq, nNeurons, nexc, ninh, nvar, P, ExcInh, fD_AMPA, fD_NMDA, fD_GABA, fF_AMPA, fF_NMDA, fF_GABA, P0_STF, randomvL, randomgL, randomgsd, store_step)
    
    
# -----------------------------------------------------------     1. Study dynamics.    -------------------------------------------------------
 
 # Compute mean potassium and calcium adaptation currents
 mean_adaptation = np.mean(adaptation_current,axis=0)
std_adaptation = np.std(adaptation_current,axis=0)
mean_calcium = np.mean(calcium_current,axis=0)
std_calcium = np.std(calcium_current,axis=0)

red_IFR = colordict["lightcoral"]
blue_IFR = colordict["cornflowerblue"]
from matplotlib.lines import Line2D

# ============================================================
# FIGURE: IFR + RASTER PLOT
# ============================================================

fig = plt.figure(figsize=(50, 24))

fig.text(
    -0.15, 1.2,
    r'$g_{KNa} = 1.00$',
    ha='left',
    va='top',
    fontsize=200,
    color='white'
)

fig.text(
    0, 0.99,
    r'$\mathbf{B2}$',
    ha='left',
    va='top',
    fontsize=180
)
# More similar heights
gs = fig.add_gridspec(
    2, 1,
    height_ratios=[1, 1.4],
    hspace=0.18   # more separation between panels
)

# Common x ticks
xticks = [0, 25, 50, 75, 100]

# ============================================================
# Top Panel : IFR
# ============================================================

ax_top = fig.add_subplot(gs[0])

ax_top.plot(ti_plot/1000,smoothed_rE_plot,color=red_IFR,linewidth=6)
ax_top.plot(ti_plot/1000,smoothed_rI_plot,color=blue_IFR,linewidth=6)

# Limits
ax_top.set_xlim(0, 100)
#ax_top.set_ylim(0, 20)
ax_top.set_ylim(0, 40)

# Labels
ax_top.set_ylabel("IFR", fontsize=180, labelpad=20)

# Ticks
ax_top.set_xticks(xticks)
#ax_top.set_yticks([0, 10, 20]) #ax_top.set_yticks([0, 20, 40])
ax_top.set_yticks([0, 20, 40])

# SHOW ticks
ax_top.tick_params(axis='both',labelsize=180,pad=20)

# Hide only x tick labels (not the ticks themselves)
ax_top.tick_params(axis='x', labelbottom=False)

# COMENT THIS PART
ax_top.tick_params(axis='y', labelsize=180, pad=60)
#ax_top.tick_params(axis='y', colors=colordict["white"]) 
ax_top.set_ylabel("IFR", fontsize=180, labelpad=20,color=colordict["white"])

# ---- Missing text label ----
ax_top.text(
    0.75, 1.4,
    r'$\tau_F = 315 $', <--- Set synaptic plasticity timescale
    transform=ax_top.transAxes,
    fontsize=180,
    verticalalignment='top',
    horizontalalignment='left',
    bbox=dict(
        facecolor='white',
        edgecolor='none',
        pad=8
    )
)

#legend_elements = [
#    Line2D([0], [0], color=red_IFR, lw=12, label='Excitatory')#,
#    #Line2D([0], [0], color=blue_IFR, lw=12, label='Inhibitory')
#]

#ax_top.legend(handles=legend_elements,loc='upper right',bbox_to_anchor=(0.3, 1.5),ncol=2,fontsize=100, frameon=True,facecolor='white',edgecolor='black',handlelength=2.5,borderpad=0.3,columnspacing=1.0,handletextpad=0.5)
# ============================================================
# Bottom Panel : Raster
# ============================================================

# sharex guarantees perfect x alignment
ax_bottom = fig.add_subplot(gs[1], sharex=ax_top)

# Raster plot
ax_bottom.eventplot(
    spike_times,
    colors=colordict["gray"],
    lineoffsets=np.arange(n_neurons),
    linelengths=0.8,
    linewidths=0.3,
    rasterized=True  
)

# Limits
ax_bottom.set_xlim(0, 100)
ax_bottom.set_ylim(-1, n_neurons)

# Labels
ax_bottom.set_xlabel("Time (s)", fontsize=180)
ax_bottom.set_ylabel(r"Neuron \#", fontsize=180,labelpad=20)

# Left ticks
ax_bottom.set_xticks(xticks)
ax_bottom.set_yticks([0, 100, 200, 300])


# SHOW ticks
ax_bottom.tick_params(
    axis='both',
    labelsize=180,
    pad=60
)

# COMENT THIS PART
ax_bottom.tick_params(axis='y', labelsize=180, pad=60)
#ax_bottom.tick_params(axis='y', colors=colordict["white"]) 
ax_bottom.set_ylabel(r"Neuron \#", fontsize=180, labelpad=20, color=colordict["white"])

# ============================================================
# Right axis : Adaptation IkNa
# ============================================================

ax2 = ax_bottom.twinx()

ax2.plot(
    ti_plot/1000,
    mean_adaptation_plot,
    color=colordict["seagreen"], #seagreen
    linewidth=6
)

ax2.set_ylim(0, 0.8)
#ax2.set_ylim(0, 0.3) #ax2.set_ylim(0, 0.7)

ax2.set_ylabel(
    r"$\bar{I}_{KNa}$",
    fontsize=180,
    color=colordict["seagreen"], #seagreen -- white
    labelpad=40
)

# Right ticks
#ax2.set_yticks([0, 0.15, 0.3]) #ax2.set_yticks([0, 0.4, 0.8])
#ax2.set_yticks([0, 0.35, 0.7])
ax2.set_yticks([0, 0.5, 1])

ax2.tick_params(
    axis='y',
    labelsize=180,
    colors=colordict["seagreen"], #seagreen -- white
    pad=50
)
ax2.set_ylim(0, 1)
# ============================================================
# Right axis : Adaptation IkCa
# ============================================================

ax3 = ax_bottom.twinx()

ax3.plot(
    ti_plot/1000,
    mean_calcium_plot,
    color=colordict["navy"], #navy
    linewidth=6
)

ax3.set_ylim(0, 0.1) #ax3.set_ylim(0, 0.2)
ax3.set_ylim(0, 0.2)

ax3.set_ylabel(
    r"$\bar{I}_{KCa}$",
    fontsize=180,
    color=colordict["navy"], #navy -- white
    labelpad=40
)

# Right ticks
ax3.set_yticks([0, 0.05,0.1]) #ax3.set_yticks([0, 0.1, 0.2])
ax3.set_yticks([0, 0.1, 0.2])

ax3.tick_params(
    axis='y',
    labelsize=180,
    colors=colordict["navy"], #navy -- white
    pad=600
)

# ============================================================
# IMPORTANT:
# avoid tight_layout() with twinx()
# ============================================================

fig.subplots_adjust(
    left=0.12,
    right=0.88,
    top=0.82,   # much more room above plots
    bottom=0.08
)

# ============================================================
# Auto-scaling corrected 
# ============================================================
scalE = 0.1  
fig.set_size_inches(fig.get_size_inches() * scale)

# 1. Scale texts and fonts
for txt in fig.findobj(match=plt.Text):
    txt.set_fontsize(txt.get_fontsize() * scale)

# 2. Scale lines thickness
for line in fig.findobj(match=plt.Line2D):
    line.set_linewidth(line.get_linewidth() * scale)

# 3. Scale ticks, pads and labelpad
for ax in fig.axes:
    ax.tick_params(axis='both', which='both', labelsize=180 * scale)
    ax.xaxis.labelpad = ax.xaxis.labelpad * scale
    ax.yaxis.labelpad = ax.yaxis.labelpad * scale

legend_elements = [
    Line2D([0], [0], color=red_IFR, lw=1.2, label='Excitatory')#,
    #Line2D([0], [0], color=blue_IFR, lw=1.2, label='Inhibitory')
]

#ax_top.legend(handles=legend_elements,loc='upper right',bbox_to_anchor=(0.63, 1.5),ncol=2,fontsize=10, frameon=True,facecolor='white',edgecolor='black',handlelength=2.5,borderpad=0.3,columnspacing=1.0,handletextpad=0.5)
#ax_top.legend(handles=legend_elements,loc='upper right',bbox_to_anchor=(0.95, 1.06),ncol=2,fontsize=10, frameon=True,facecolor='white',edgecolor='black',handlelength=2.5,borderpad=0.3,columnspacing=1.0,handletextpad=0.5)


# Adjust to axis
ax_top.tick_params(axis='both', pad=20 * scale)
ax_top.tick_params(axis='y', pad=60 * scale)
ax_bottom.tick_params(axis='both', pad=60 * scale)

# Right axis 1 (IkNa)
ax2.tick_params(axis='y', pad=50 * scale,color="black", labelcolor=colordict["white"])
ax2.set_ylabel(r"$\bar{I}_{KNa}$", fontsize=180 * scale, color=colordict["white"], labelpad=40 * scale)

# Right axis 2 (IkCa): 
ax3.spines["right"].set_position(("axes", 1.2))  
ax3.spines["right"].set_visible(False)  
ax3.tick_params(axis='y', pad=50 * scale,length=0)
ax3.set_ylabel(r"$\bar{I}_{KCa}$", fontsize=180 * scale, color=colordict["white"], labelpad=40 * scale)


plt.savefig("CombinedIFRWhite.pdf",dpi=1500,bbox_inches="tight")
plt.savefig("CombinedIFRWhite.png",dpi=1500,bbox_inches="tight")
plt.savefig("CombinedIFRWhite.jpeg",dpi=1500,bbox_inches="tight")
plt.savefig("CombinedIFRWhite.eps",dpi=1500,bbox_inches="tight")

plt.show()



# ============================================================
# FIGURE: Excitatory IFR + External current injected
# ============================================================

fig = plt.figure(figsize=(50, 24))

gs = fig.add_gridspec(
    2, 1,
    height_ratios=[1, 1],
    hspace=0.18
)

# Common x ticks
xticks = [10, 35, 60, 85, 110]

# ============================================================
# Top Panel : IFR
# ============================================================

ax_top = fig.add_subplot(gs[0])

ax_top.plot(
    ti/1000,
    smoothed_rE,
    color=red_IFR,
    linewidth=6
)

# Limits
ax_top.set_xlim(10, 110)
ax_top.set_ylim(0, 40)

# Labels
ax_top.set_ylabel(
    "IFR",
    fontsize=180,
    labelpad=20#,
    #color=colordict["white"]
)

# Ticks
ax_top.set_xticks(xticks)
ax_top.set_yticks([0, 20, 40])

# Tick formatting
ax_top.tick_params(
    axis='both',
    labelsize=180,
    pad=60
)

# Hide x tick labels on top panel
ax_top.tick_params(axis='x', labelbottom=False)

# ============================================================
# Bottom panel : External input
# ============================================================

ax_bottom = fig.add_subplot(gs[1], sharex=ax_top)

ax_bottom.plot(
    ti/1000,
    Iext_array,
    color='black',
    linewidth=6
)

# Limits
ax_bottom.set_xlim(10, 110)
ax_bottom.set_ylim(-0.055, 0.155)
ax_bottom.set_xticklabels(['0', '25', '50', '75', '100'])

# Labels
ax_bottom.set_xlabel(
    "Time (s)",
    fontsize=180,
    labelpad=30
)

ax_bottom.set_ylabel(
    r"$I_{\mathrm{ext}}$",
    fontsize=180,
    labelpad=20#,
    #color=colordict["white"]
)

# Ticks
ax_bottom.set_xticks(xticks)
#ax_bottom.set_yticks([0, 0.1])
#ax_bottom.set_yticks([-1, -0.5, 0])

ax_bottom.tick_params(
    axis='both',
    labelsize=180,
    pad=60
)

# ============================================================
# Figure formatting
# ============================================================

fig.subplots_adjust(
    left=0.12,
    right=0.88,
    top=0.82,
    bottom=0.08
)

# ============================================================
# Auto-scaling
# ============================================================

scale = 0.1

# Resize figure
fig.set_size_inches(fig.get_size_inches() * scale)

# 1. Scale all text
for txt in fig.findobj(match=plt.Text):
    txt.set_fontsize(txt.get_fontsize() * scale)

# 2. Scale line widths
for line in fig.findobj(match=plt.Line2D):
    line.set_linewidth(line.get_linewidth() * scale)

# 3. Scale tick sizes and label padding
for ax in fig.axes:
    ax.tick_params(
        axis='both',
        which='both',
        labelsize=180 * scale
    )

    ax.xaxis.labelpad *= scale
    ax.yaxis.labelpad *= scale

ax_top.tick_params(
    axis='both',
    pad=20 * scale
)

ax_top.tick_params(
    axis='y',
    pad=60 * scale
)

ax_bottom.tick_params(
    axis='both',
    pad=60 * scale
)

# ============================================================
# AXIS LABELS
# ============================================================

ax_top.set_ylabel(
    "IFR",
    fontsize=180 * scale,
    labelpad=20 * scale
)

ax_bottom.set_ylabel(
    r"$I_{\mathrm{ext}}$",
    fontsize=180 * scale,
    labelpad=20 * scale
)

ax_bottom.set_xlabel(
    "Time (s)",
    fontsize=180 * scale,
    labelpad=30 * scale
)

# ============================================================
# SAVE FIGURE
# ============================================================

plt.savefig("IFR_NaBlocked.pdf",dpi=1500,bbox_inches="tight")
plt.savefig("IFR_NaBlocked.png",dpi=1500,bbox_inches="tight")
plt.show()