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

[ti, voltage, adaptation_current,calcium_current, firing_matrix, total_IFR, smoothed_rE, smoothed_rI, Iext_array, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist] = NetworkSTDall2(Dnumber,Fnumber,P0_STF,t0,tf,h, store_step,STP_rule,Ivalue)
    
    
# -----------------------------------------------------------     1. Study dynamics.    -------------------------------------------------------
 
 # Compute mean potassium and calcium adaptation currents
 mean_adaptation = np.mean(adaptation_current,axis=0)
std_adaptation = np.std(adaptation_current,axis=0)
mean_calcium = np.mean(calcium_current,axis=0)
std_calcium = np.std(calcium_current,axis=0)

# Downsampling to reduce MB figure
ds = 3000
ti_plot = ti[::ds]
smoothed_rE_plot = smoothed_rE[::ds]
smoothed_rI_plot = smoothed_rI[::ds]
mean_adaptation_plot = mean_adaptation[::ds]
mean_calcium_plot = mean_calcium[::ds]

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
# Axis labels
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
# Save figure
# ============================================================

plt.savefig("IFR_NaBlocked.pdf",dpi=1500,bbox_inches="tight")
plt.savefig("IFR_NaBlocked.png",dpi=1500,bbox_inches="tight")
plt.show()


# ============================================================
# FIGURE: (IFR, xE) phase space + IFR + Depression
# ============================================================


from scipy.ndimage import gaussian_filter1d
import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# Prepare adaptation and firing-rate data
# ============================================================

# Select the part of the simulation you want to analyze
start_idx = 200001 
end_idx = len(ti)  

rE_cut = smoothed_rE[start_idx:end_idx]
rI_cut = smoothed_rI[start_idx:end_idx]
#adaptation_cut = mean_adaptation[start_idx:end_idx]
ti_cut = ti[start_idx:end_idx]
xNMDA_hist_cut = np.mean(xNMDA_hist,axis=0)[start_idx:end_idx]
uNMDA_hist_cut = np.mean(uNMDA_hist,axis=0)[start_idx:end_idx]

# Time step of the original simulation
dt = h 

# ============================================================
# 1. Smooth
# ============================================================

smooth_ms = 50

sigma = smooth_ms / dt

rE_smooth = gaussian_filter1d(rE_cut,sigma=sigma)
rI_smooth = gaussian_filter1d(rI_cut,sigma=sigma)
xNMDA_smooth = gaussian_filter1d(xNMDA_hist_cut,sigma=sigma)
uNMDA_smooth = gaussian_filter1d(uNMDA_hist_cut,sigma=sigma)

#adaptation_smooth = gaussian_filter1d(adaptation_cut,sigma=sigma)
# ============================================================
# 2. Downsample
# ============================================================

factor = 200 

rE_downsampled = rE_smooth[::factor]
rI_downsampled = rI_smooth[::factor]
xNMDA_downsampled = xNMDA_smooth[::factor]
uNMDA_downsampled = uNMDA_smooth[::factor]
#adaptation_downsampled = adaptation_smooth[::factor]

ti_downsampled = ti_cut[::factor]

dt_new = dt * factor



purple_STD = colordict["rebeccapurple"]
white_color = colordict["white"]

# ============================================================
# Convert data to NumPy arrays
# ============================================================

#meanE = np.asarray(meanE)
#meanxNMDA = np.asarray(meanxNMDA)

rE_downsampled = np.asarray(rE_downsampled)
xNMDA_downsampled = np.asarray(xNMDA_downsampled)
ti_downsampled = np.asarray(ti_downsampled)

# ============================================================
# Figure and gridspec
# ============================================================

fig = plt.figure(figsize=(11, 15.5))

escala = 5 / 14
fig.set_size_inches(fig.get_size_inches() * escala)

gs = fig.add_gridspec(
    2, 1,
    height_ratios=[3, 1],
    hspace=0.35
)

ax1 = fig.add_subplot(gs[0])
ax2 = fig.add_subplot(gs[1])


# ============================================================
# Upper panel
# I_ext^E vs Excitatory IFR / x_E
# ============================================================

#zero_mask = np.isclose(meanE, 0)
#nonzero_mask = ~zero_mask


# ------------------------------------------------------------
# Non-zero meanE curve
# ------------------------------------------------------------

ax1.plot(meanE[nonzero_mask],meanxNMDA[nonzero_mask],color=red_IFR,linewidth=3)


# ------------------------------------------------------------
# Non-zero data uncertainty
# ------------------------------------------------------------

# If you have a standard deviation for xNMDA, you can add it here.
# For now, this follows your scatter/trajectory version.


# ------------------------------------------------------------
# Zero-activity branch
# ------------------------------------------------------------

# x_E value for the zero-activity branch.
# Here it is set to the corresponding mean xNMDA value if available.
#
# If you want the zero branch to have a specific x_E value,
# replace this with that value.

#if np.any(zero_mask):
    #xNMDA_zero = np.mean(meanxNMDA[zero_mask])
#else:
   # xNMDA_zero = 1.0

#ax1.scatter(meanE[zero_mask],meanxNMDA[zero_mask],color=red_IFR,s=50)


# Additional zero-activity data
#ax1.scatter(meanEzeros,np.full(len(meanEzeros), xNMDA_zero),color=red_IFR,s=50)


# ------------------------------------------------------------
# Adaptation / NMDA trajectory
# ------------------------------------------------------------

ax1.plot(
    rE_downsampled,
    xNMDA_downsampled,
    color='black',
    linewidth=4
)


# ------------------------------------------------------------
# Upper panel formatting
# ------------------------------------------------------------

ax1.set_xlabel(
    "Excitatory IFR",
    fontsize=50
)

ax1.set_ylabel(
    r"$\bar{x}_E$",
    fontsize=50,
    color = white_color
)

ax1.set_xticks(
    [0, 10, 20, 30]
)

ax1.set_yticks(
    [0.8,0.9,1.0,1.1,1.2]
)

ax1.tick_params(
    axis='both',
    labelsize=50
)

ax1.set_xlim([0, 30])
ax1.set_ylim([0.8, 1.2])

ax1.grid(False)


# ============================================================
# LOWER PANEL
# Excitatory IFR vs Time
# ============================================================

# ------------------------------------------------------------
# Left y-axis: Excitatory IFR
# ------------------------------------------------------------

ax2.plot(
    ti_downsampled / 1000,
    rE_downsampled,
    color=red_IFR,
    linewidth=4,
    zorder=2
)

ax2.set_ylabel(
    "IFR",
    fontsize=50,
    color=white_color # red_IFR -- white_color
)

ax2.tick_params(
    axis='y',
    labelsize=50,
    colors=red_IFR
)


# ============================================================
# Right y-axis: x_E
# ============================================================

ax2_right = ax2.twinx()

ax2_right.plot(
    ti_downsampled / 1000,
    xNMDA_downsampled,
    color=purple_STD,
    linewidth=4,
    zorder=100
)

ax2_right.set_ylabel(
    "$x_E$",
    fontsize=50,
    color=purple_STD # purpleSTD -- white_color
)

ax2_right.tick_params(
    axis='y',
    labelsize=50,
    pad=10,
    color=purple_STD,       # Tick marks always purple
    labelcolor=purple_STD  # Tick labels purpleSTD--white_color
)

# ------------------------------------------------------------
# Put right axis above left axis
# ------------------------------------------------------------

ax2.set_zorder(2)
ax2_right.set_zorder(1)

# Make left axis transparent
ax2.patch.set_visible(False)


# ============================================================
# Lower panel formatting
# ============================================================

ax2.set_xlabel(
    "Time (s)",
    fontsize=50
)

ax2.tick_params(
    axis='x',
    labelsize=50
)

ax2.set_xlim([10, 60])
ax2.set_xticks([10, 35, 60])
ax2.set_xticklabels(['0', '25', '50'])


# Left axis: rE
ax2.set_ylim([0, 30])
ax2.set_yticks([0, 15, 30])


# Right axis: xE
ax2_right.set_ylim([0.8, 1.1])
ax2_right.set_yticks([0.8, 0.9, 1.0, 1.1])


ax2.grid(False)


# ============================================================
# LAYOUT
# ============================================================

plt.tight_layout()

# ============================================================
# SCALE EVERYTHING PROPORTIONALLY
# ============================================================

for txt in fig.findobj(match=plt.Text):
    txt.set_fontsize(txt.get_fontsize() * escala)

for line in fig.findobj(match=plt.Line2D):
    line.set_linewidth(line.get_linewidth() * escala)

for ax in fig.axes:
    ax.tick_params(
        axis='both',
        which='both',
        labelsize=plt.rcParams['xtick.labelsize'] * escala
        if isinstance(plt.rcParams['xtick.labelsize'], (int, float))
        else 10 * escala
    )

    ax.xaxis.labelpad *= escala
    ax.yaxis.labelpad *= escala

    ax.tick_params(
        axis='both',
        which='both',
        pad=3.5 * escala
    )

gs.update(hspace=0.35)

# ============================================================
# FINAL TICK LABEL SIZES
# ============================================================

ax1.tick_params(axis='both', labelsize=20)
ax2.tick_params(axis='both', labelsize=20)
ax2_right.tick_params(axis='both', labelsize=20)

# ============================================================
# SAVE
# ============================================================

plt.savefig(MeanE_vs_xE.pdf",dpi=1500,bbox_inches="tight")
plt.savefig("MeanE_vs_xE.eps",dpi=1500,bbox_inches="tight")
plt.savefig("MeanE_vs_xE.jpeg",dpi=1500,bbox_inches="tight")
plt.show()
