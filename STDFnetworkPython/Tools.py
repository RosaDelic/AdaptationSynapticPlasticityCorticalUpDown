import numpy as np
from numba import jit, njit,prange
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib as mpl
from scipy.signal import find_peaks

# Reproducible random number generator
rng = np.random.default_rng(42)

def SDNumber(length):    
    SD = rng.normal(0,1,length)
    SD = (SD-np.floor(SD))*(SD>1)+(SD-np.ceil(SD))*(SD<-1)+SD*(np.abs(SD)<=1)
    return SD

@njit()
def padding(array,num_zerosleft,num_zerosright):
    left = np.zeros(num_zerosleft)
    right = np.zeros(num_zerosright)
    padding_array = np.concatenate([left,array,right])
    
    return padding_array

def firing_amplitude_matrix(nNeurons,time,voltage):
    #public method: calculate 
    #firing_matrix: (nNeurons,N) matrix with (n,t)=1 if at time t, neuron n elicits a spike
    #amplitud_matrix: (nNeurons,N) matrix with the value of the amplitude of the spike fired at time t

    #Matrix to return
    firing_matrix = np.zeros([nNeurons,len(time)])
    amplitude_matrix = np.zeros([nNeurons,len(time)])

    #Matrix to store peaks positions for each neuron
    for neuron in range(nNeurons):
        peaks, _ = find_peaks(voltage[neuron,:], height=0) #height: required heigh for peaks to be considered spikes

        firing_matrix[neuron,peaks] = np.ones(len(peaks),)

        #amplitude_matrix[neuron,peaks] = voltage[neuron,peaks]


    return firing_matrix#,amplitude_matrix

def plasticity_matrix(nNeurons,time,plasticity_trace,plasticity_type):
    #public method: calculate 
    #plasticity_matrix: (nNeurons,N) matrix with (n,t)=1 if at time t, neuron n presents a peak in the plasticity_trace
    #plasticity_type: "D"--> Depression // "F" --> Facilitation

    #Matrix to return
    plasticity_matrix = np.zeros([nNeurons,len(time)])

    #Differentiate plasticity_type
    if plasticity_type == "D":
        plasticity_trace = 1.-plasticity_trace

    #Matrix to store peaks positions for each neuron
    for neuron in range(nNeurons):
        peaks, _ = find_peaks(plasticity_trace[neuron,:], height=0.5) #height: required heigh for peaks to be considered spikes

        plasticity_matrix[neuron,peaks] = np.ones(len(peaks),)

        #amplitude_matrix[neuron,peaks] = voltage[neuron,peaks]


    return plasticity_matrix#,amplitude_matrix

@njit(parallel=True)
def IFRnetwork(window, window_width, firing_matrix, tol, nNeurons,ExcInh):
    #Function to calculate the firing rate of each neuron in the network and store it in a matrix firing_rate

    #calculate the length of the slidding window
    len_window = int(window_width/tol)
    
    #calculate the length of each neuron spiking trace    
    len_spikes = len(firing_matrix[0])

    #calculate the length difference between the window and the spiking trace
    difference = int((len_spikes-len_window)/2)

    #create product output
    prod = np.empty((nNeurons,len_spikes))

    #slidding window
    for shift in prange(2*difference):
        #if np.mod(shift,1000)==0:
        #    print(shift)
            
        prod[:,shift] = np.sum(firing_matrix[:,shift:shift+len_window]*window,axis=1)
        


    firing_rate = np.divide(prod,window_width/1000) #dividim entre 1000 perquè retornam spikes/segon no spikes/ms 
    
    #Define lists to store excitatory/inhibitory neurons firing rate
    Exc = []
    Inh = []
    
    for neuron in range(nNeurons):
        if ExcInh[neuron]==1:
            Inh.append(firing_rate[neuron,:])
        else:
            Exc.append(firing_rate[neuron,:])

    return firing_rate,Exc,Inh   

def plot_IFRnetwork(file:str,time,ExcColor,InhColor,nNeurons,save_foldername,tol):
    #public method: Load file containing firing rate data and plot differentiating between excitatory/inhibitory population

    #-----------------------  IFR over time -------------------
    data = np.load(file)
    Exc_IFR = data["ExcIFR"]
    Inh_IFR = data["InhIFR"]
    firing_rate = data["firing_rate"]

    Exc_mean = np.mean(Exc_IFR,axis=0)
    Inh_mean = np.mean(Inh_IFR,axis=0)

    #-----------------------  IFR eventplot -------------------

    #color to use
    jet = mpl.colormaps['jet']
    #cmap_jet = mpl.cm.get_cmap("jet")

    #initialize vectors needed for ploting: to store peak positions, the amplitude of the peaks, the color corresponding to the normalized amplitud
    tk_neurons = []
    IFR_neurons = []
    normalized_IFR = []
    colors = []

    #calculate needed vectors for ploting: peaks_neuron and amplitude
    #for i in range(int(nNeurons/2)):
    for i in range(nNeurons):
        tk_neuron_i = np.array(np.where(firing_rate[i,:]!=0))
        #tk_neuron_i = np.array(np.where(firing_rate[i,0:int(len(time)/2)]!=0))
        #tk_neuron_i = np.array(np.where(firing_rate[i,int(len(time)/2)+1:len(time)]!=0))
        #tk_neuron_i = np.array(np.where(firing_rate[i,int(len(time)/3):2*int(len(time)/3)]!=0))
        #print(tk_neuron_i)
        IFR_neuron_i = firing_rate[i,tk_neuron_i]

        tk_neuron_i = tk_neuron_i.reshape((tk_neuron_i.size,)).tolist()
        IFR_neuron_i = IFR_neuron_i.reshape((IFR_neuron_i.size,)).tolist()

        tk_neurons.append(tk_neuron_i)
        IFR_neurons.append(IFR_neuron_i)


    #take the minimum and maximum value of amplituds 
    IFR_min = min(min(IFR_neurons))
    IFR_max = max(max(IFR_neurons))
    IFR_norm = mpl.colors.Normalize(vmin=10.0, vmax=60.0)#(vmin=IFR_min, vmax=IFR_max)
    print("IFR_min: ", IFR_min)
    print("IFR_max: ", IFR_max)
    #IFR_norm = mpl.colors.LogNorm(vmin=am_min, vmax=am_max)

    #plot
    for i in range(int(nNeurons)):
    #for i in range(nNeurons):
        normalized_IFR.append(IFR_norm(IFR_neurons[i]))

    fig = plt.figure(figsize=(20,8))
    ax = plt.axes()
    ax.set_facecolor("#00007F") #darker blue color in jet palette
    event_collection = plt.eventplot(tk_neurons,linewidths=4)
    for idx, col in enumerate(event_collection):
        col.set_colors(jet(normalized_IFR[idx]))

    #cbar = plt.colorbar(mpl.cm.ScalarMappable(norm=IFR_norm, cmap=jet),location="right",pad=0.01)

    plt.ylim(0,int(nNeurons))
    plt.xlim(0,len(time))
    #plt.xlim(0, int(len(time)))
    #plt.xlabel("Time(s)",fontsize=40)
    plt.ylabel("Neuron #",fontsize=40)
    #xticks = np.arange(len(time)+1,step=2000/tol)
    #plt.xticks(xticks,fontsize=40,rotation=25)
    #labels = [item.get_text() for item in ax.get_xticklabels()]
    #new_labels = []
    #for idx in range(len(labels)):
    #    element = labels[idx]
    #    new_labels.append(str(int((int(element)*tol)/1000)))
    #ax.set_xticklabels(new_labels)
    ax.set_xticks([])
    #ax.set_yticks([])
    plt.yticks(fontsize=40)
    #tick_font_size = 30
    #cbar.ax.tick_params(labelsize=tick_font_size)
    

    plt.savefig(save_foldername+'/IFReventplot.png')

    plt.close()

    return fig
