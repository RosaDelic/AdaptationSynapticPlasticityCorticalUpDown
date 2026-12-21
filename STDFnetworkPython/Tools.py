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
