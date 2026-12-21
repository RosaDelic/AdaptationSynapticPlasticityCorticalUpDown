from Tools import firing_amplitude_matrix,IFRnetwork
from scipy import signal
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d

def NetworkSTDall2(Dnumber, Fnumber, P0_STF, t0, tf, h, store_step, STP_rule,Ivalue):
    #=========================================================  Inputs  ============================================================
    #Dnumber: Depression factor
    #Fnubmer: Facilitation factor
    #t0: Initial time
    #tf: Final time
    #h: discretization in the rk45 method to solve network system
    
    #============================================  MAIN PROGRAM ALL FUNCTIONS TOGETHER  =============================================
    #delete the objects/variables specified
    #del variable_name

    #printing the directory variables
    #d=dir()
    #print(d)

    #printing all global variables
    #g = globals()
    #print(g)

    #0. Imports
    import time
    import numpy as np
    import scipy as sc
    from scipy.signal import convolve
    import matplotlib.pyplot as plt
    from NetworkField2 import NetworkField2
    from TM_rk45_2 import TM_rk45_2
    from TM_rk45SaveAll import rk45Network_TMSaveAll
    from rk45Network import rk45Network
    from Tools import SDNumber


    print('--------------------------  STD - NETWORK  ---------------------------')


    #1. load BuildNetwork file which contains: 
        # P: 320X320 table where (i,j) = 0 if neurons i and j are connected; (i,j) = 0 otherwise /// i: presyn_neuron, j: postsyn_neuron
        # ExcInh: 1x320 vector where i = 1 identifies inhibitory neurons, i = 0 identifies excitatory neurons

    BN = sc.io.loadmat('BuildNetwork320_DefinitivePaper.mat')
    P = BN['P']
    ExcInh = BN['ExcInh']

    #print shape of read data
    print('----------------------------- Data loaded  ---------------------------')
    print('P shape: ', P.shape)
    print('ExcInh shape before reshape: ', ExcInh.shape)
    ExcInh = ExcInh.reshape((ExcInh.size,))
    print('ExcInh shape after reshape: ', ExcInh.shape)


    #2. Define the simulation parameters
        #Dnumber = 1: means no depression
        #Fnumber = 0: means no facilitation
        #fD_AMPA: depression factor in the AMPA neurotransmiters <--> Dnumber
        #fD_NMDA: depression factor in the NMDA neurotransmiters <--> Dnumber
        #fD_GABA: depression factor in the GABA neurotransmiters <--> Dnumber
        #fF_AMPA: facilitation factor in the AMPA neurotransmiters <--> Fnumber
        #fF_NMDA: facilitation factor in the NMDA neurotransmiters <--> Fnumber
        #fF_GABA: facilitation factor in the GABA neurotransmiters <--> Fnumber
        #t0: initial time of the simulation
        #tf: final time of the simulation
        #h: Runge-kutta step 
        #N: total number of iterations in the RK-45 
        #nNeurons: number of neurons in the network
        #neq: number of equations for each neuron in the network

    #Dnumber = 0.91
    #Fnumber = 1.00
    fD_AMPA = fD_NMDA = fD_GABA = Dnumber
    fF_AMPA = fF_NMDA = fF_GABA = Fnumber
    #t0 = 0
    #tf = 10000
    #h = 0.05
    N = int((tf-t0)/h)
    nNeurons = ExcInh.size
    neq = 20
    nvar = nNeurons*neq

    #initialize arrays containing number of presynaptic exc and inh neurons that are connected to each postsyn neuron
    nexc = np.zeros(nNeurons)
    ninh = np.zeros(nNeurons)
    #check if they are actually connected
    connected = P > 0  # shape (N, N)
    #check neuron type
    is_exc = (ExcInh == 0)[:, None]  # shape (N, 1)
    is_inh = (ExcInh == 1)[:, None]
    #compute sum
    nexc = np.sum(connected & is_exc, axis=0)
    ninh = np.sum(connected & is_inh, axis=0)

    #print simulation parameters
    print('----------------------------- Simulation parameters  ---------------------------')
    print('Depression factor, fD: ', Dnumber)
    print('Facilitation factor, fF: ', Fnumber)
    print('Initial time, t0: ', t0)
    print('Final time, tf: ', tf)
    print('Runge-kutta step, h: ', h)
    print('Number of rk45 iterations, N: ', N)
    print('Number of neurons in the network, Nneurons: ', nNeurons)
    print('Number of equations for each neuron, neq: ', neq)
    print('Number of total variables in the network, nvar = Nneuronsxneq: ',nvar)

    #3. Define the vector of initial conditions
    x0 = np.zeros(nvar)
    excvs_positions = 1+np.arange(nNeurons)*neq #these vectors have length 320 (already checked)
    excvd_positions = 2+np.arange(nNeurons)*neq
    inhvs_positions = 13+np.arange(nNeurons)*neq


    excvs_random = SDNumber(len(excvs_positions))
    excvd_random = SDNumber(len(excvd_positions))
    inhvs_random = SDNumber(len(inhvs_positions))
    #Random Numbers to initialize
    x0[excvs_positions] = (-57.5+2.5*excvs_random)*(1-ExcInh)
    x0[excvd_positions] = (-57.5+2.5*excvd_random)*(1-ExcInh)
    x0[inhvs_positions] = (-57.5+2.5*inhvs_random)*ExcInh

    #4. Define the vectors for random parameters of the neurons
    SDvL = SDNumber(nNeurons)
    SDgL = SDNumber(nNeurons)
    SDgsd = SDNumber(nNeurons)

    randomvL = (-60.95 + 0.3*SDvL)*(1-ExcInh)+(-63.8 + 0.15*SDvL)*ExcInh
    randomgL = (0.0667 + 0.0067*SDgL)*(1-ExcInh)+(0.1025 + 0.0025*SDgL)*ExcInh
    randomgsd = ((1.75 + 0.1*SDgsd)*0.1)*(1-ExcInh)

    #5. Define kick current
    t_array = np.arange(0, N) * h  # N points spaced by h
    Iext_array = np.zeros_like(t_array)
    #Iext_array[(t_array >= 0) ] = Ivalue #0.03  # # Define Iext as piecewise values: Set to 1 between 0.5 and 1.0s
    #Iext_array[((t_array >= 50000) & (t_array < 75000))] = Ivalue+0.12 # -0.04 
    #Iext_array[((t_array >= 75000) & (t_array < 100000))] = Ivalue+0.2

    # Set smooth transition from down to up
    #Ivalue = -0.05
    #Iincrease = 0.2

    # Transition parameters (milliseconds)
    #start = 20000
    #duration = 80000
    #end = start + duration

    #Iext_array = np.zeros_like(t_array)

    # Before transition: 0-40 seconds
    #Iext_array[t_array < start] = Ivalue

    # After transition: 90-100 seconds
    #Iext_array[t_array >= end] = Ivalue + Iincrease

    # Gradual linear transition: 40-90 seconds
    #idx_start = np.searchsorted(t_array, start)
    #idx_end = np.searchsorted(t_array, end)

    #Iext_array[idx_start:idx_end] = np.linspace(Ivalue, Ivalue + Iincrease, idx_end - idx_start)

    # Set smooth transition from down to up and down again
    # Set sharp (linear) transition from down to up and down again
    #Ivalue = -0.7
    #Ipeak = -0.1

    # Transition parameters (milliseconds)
    #start = 10000
    #duration_up = 30000
    #hold = 20000
    #duration_down = 30000

    # Time boundaries
    #t1 = start
    #t2 = t1 + duration_up
    #t3 = t2 + hold
    #t4 = t3 + duration_down

    # Initialize input
    #Iext_array = np.full_like(t_array, Ivalue, dtype=float)

    # First transition: -0.7 -> -0.1 (linear)
    #idx_up = (t_array >= t1) & (t_array < t2)

    #Iext_array[idx_up] = np.linspace(Ivalue,Ipeak,np.sum(idx_up))

    # Middle plateau: -0.1
    #idx_hold = (t_array >= t2) & (t_array < t3)
    #Iext_array[idx_hold] = Ipeak

    # Second transition: -0.1 -> -0.7 (linear)
    #idx_down = (t_array >= t3) & (t_array < t4)

    #Iext_array[idx_down] = np.linspace(Ipeak,Ivalue,np.sum(idx_down))

    # Final plateau: -0.7

    #6. Execute rk45 to solve NetworkField
    start = time.time()
    if STP_rule == "TM":
        # Option 1: Tsodyks-Markram STP rule save only essentials
        [ti, voltage, adaptation_current, calcium_current, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist] = TM_rk45_2(NetworkField2, t0, tf, x0, N, h, neq, nNeurons, nexc, ninh, nvar, P, ExcInh, fD_AMPA, fD_NMDA, fD_GABA, fF_AMPA, fF_NMDA, fF_GABA, P0_STF, randomvL, randomgL, randomgsd, store_step, Iext_array)
    elif STP_rule == "TM_save":
        # Option 2: Tsodyks-Markram STP rule save all variables
        [ti, voltage, wi, adaptation_current, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist] = TM_rk45SaveAll(NetworkField2, t0, tf, x0, N, h, neq, nNeurons, nexc, ninh, nvar, P, ExcInh, fD_AMPA, fD_NMDA, fD_GABA, fF_AMPA, fF_NMDA, fF_GABA, P0_STF, randomvL, randomgL, randomgsd, store_step)
    fin = time.time()
    exec_time = fin-start
    print("Fin integration", exec_time)
    
    #7. Determine if the network produces Up&Down 
    firing_matrix = firing_amplitude_matrix(nNeurons,ti,voltage)
    
    #8. Use rectangular window to compute IFR of each neuron
    window_ms=100
    window_size = int(window_ms/h)
    kernel = np.ones(window_size)
    convolved = convolve(firing_matrix,kernel[None, : ], mode='same')
    firing_rate = np.divide(convolved,window_ms/1000)

    #9. Loop to separate into excitatory and inhibitory firing rate
    Exc_IFR = []
    Exc_adaptation = []
    Exc_calcium = []
    Inh_IFR = []
    for neuron in range(nNeurons):
        if ExcInh[neuron]==1:
            Inh_IFR.append(firing_rate[neuron,:])
        else:
            Exc_IFR.append(firing_rate[neuron,:])
            Exc_adaptation.append(adaptation_current[neuron,:])
            Exc_calcium.append(calcium_current[neuron,:])

    #10. Compute mean accros Exc and Inh neurons
    Exc_mean = np.mean(Exc_IFR,axis=0)
    Inh_mean = np.mean(Inh_IFR,axis=0)

    #11. Apply gaussian filter to smooth the signal
    actual_h = 0.05
    sigma = 10/actual_h #sigma (samples) = desired smoothing (ms) / integration_step (ms)
    smoothed_rE = gaussian_filter1d(Exc_mean,sigma)
    smoothed_rI = gaussian_filter1d(Inh_mean,sigma)

    if STP_rule == "TM":
        return ti, voltage, Exc_adaptation, Exc_calcium, firing_matrix, firing_rate, smoothed_rE, smoothed_rI, Iext_array, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist
    elif STP_rule == "TM_save":
        return ti, voltage, wi, randomvL, randomgL, randomgsd, Exc_adaptation, firing_matrix, firing_rate, smoothed_rE, smoothed_rI, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist