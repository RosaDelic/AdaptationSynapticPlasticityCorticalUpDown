import numpy as np
import time
from Prerelease import Prerelease
import numba as nb
from numba import jit, njit
import math

@njit
def TM_rk45_2(RHS, t0, tf, x0, N, h, neq, nNeurons, nexc, ninh, nvar, P, ExcInh, fD_AMPA, fD_NMDA, fD_GABA, fF_AMPA, fF_NMDA, fF_GABA, P0_STF, randomvL, randomgL, randomgsd, store_step, Iext_array):
    # ===============================
    # Time constants (TM model)
    # ===============================
    tau_recAMPA  = 0.00001
    tau_recNMDA  = 0.00001
    tau_recGABA  = 0.00001

    tau_facilAMPA = 0.00001
    tau_facilNMDA = 0.00001
    tau_facilGABA = 0.00001
 
    U0_AMPA = P0_STF
    U0_NMDA = P0_STF
    U0_GABA = P0_STF

    Vthre = -50.0

    # Some ionic conductances variables
    Pyramneuron_gkca = 0.57
    Pyramneuron_gkna = 1
    Pyramneuron_vK = -100
    Pyramneuron_Kd = 30

    # ===============================
    # Plasticity state variables
    # ===============================
    xAMPA = np.ones(nNeurons)
    xNMDA = np.ones(nNeurons)
    xGABA = np.ones(nNeurons)

    uAMPA = U0_AMPA * np.ones(nNeurons)
    uNMDA = U0_NMDA * np.ones(nNeurons)
    uGABA = U0_GABA * np.ones(nNeurons)

    # ===============================
    # Storage arrays
    # ===============================
    
    # Define storage step and storage index
    i_store = 1
    N_store = (N+store_step-1)//store_step

    xAMPA_hist = np.empty((nNeurons, N_store))
    xNMDA_hist = np.empty((nNeurons, N_store))
    xGABA_hist = np.empty((nNeurons, N_store))

    uAMPA_hist = np.empty((nNeurons, N_store))
    uNMDA_hist = np.empty((nNeurons, N_store))
    uGABA_hist = np.empty((nNeurons, N_store))

    # ===============================
    # Indexing
    # ===============================
    #indexes of x0 where the variables AMPA, NMDA and GABA for pyramidal neurons are located
    indexAMPA = 9+np.arange(nNeurons)*neq #vectors of length 320
    indexNMDA = 10+np.arange(nNeurons)*neq
    indexGABA = 12+np.arange(nNeurons)*neq

    #indexes of x0 where the variables AMPA, NMDA and GABA for interneurons are located
    indexsynAMPA = 16+np.arange(nNeurons)*neq #vectors of length 320
    indexsynNMDA = 17+np.arange(nNeurons)*neq
    indexsynGABA = 19+np.arange(nNeurons)*neq

    #indexes of x0 and pre where the variables of voltage of the pyramidal neurons (vs) and interneurons (v) are located --> used to update pRel 
    indexvspyram = 1 + np.arange(nNeurons)*neq
    indexvinter  = 13 + np.arange(nNeurons)*neq

    #indexes of voltage of excitatory and inhibitory neurons
    voltage_positions = (1+np.arange(nNeurons)*neq)*(1-ExcInh)+(13+np.arange(nNeurons)*neq)*ExcInh
    voltageD_positions = (2+np.arange(nNeurons)*neq)*(1-ExcInh)
    adaptation_positions = (7+np.arange(nNeurons)*neq)*(1-ExcInh)
    calcium_positions = (8+np.arange(nNeurons)*neq)*(1-ExcInh)

    # ===============================
    # Network variable storage
    # ===============================
    ti = np.empty(N_store)
    wi = np.empty((nvar, N_store))
    voltage = np.empty((nNeurons, N_store))
    adaptation_current = np.empty((nNeurons,N_store))
    calcium_current = np.empty((nNeurons,N_store))

    ti[0] = t0
    #wi[:, 0] = x0
    voltage[:, 0] = x0[voltage_positions]

    xAMPA_hist[:, 0] = xAMPA
    xNMDA_hist[:, 0] = xNMDA
    xGABA_hist[:, 0] = xGABA

    uAMPA_hist[:, 0] = uAMPA
    uNMDA_hist[:, 0] = uNMDA
    uGABA_hist[:, 0] = uGABA

    # ===============================
    # Time stepping
    # ===============================
    t = t0
    i = 1
    
    # Preallocate spike array to check for spikes during integration
    spike = np.zeros(nNeurons)

    for i in range(1,N+1):
        #if i % 10000 ==0:
            #print("Step: ", i)
        pre_vs = x0[indexvspyram].copy()
        pre_vi = x0[indexvinter].copy()


        # -------------------------------
        # RK4 integration
        # -------------------------------
        k1 = h * RHS(t, x0, neq, nNeurons, nvar, ExcInh, P, randomvL, randomgL, randomgsd, indexAMPA, indexNMDA, indexGABA, indexsynAMPA, indexsynNMDA, indexsynGABA, xAMPA, xNMDA, xGABA, uAMPA, uNMDA, uGABA, Iext_array[i])
 
        k2 = h * RHS(t + h/2, x0 + k1/2, neq, nNeurons, nvar, ExcInh, P, randomvL, randomgL, randomgsd, indexAMPA, indexNMDA, indexGABA, indexsynAMPA, indexsynNMDA, indexsynGABA, xAMPA, xNMDA, xGABA, uAMPA, uNMDA, uGABA, Iext_array[i])

        k3 = h * RHS(t + h/2, x0 + k2/2, neq, nNeurons, nvar, ExcInh, P, randomvL, randomgL, randomgsd, indexAMPA, indexNMDA, indexGABA, indexsynAMPA, indexsynNMDA, indexsynGABA, xAMPA, xNMDA, xGABA, uAMPA, uNMDA, uGABA, Iext_array[i])

        k4 = h * RHS(t + h, x0 + k3, neq, nNeurons, nvar, ExcInh, P, randomvL, randomgL, randomgsd, indexAMPA, indexNMDA, indexGABA, indexsynAMPA, indexsynNMDA, indexsynGABA, xAMPA, xNMDA, xGABA, uAMPA, uNMDA, uGABA, Iext_array[i])

        x0 = x0 + (k1 + 2*k2 + 2*k3 + k4) / 6.0
        t += h

        # -------------------------------
        # Spike detection
        # -------------------------------
        x0_vs = x0[indexvspyram]
        x0_vi = x0[indexvinter]

        spike[:] = (((pre_vs < Vthre) & (x0_vs > Vthre) & (ExcInh == 0))|
                    ((pre_vi < Vthre) & (x0_vi > Vthre) & (ExcInh == 1))
                   )

        # -------------------------------
        # TM plasticity: decay
        # -------------------------------
        xAMPA = 1.0 + (xAMPA - 1.0) * math.exp(-h / tau_recAMPA)
        xNMDA = 1.0 + (xNMDA - 1.0) * math.exp(-h / tau_recNMDA)
        xGABA = 1.0 + (xGABA - 1.0) * math.exp(-h / tau_recGABA)

        uAMPA = U0_AMPA + (uAMPA - U0_AMPA) * math.exp(-h / tau_facilAMPA)
        uNMDA = U0_NMDA + (uNMDA - U0_NMDA) * math.exp(-h / tau_facilNMDA)
        uGABA = U0_GABA + (uGABA - U0_GABA) * math.exp(-h / tau_facilGABA)

        # -------------------------------
        # TM plasticity: spike updates
        # -------------------------------
        fD = 0.25
        xAMPA *= (1.0 - fD*uAMPA * spike * (1 - ExcInh))
        xNMDA *= (1.0 - fD*uNMDA * spike * (1 - ExcInh))
        xGABA *= (1.0 - fD*uGABA * spike * ExcInh)

        uAMPA += spike * (1 - ExcInh) * (U0_AMPA * (1.0 - uAMPA))
        uNMDA += spike * (1 - ExcInh) * (U0_NMDA * (1.0 - uNMDA))
        uGABA += spike * ExcInh * (U0_GABA * (1.0 - uGABA))

        # -------------------------------
        # Store
        # -------------------------------
        if i % store_step == 0: 
            # Time-Voltage store
            ti[i_store] = t
            voltage[:, i_store] = x0[voltage_positions]

            # Sodium-potassium (IkNa) current --> Our adaptation
            wNa=0.37/(1+(38.7/x0[adaptation_positions])**3.5)
            adaptation_current[:,i_store] = Pyramneuron_gkna*wNa*(x0[voltage_positions]-Pyramneuron_vK)

            # Calcium-potassium (IkCa) current 
            Ca = x0[calcium_positions]
            calcium_current[:,i_store] = ((Pyramneuron_gkca*Ca)/(Ca+Pyramneuron_Kd))*(x0[voltageD_positions]-Pyramneuron_vK)

            xAMPA_hist[:, i_store] = xAMPA
            xNMDA_hist[:, i_store] = xNMDA
            xGABA_hist[:, i_store] = xGABA

            uAMPA_hist[:, i_store] = uAMPA
            uNMDA_hist[:, i_store] = uNMDA
            uGABA_hist[:, i_store] = uGABA

            i_store += 1

    return (ti, voltage, adaptation_current, calcium_current, xAMPA_hist, xNMDA_hist, xGABA_hist, uAMPA_hist, uNMDA_hist, uGABA_hist)

