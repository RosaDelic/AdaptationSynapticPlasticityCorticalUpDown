# Adaptation and Synaptic Plasticity in Cortical Up and Down states

#Computational study of the interplay between neuronal adaptation and short-term synaptic plasticity in cortical Up–Down and asynchronous dynamics, from spiking network models to firing rate models.

The brain exhibits a rich repertoire of collective activity patterns arising from the interaction of intrinsic neuronal dynamics, recurrent connectivity, synaptic plasticity, and network architecture. Slow cortical oscillations ($< 1$ Hz), characterized by alternating periods of high neuronal activity (Up states) and periods of relative silence (Down states), are a prominent feature of the brain mainly observed during slow-wave sleep and anesthesia, whereas the transition to wakefulness is associated with more asynchronous, tonic cortical activity. Computational models have shown that intrinsic adaptation can regulate transitions between these regimes, while short-term synaptic plasticity can independently reshape network dynamics; however, how these mechanisms interact remains less well understood.

In this work, we investigate how intrinsic adaptation and short-term synaptic plasticity interact to shape cortical network activity and transitions between quiescent, Up--Down and asynchronous regimes. We extend a bioinspired spiking network (SNN) model~\cite{compte2003cellular} with short-term synaptic plasticity. Guided by a systematic decomposition of the SNN, we then construct a low-dimensional, phenomenological excitatory–inhibitory firing-rate model (FRM) that incorporates adaptation and short-term synaptic plasticity, introducing variables and interactions progressively as required to reproduce the network's dynamical repertoire. The FRM reproduces the main activity regimes and transitions of the spiking network while providing a computationally tractable framework to systematically analyze their underlying mechanisms. In particular, adaptation and synaptic depression promote the transition from Up and Down states to asynchronous activity, whereas synaptic facilitation can promote transitions from silent to Up and Down or asynchronous regimes.

We provide access to the three folders with the codes that we implemented to carry out this work.

1. Python: Contains the codes that we implemented to perform simulations of the spiking neural network. We provide access to the main files that we used to study the SNN dynamics under different conditions.

2. Matlab: Contains the codes that we implemented to perform simulations of the firing rate model.

3. Auto: Contains the codes that we implemented with the AUTO-07p software to study the firing rate model.



