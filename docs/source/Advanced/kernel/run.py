# -----------------------------------------------------------------
# BEGIN plot
import numpy as np
import matplotlib.pyplot as plt
from typing import Union
import pygrt 

# Read the kernels at all frequencies
# Omit ktypes to read all kernels as 2D arrays of shape (nfreqs, nvels)
kerDct = pygrt.io.read_kernels_freqs("KERNEL/mod1_0.03_0")
print(kerDct.keys())
# dict_keys(['_vels', '_freqs', 'EX_q', 'EX_w', 'VF_q', 'VF_w', 'HF_q', 'HF_w', 'HF_v', 'DD_q', 'DD_w', 'DS_q', 'DS_w', 'DS_v', 'SS_q', 'SS_w', 'SS_v'])

# Plot the kernels
def plot_kernel(kerDct:dict, RorI:bool, out:Union[str,None]=None):
    funcRorI = np.real if RorI else np.imag

    ktypes = []
    for key in kerDct:
        if key[0] == '_':
            continue
        ktypes.append(key)

    srctypes = ['EX', 'VF', 'HF', 'DD', 'DS', 'SS']

    vels = kerDct['_vels']
    freqs = kerDct['_freqs']

    fig = plt.figure(figsize=(12, 3.3*len(srctypes)), constrained_layout={"h_pad": 0.12})
    gs = fig.add_gridspec(len(srctypes), 3)
    qwvLst = ['q', 'w', 'v']
    for ik, key in enumerate(ktypes):
        srctype, qwv = key.split("_")
        
        ax = fig.add_subplot(gs[srctypes.index(srctype), qwvLst.index(qwv)])

        # Normalize across velocities at each frequency
        data = kerDct[key].copy()
        data[...] = data/np.max(np.abs(data), axis=1)[:,None]

        pcm = ax.pcolormesh(freqs, vels, np.abs(funcRorI(data)).T, vmin=0, vmax=1, shading='nearest', rasterized=True)
        ax.set_xlabel("Frequency (Hz)")
        ax.set_ylabel("Velocity (km/s)")
        ax.set_title(key)
        fig.colorbar(pcm, ax=ax)

    if RorI:
        fig.suptitle("Real parts of Kernels", fontsize=20)
    else:
        fig.suptitle("Imag parts of Kernels", fontsize=20)

    if out is not None:
        fig.savefig(out, bbox_inches='tight')


plot_kernel(kerDct, False, "imag.svg")
plot_kernel(kerDct, True, "real.svg")
# END plot
# -----------------------------------------------------------------
