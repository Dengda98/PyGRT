import pygrt

for method in ("GRT", "FDM"):
    rayleigh = pygrt.io.read_secfunc(f"secfunc_{method}_R")[0]
    love = pygrt.io.read_secfunc(f"secfunc_{method}_L")[0]
    fig, axs = pygrt.plot.plot_secfunc({f"Rayleigh — {method}": rayleigh, f"Love — {method}": love})
    axs[0].legend(loc="lower left" if method == "GRT" else "upper left")
    axs[1].legend(loc="lower left")
    fig.savefig(f"{method.lower()}_secfunc.svg")
