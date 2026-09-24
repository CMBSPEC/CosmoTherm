import numpy as np
import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib import animation

# Match the constants used by the native solver (cgs units).
_CT_KB = 1.3806504e-16
_CT_H = 6.62606896e-27
_CT_C = 2.99792458e10


def _intensity_from_solution(solution, redshifts):
    """Derive present-day Jy/sr relative to the stored Tg blackbody."""
    redshifts = np.atleast_1d(np.asarray(redshifts, dtype=float))
    x = solution.get_x()
    dnx = solution.get_Dnx(redshifts)
    reference_temperature = solution.get_Tg(redshifts) / (1.0 + redshifts)
    conversion = 2.0 * _CT_KB**3 / (_CT_H**2 * _CT_C**2) * 1.0e23
    return conversion * reference_temperature[:, None]**3 * x[None, :]**3 * dnx

###############################################################
# Plotting
###############################################################
    
def plot_DIx(sols,
             colors=None,
             linestyles=None,
             linewidths=None,
             labels=None,
             save=None,
             **kwargs):
    
    #LaTeX use
    plt.rcParams.update({
      "text.usetex": True,
      "font.family": "Helvetica"
    })
    
    #Input check
    sols = np.array(sols)
    if (sols.shape == (2,)):
        sols = np.array([sols])
    if not (sols.ndim == 2):
        raise TypeError("Expecting array of pairs having shape (n,2) with thermalization solution as first element of pair and redshift z as second element of pair.")
    elif not (sols.shape[1] == 2):
        raise TypeError("Expecting array of pairs having shape (n,2) with thermalization solution as first element of pair and redshift z as second element of pair.")
    
    #Checking input and setting plot properties
    nsols = len(sols)
    if colors is None:
        cmap = plt.cm.rainbow
        colors = cmap(np.linspace(0, 1, nsols))
    if linestyles is None:
        linestyles = ["-"]*len(sols)
    if linewidths is None:
        linewidths = [1.5]*len(sols)
    if labels is None:
        labels = [fr"${i}$" for i in np.arange(1,len(sols)+1)]
        
    #Main figure
    if "figure" in kwargs:
        fig = plt.figure(**kwargs["figure"])
    else:
        fig = plt.figure(figsize=(10,10))
        
    ax = fig.add_subplot(111)
        
    #Grid
    if "grid" in kwargs:
        ax.grid(**kwargs["grid"])
    else:
        ax.grid(which="both", color='gray', alpha=0.25, linestyle='-', linewidth=0.3)
    
    #Axes limits
    if "xlim" in kwargs:
        ax.set_xlim(**kwargs["xlim"])
    else:
        ax.set_xlim(1e-2,1e+2)
    if "ylim" in kwargs:
        ax.set_ylim(**kwargs["ylim"])
    else:
        ax.set_ylim(-100,100)
        
    #Axes scales
    if "xscale" in kwargs:
        ax.set_xscale(**kwargs["xscale"])
    else:
        ax.set_xscale('log')
    if "yscale" in kwargs:
        ax.set_yscale(**kwargs["yscale"])
        
    #Axes ticks
    ax.tick_params(axis='both', which='major', labelsize=18)
    ax.tick_params(axis='both', which='minor', labelsize=15)
    if "xtick_params" in kwargs:
        ax.tick_params(axis='x',**kwargs["xtick_params"])
    if "ytick_params" in kwargs:
        ax.tick_params(axis='y',**kwargs["ytick_params"])
    if "bothtick_params" in kwargs:
        ax.tick_params(axis='both',**kwargs["bothtick_params"])
     
    #Axes labels
    if "xlabel" in kwargs:
        ax.set_xlabel(**kwargs["xlabel"])
    else:
        ax.set_xlabel(r"$x$", fontsize=20)   
    if "ylabel" in kwargs:
        ax.set_ylabel(**kwargs["ylabel"])
    else:
        ax.set_ylabel(r"$\Delta I_x~\mathrm{[Jy/sr]}$",fontsize=20)
        
    #Figure title
    if "title" in kwargs:
        ax.set_title(**kwargs["title"])
     
    #Plotting the results finally
    lines = []
    for (i,(sol,z),c,ls,lw,la) in zip(range(nsols),sols,colors,linestyles,linewidths,labels):
        x = sol.get_x()
        DIx = _intensity_from_solution(sol, z)[0]
        line, = ax.plot(x,DIx,color=c,linestyle=ls,linewidth=lw,label=str(la),zorder=i)
        lines.append(line)
        
    #Text
    if "text" in kwargs:
        ax.text(**kwargs["text"],transform=ax.transAxes)
        
    #Figure legend
    if "legend" in kwargs:
        ax.legend(**kwargs["legend"])
    else:
        ax.legend(fontsize=18)
        
    if save is not None:
        fig.savefig(save, dpi=300)
    
    return fig, ax, lines

###############################################################
# Animation
###############################################################

def animate_DIx(sols,
                zstart=None,
                zend=None,
                nframes=None,
                interval=None,
                colors=None,
                linestyles=None,
                linewidths=None,
                labels=None,
                save=None,
                **kwargs):
    

    sols = np.array(sols)
    if not (sols.ndim == 1):
        raise TypeError("Expecting 1D array of thermalization solution.")
    
    if(zstart is None and zend is None):
        zstart = np.max(sols[0].get_z())
        zend = np.min(sols[0].get_z())
    if(nframes is None):
        nframes = len(sols[0].get_z())
    if(interval is None):
        interval = 50
    
    zvals = np.logspace(np.log10(zstart),np.log10(zend),nframes,endpoint=True)
    
    sols_x = []
    sols_DIx = []
    for sol in sols:
        sols_x.append(sol.get_x())
        sols_DIx.append(_intensity_from_solution(sol, zvals[::-1])[::-1])

    fig, ax, lines = plot_DIx(np.vstack((sols.T,[zstart]*len(sols))).T,
                              colors,linestyles,linewidths,labels,**kwargs)
    
    time_text = ax.text(0.05, 0.05, '', transform=ax.transAxes, ha="left", va="bottom", fontsize=20)
    
    def update(frame):
        z = zvals[frame%len(zvals)]
        time_text.set_text(fr"$z={z:.3e}$")
        for i in range(len(sols)):
            lines[i].set_data(sols_x[i],sols_DIx[i][frame])
        return lines + [time_text,]

    anim = animation.FuncAnimation(fig, update, frames=np.arange(nframes), blit=True, interval=interval)
    if save is not None:
        anim.save(save, writer="ffmpeg")

    return fig, ax, anim
