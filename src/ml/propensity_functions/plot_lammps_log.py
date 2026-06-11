import matplotlib.pyplot as plt
import scienceplots
import numpy as np
import argparse
plt.style.use('science')
##
parser = argparse.ArgumentParser()
parser.add_argument("file",help="what do you think this is you moron??")
args = parser.parse_args()
##
flag = False
pres = []
temp = []
msd = []
with open(args.file,"r") as rr:
    for line in rr:
        t = line.split()
        try:
            if flag:
                if t[0] == "Loop":
                    break
                else:
                    pres.append(float(t[1]))
                    temp.append(float(t[2]))
                    msd.append(float(t[-1]))
            if not flag:
                if (t[0] == "Step") and (t[2] != "E_pair"):
                    flag = True
        except IndexError:
            continue
#################################################################
p_mean = np.array(pres).mean()
t_mean = np.array(temp).mean()
##
fig,axs = plt.subplots(1,2)
#
axs[0].plot(temp,label=f"Temp, $\\mu$:{t_mean:0.3f}")
axs[0].plot(pres,label=f"Pressure, $\\mu:${p_mean:0.3f}")
#
axs[1].plot(msd,label="MSD")
#
axs[0].legend()
axs[1].legend()
fig.tight_layout()
plt.show()
