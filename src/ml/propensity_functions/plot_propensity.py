import matplotlib.pyplot as plt
import matplotlib as mpl
import scienceplots
plt.style.use('science')
###
def plot_prop(iso_dat:str,start_pos:str,temp:str,tau:str):
    """
    function takes input csv file containing propensities from ICE
    and structure from MDAnalysis atom group
    =================
    iso_dat : csv
    start_pos : MDA atom group (i.e. md.Universe.atoms)
    ----
    temp,tau : strings for the end plot
    """
    C_B = True
    #start_pos = md.Universe(start_pos,topology_format="LAMMPSDUMP").atoms
    three_d = True
    def av_iso_list(inp):
        """ 
        Takes input dataFrame and calcs propensity
        """
        output_df = []
        for i in range(len(inp)):
            output_df.append(inp.iloc[i,::].mean())
        return output_df

    propensity = av_iso_list(iso_dat)
    propensity = propensity[:3277]
    #print(propensity)
    print(f"averaged {len(propensity)} atoms")

    x = []
    y = []
    z = []
    for x_i,y_i,z_i in start_pos.positions.tolist()[:3277]:
        x.append(x_i)
        y.append(y_i)
        z.append(z_i)

    col = 'bwr'
    cm = plt.cm.get_cmap(col)
    z_c = propensity
    cmap = mpl.cm.bwr #coolwarm
    #norm = mpl.colors.Normalize(vmin=min(propensity), vmax=max(propensity))
    #cmap = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    cmap = mpl.cm.ScalarMappable(cmap=cmap) # no normalize
    #fig = plt.figure()#projection='3d')
    #ax = fig.add_subplot(projection='3d')
    fig = plt.figure(figsize=[20,10])
    if three_d:
        ax = fig.add_subplot(222,projection="3d")
        ax1 = fig.add_subplot(221,projection="3d")
        ax2 = fig.add_subplot(211,projection="3d")
        siz = 250
        dep = False #True

        ax.scatter(x,y,z,c=z_c,cmap=col,depthshade=dep,edgecolor='black',linewidth=0.25,s=siz)
        if C_B:
            cbar = plt.colorbar(cmap,
                                ax=ax,
                                label=r'Dynamic propensity / $\left\langle\frac{n(t|0)}{n_{\delta t}}\right\rangle_{ic}$')
        else:
            cbar = plt.colorbar(cmap,ax=ax,label=r'Dynamic propensity / $\langle \Delta r_i\rangle_{ic}$')
        #cbar.set_ticks([])
        
        ax1.scatter(x,y,z,c=z_c,cmap=col,depthshade=dep,edgecolor='black',linewidth=0.25,s=siz)
        ax2.scatter(x,y,z,c=z_c,cmap=col,depthshade=dep,edgecolor='black',linewidth=0.25,s=siz)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        ax.set_zlabel('z')
        ax.set_xlabel('x')
        ax.set_ylabel('y')

        ax1.set_xticks([])
        ax1.set_yticks([])
        ax1.set_zticks([])
        ax1.set_zlabel('z')
        ax1.set_xlabel('x')
        ax1.set_ylabel('y')

        ax2.set_xticks([])
        ax2.set_yticks([])
        ax2.set_zticks([])
        ax2.set_zlabel('z')
        ax2.set_xlabel('x')
        ax2.set_ylabel('y')

        plt.title(f'Starting configuration T = {temp} at $t = \\tau_{{BB}} =${float(tau)*5000*0.004}')

        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False

        ax2.xaxis.pane.fill = False
        ax2.yaxis.pane.fill = False
        ax2.zaxis.pane.fill = False

        ax1.xaxis.pane.fill = False
        ax1.yaxis.pane.fill = False
        ax1.zaxis.pane.fill = False
        # Now set color to white (or whatever is "invisible")
        ax.xaxis.pane.set_edgecolor('w')
        ax.yaxis.pane.set_edgecolor('w')
        ax.zaxis.pane.set_edgecolor('w')

        ax1.xaxis.pane.set_edgecolor('w')
        ax1.yaxis.pane.set_edgecolor('w')
        ax1.zaxis.pane.set_edgecolor('w')

        ax2.xaxis.pane.set_edgecolor('w')
        ax2.yaxis.pane.set_edgecolor('w')
        ax2.zaxis.pane.set_edgecolor('w')
        """
        ax.set_xlim([-24,24])
        ax.set_ylim([-24,24])
        ax.set_zlim([-24,24])

        ax1.set_xlim([-2,2])
        ax1.set_ylim([-24,24])
        ax1.set_zlim([-24,24])
        

        ax2.set_xlim([-50,50])
        ax2.set_ylim([-24,24])
        ax2.set_zlim([-24,24])
        """
        #ax.set_axis_off()
        ax1.view_init(180, 0)
        ax2.view_init(90, 180)

        #plt.axlim_clip=True
        """
        ax.axis('off')
        ax1.axis('off')
        ax2.axis('off')
        """
    elif two_2d:
        print('fart')
        
    fig.tight_layout()
    plt.show()
