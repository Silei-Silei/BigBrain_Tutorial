import scipy.interpolate as sint
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy.stats import spearmanr
import seaborn as sns


def resize_vc(domain,hr,vc):

    # If the domain dimensions are different from the microscopy (hr) image dimensions, reshape the vc output to
    # the correct size, with the same FOV

    if domain.shape == hr.shape:
        vc_resized = vc
    else:
        im_vc = domain.get_voxel_coordinates()
        im_vc = im_vc/np.max(im_vc,axis=0) # normalise
        hr_vc = hr.domain.get_voxel_coordinates()
        hr_vc = hr_vc/np.max(hr_vc,axis=0) # normalise

        x = sint.griddata(im_vc,vc[:,0],hr_vc)
        y = sint.griddata(im_vc,vc[:,1],hr_vc)
        z = sint.griddata(im_vc,vc[:,2],hr_vc)

        vc_resized = np.vstack((np.vstack((x,y)),z)).T
        vc_resized.shape

    return vc_resized



def plot_correlation(x,y,xlabel,ylabel,title='',xlim_lb=100,xlim_ub=300,ylim_lb=-0.05,ylim_ub=1.05):

    # Plot
    plt.figure(figsize=(8, 4))
    
    # Fit robust regression model using Huber's T norm
    X = sm.add_constant(x) # Add a constant to the predictor (for intercept)
    model = sm.RLM(y, X, M=sm.robust.norms.HuberT())
    results = model.fit()
    
    # Calculate Spearman's rank correlation as a robust correlation coefficient
    correlation, _ = spearmanr(x, y)
    
    # Plot
    plt.subplot(121)
    # plt.gca().set_aspect('equal', adjustable='box')
    plt.scatter(x, y, color='blue', s=0.5)
    
    # Add line of best fit
    line = results.predict(X)
    plt.plot(x, line, label=f'Robust Fit (Spearman r={correlation:.2f})', color='black') 
    plt.legend(loc='upper left')
    
    # Add titles and labels
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.xlim(xlim_lb,xlim_ub)
    plt.ylim(ylim_lb,ylim_ub)
    
    #### Density plot
    plt.subplot(122)
    # plt.gca().set_aspect('equal', adjustable='box')
    sns.kdeplot(x=x, y=y, cmap='bwr', fill=True, thresh=1e-1, levels=100)
    
    # Add titles and labels
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.xlim(xlim_lb,xlim_ub)
    plt.ylim(ylim_lb,ylim_ub)
    
    # Add a line of best fit
    plt.plot(x, line, label=f'Robust Fit (Spearman r={correlation:.2f})', color='black') # line of best fit
    plt.legend(loc='upper left')
    
    # Show the plot
    plt.tight_layout()
    plt.show()

