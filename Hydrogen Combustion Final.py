#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jun 29 12:12:00 2026

@author: abdulayazmolla
"""

import cantera as ct
import matplotlib.pyplot as plt
import numpy as np

T_list_H2= np.arange(600,1500+1,25) # every 25K
T_list_H2_new= np.arange(800,1500+1,100) # every 100K
Phi_list_H2=np.array([0.7, 1.0, 1.2])
P_list_H2=np.array([101325, 500000, 1e+6, 5e+6]) #Pa

gas = ct.Solution('h2o2.yaml')

#Defining ignition delay time
def ignition_delay(states, species):
    """Ignition time at maximum species concentration"""
    i_ign = states(species).Y.argmax()
    return states.t[i_ign]


ignition_delays_H2 = np.zeros((len(Phi_list_H2),len(P_list_H2), len(T_list_H2)))
for j, Phi in enumerate(Phi_list_H2):
   for k, P in enumerate(P_list_H2):
     for i, T in enumerate(T_list_H2):
         
        # plt.figure(figsize=(9, 5))
      
         gas.TP = T, P 
         gas.set_equivalence_ratio(Phi,'H2', 'O2:1.0,N2:3.76')
     
         r=ct.IdealGasReactor(gas)
         sim=ct.ReactorNet([r])
         states = ct.SolutionArray(gas, extra=['t'])
         t=0.0
         states.append(r.thermo.state, t=t)
         t_time = []
         T_temp = []
         
         print(f"\n--- H2 Temperature={T}K pressure = {P}Pa Eq={Phi} ---")
 
      
         while t<1 :
              t=sim.step()
              t_time.append(t*1e3)
              T_temp.append(r.T)
              states.append(r.thermo.state, t=t)
              
         tau = ignition_delay(states, 'H')
         # tau2 = ignition_delay(states, 'H')
         dTdt = np.diff(T_temp) / np.diff(t_time)
         ignition_idx = np.argmax(dTdt)
         ignited = dTdt[ignition_idx] > 1e4 # K/s threshold

         if ignited:
          ignition_delays_H2[j,k,i] = tau
          
         else:
          ignition_delays_H2[j,k,i] = -tau   # sign-encode "no ignition"    
          
          
 #Combined OH concentration & Temperature vs time plot
 
 
         fig_oh_T, ax1 = plt.subplots(figsize=(9, 6))

         if ignited:
          #plt.plot(t_time, T_temp, label=f'T₀={T} K, τ={tau:.6f} ms')
          print(f"T={T:4.0f}K -> τ={tau:7.6f} ms")
          
          # OH on left y-axis (log scale)
          color_oh = 'tab:blue'
          color_h  = 'tab:green'
          # ax1.plot(states.t * 1e3, states('OH').Y * 100, color=color_oh, linewidth=2.5, label=f'OH (wt%),τ={tau*1e3:.6f} ms')
          ax1.plot(states.t * 1e3, states('H').Y * 100, color=color_h, linewidth=1.5, label=f'H (wt%),τ={tau*1e3:.6f} ms')
          
          ax1.set_xlabel('Time (ms)', fontsize=12, fontweight='bold')
          ax1.set_ylabel('H Mass Fraction (wt%)', fontsize=12, fontweight='bold', color=color_oh)
          ax1.tick_params(axis='y', labelcolor=color_oh)
          ax1.set_yscale('log')
          ax1.grid(True, alpha=0.3, linestyle=':')
            
         # Temperature on right y-axis
         
          ax2 = ax1.twinx()
          color_T = 'tab:red'
          ax2.plot(states.t * 1e3, states.T, color=color_T, linewidth=2.5, linestyle='-', label='Temperature (K)')
          ax2.set_ylabel('Temperature (K)', fontsize=12, fontweight='bold', color=color_T)
          ax2.set_ylim(700,3500)
          
          ax2.set_xlim(0,1)
       
          ax2.tick_params(axis='y', labelcolor=color_T)
          ax2.axvline(tau * 1e3, color='k', linestyle='--', alpha=0.7, label=f'τ_ign = {tau*1e3:.6f} ms')
          # Combined title and legend
          lines_1, labels_1 = ax1.get_legend_handles_labels()
          lines_2, labels_2 = ax2.get_legend_handles_labels()
          ax1.legend(lines_1 + lines_2, labels_1 + labels_2, fontsize=11, loc='lower right')
          
          plt.title(f'Hydrogen/Air φ={Phi}, T₀={T} K\nH Evolution & Temperature Rise (H2O2.yaml Mech.,P={P/1e5:.0f} bar)', 
                    fontsize=13, fontweight='bold')
          
          plt.tight_layout()
          plt.show()      
          
         else:
              #plt.plot(t_time, T_temp, color='lightgray', linestyle='--',
                        #label=f'T₀={T} K (no ignition)')
              # OH on left y-axis (log scale)
              color_oh = 'tab:blue'
              ax1.plot(states.t * 1e3, states('H').Y * 100, color=color_oh,linestyle='--', linewidth=2.5, label='OH (wt%),τ= No ignition')
              ax1.set_xlabel('Time (ms)', fontsize=12, fontweight='bold')
              ax1.set_ylabel('H Mass Fraction (wt%)', fontsize=12, fontweight='bold', color=color_oh,)
              ax1.set_ylim(1e-30,1e2)
              ax1.tick_params(axis='y', labelcolor=color_oh)
              ax1.set_yscale('log')
              ax1.grid(True, alpha=0.3, linestyle=':')
                
             # Temperature on right y-axis
             
              ax2 = ax1.twinx()
              color_T = 'tab:red'
              ax2.plot(states.t * 1e3, states.T, color=color_T, linewidth=2.5, linestyle='--', label='Temperature (K)')
              ax2.set_ylabel('Temperature (K)', fontsize=12, fontweight='bold', color=color_T)
              ax2.set_ylim(700,3500)
              ax2.tick_params(axis='y', labelcolor=color_T)
              # ax2.axvline(tau * 1e3, color='k', linestyle='--', alpha=0.7, label='τ_ign = No Ignition ')
              # Combined title and legend
              lines_1, labels_1 = ax1.get_legend_handles_labels()
              lines_2, labels_2 = ax2.get_legend_handles_labels()
              ax1.legend(lines_1 + lines_2, labels_1 + labels_2, fontsize=11, loc='upper right')
              
              plt.title(f'Hydrogen/Air φ={Phi}, T₀={T} K\nH Evolution & Temperature Rise (H2O2 Mech.,P={P/1e5:.0f} bar)', 
                        fontsize=13, fontweight='bold')
              
              plt.tight_layout()
              plt.show()

# # --- Hydrogen Ignition Delay: one plot per pressure ---
colors = ['#D32F2F', '#1976D2', '#388E3C']
markers = ['s', 'o', '^']

for k, P in enumerate(P_list_H2):
    fig, ax = plt.subplots(figsize=(10, 7))

    for j, Phi in enumerate(Phi_list_H2):
        x = 1000 / T_list_H2
        y_raw = ignition_delays_H2[j, k, :] * 1e3
        y_abs = np.abs(y_raw)
        ign = y_raw >= 0

        # full dashed line through ALL points (ignited + non-ignited)
        # ax.plot(x, y_abs, linestyle='--', linewidth=1.5, color=colors[j], alpha=0.5)
        # solid line + markers only where ignition actually occurred
        ax.plot(x[ign], y_abs[ign],
                marker=markers[j], linewidth=2.5, color=colors[j],
                markersize=8, linestyle='-', alpha=0.9,
                label=f'H2 φ={Phi}')

    ax.set_ylabel('Ignition Delay τ (ms)', fontsize=13, fontweight='bold')
    ax.set_xlabel('1000/T (K⁻¹)', fontsize=13, fontweight='bold')
    ax.set_yscale('log')
    ax.grid(True, alpha=0.3, linestyle=':')

    # Fixed bottom x-axis ticks at exact 1000/T values, 2 decimal places
    x_vals = 1000 / T_list_H2_new
    ax.set_xticks(x_vals)
    ax.set_xticklabels([f'{v:.2f}' for v in x_vals], rotation=45, ha='right')
    ax.set_xlim(x_vals.min(), x_vals.max())
    ax.minorticks_off()

    # Top twin axis: Temperature ticks aligned exactly with bottom ticks
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xticks(1000 / T_list_H2_new)
    ax2.set_xticklabels(T_list_H2_new)
    ax2.set_xlabel('Temperature (K)', fontsize=13)
    ax2.minorticks_off()

    plt.title(f'Hydrogen Ignition Delay — P = {P/1e5:.0f} bar (OH criterion)\n H2O2 Mech.',
              fontsize=14, fontweight='bold', pad=20)
    ax.legend(fontsize=11, framealpha=0.95, loc='upper right')
    plt.tight_layout()
    plt.show() 
                             
    np.save('ignition_delays_H2.npy', ignition_delays_H2)
    np.save('T_list_H2.npy', T_list_H2)