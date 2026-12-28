# Intro

Welcome to the Turbine tenkara implementation!


# Code Structure

```
turbine_design/
├── analysis/
│   ├── kacker_okapuu.py
│   ├── losses.py
│   ├── nondimensionals.py
│   ├── stage_analysis.py
│   └── stage_analysis_plots.py
├── classes/
│   ├── __init__.py
│   ├── BladeGeometry.py
│   ├── Nozzle.py
│   ├── Rotor.py
│   ├── Stage.py
│   └── Stator.py
├── gas/
│   ├── __init__.py
│   ├── gas_dynamics.py
│   └── isentropic_relations.py
├── __init__.py
└── types.py
```

# Setup Guide

First install miniconda from the [official  source](https://www.anaconda.com/download?installer=miniconda) and make sure to add conda to path. Then, go ahead and run setup.ps1 if on windows in PowerShell or setup.sh on linux. If you get an error on windows, try running `Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser` first then try again. 

Then you can run `conda activate turbopump` to activate the environment and run whatever python scripts you want without disturbing your global python installs or messing with venv setups inside the repository, and you can easily use the environment for other things. 

Optionally, for trying the gpu accelerated cfd adn other random stuff, got to [Pytorch](https://pytorch.org/get-started/locally/) and install one of the Cuda compute platform enabled torch installations. 


# Loss Modeling

## Starting with K&O loss and copying my writeup for the ME 533 Project:


\subsubsection{Kacker-Okapuu Losses} \label{sec:K&O}

The Kacker-Okapuu (K\&O) empirical loss correlations allow for improved prediction of the losses in the turbine stage, estimating profile losses ($Y_P$), leading edge shock losses ($Y_{shock}$), tip clearance losses ($Y_{TC}$), trailing edge thickness losses ($Y_{TE}$), and secondary losses ($Y_S$) \cite{K&O}. The correlation builds on the results from the Ainey \& Mathieson and Dunham \& Came (AMDC), adding improvements to account for Reynolds number corrections on the profile loss estimates alongside the estimated losses to leading edge shocks. The loss model ultimately predicts the drop in stagnation pressure across the stator ($Y_N$) and rotor relative frame ($Y_R$) normalized by the dynamic exit pressure. 

$$
    Y_{N} = \frac{P_{t1}-P_{t2}}{P_{t2}-P_2},Y_R=\frac{P_{t2R}-P_{t3R}}{P_{t3R}-P_3}
$$

The K\&O loss model is thus formulated as a sum of the individual loss contributions to each of these effects, except for the shock and profile losses, where the shock losses are instead included into the profile losses and a Reynolds correction factor is applied to the entire profile loss term.

$$
    \begin{aligned}
        Y &= \chi_{Re}Y_P+Y_S+Y_{TC}+Y_{TE} \\
        Y_P &= 0.914\left( \frac{2}{3}K_P\chi_{i} Y_{P(AMDC)} +Y_{shock} \right)
    \end{aligned}
$$

The K\&O loss formulation for profile loss uses an interpolation of the AMDC profile loss terms for the cases where the inlet blade metal angle $\beta_1=0^{\circ}$ and when it equals the exit gas angle. Ainley and Mathieson (A\&M) provide correlations to estimate these profile losses ($Y_{P(\beta_1=0)}$ and $Y_{P(\beta_1=\alpha_2)}$).

$$
     Y_{P(AMDC)} = Y_{P(\beta_1=0)} + \left(\frac{\beta_1}{\alpha_{2}}\right)^2 \left[ Y_{P(\beta_1=\alpha_2)} -Y_{P(\beta_1=0)} \right] \times \left(\frac{t_{\max}/c}{0.2}\right)^{ \beta_1/\alpha_2} 
$$

The subsequent Reynolds corrections are defined parametrically (to account for the assumption that the profile loss coefficient $Y_P$ is calculated at a reference Reynolds number of $2\times10^5$). The Reynolds number definition used is based on true chord and cascade exit conditions ($\frac{\rho v_{exit} c}{\mu_{exit}}$).

$$
    \begin{aligned}
        \chi_{Re}= \begin{cases} \left(\dfrac{Re}{2\times10^5}\right)^{-0.4}, & Re\leq 2\times10^5 \\
1, &2\times10^5<Re<10^6 \\
 \left(\dfrac{Re}{10^6}\right)^{-0.2}, &Re\geq10^6. \end{cases}
    \end{aligned}
$$

The correction $K_P=1-K_2(1-K_1)$ accounts for the combined effects of the exit Mach number and the channel acceleration (expressed as correlation constants $K_1$ and $K_2$, both of which are functions of inlet and outlet Mach numbers). The secondary loss correlation in the K\&O model adds Mach number corrections (through $K_P$) and additional aspect ratio corrections (through $K_3$) to the correlation from A\&M, which is primarily dependent on the aspect ratio ($h/c$), pitch to chord ratio ($s/c$), and the flow angles and turning. 

$$
    \begin{aligned}
        Y_s &= 1.2Y_{s,AMDC}K_s \\
        Y_{s,AMDC} &= 0.0334 f_{AR} \left( \frac{\cos \alpha_2}{\cos \beta_1}\right) \left( \frac{C_l}{s/c}\right)^2 \frac{\cos^2\alpha_2}{\cos^3\alpha_m} \\
        \alpha_m &= \tan^{-1} \left[ \frac{1}{2} (\tan \alpha_1 - \tan \alpha_2\right] \\
        \frac{C_l}{s/c} &= 2(\tan \alpha_1 + \tan \alpha_2) \cos \alpha_m \\
        f_{AR} &= \begin{cases}
            \frac{1-0.25\sqrt{2-h/c}}{h/c}, &h/c \leq 2 \\
            \frac{1}{h/c}, &h/c > 2
        \end{cases} \\
        K_S &= 1 - K_3(1-K_P)
    \end{aligned}
$$

The secondary loss coefficient uses geometric relations for $C_l$ and $s/c$, and the lift coefficient or loading equations are derived from the incompressible flow case although based on how it is used in the original paper as well as in implementations from NASA, it appears that the geometric relation is still used for the correlation in compressible flows. The aspect ratio correction $K_3$ is found via correlations, although it is dependant on the aspect ratio with respect to axial chord rather than true chord ($h/b_x$). 

The trailing edge thickness losses are estimated using an experimental correlation for an energy coefficient $\Delta \phi^2_{TE}$ that represents losses that arise from the trailing edge blockage, with two correlations used for axial entry nozzles and impulse blading to approximate the effects of the different boundary layer thicknesses of the two profiles at the trailing edge. The energy coefficient is correlated as a function of the trailing edge thickness to throat area and uses a similar interpolation as $Y_{P,(AMDC)}$, and is then converted from a kinetic energy loss coefficient to a pressure loss coefficient. 

$$
    \begin{aligned}
        \Delta \phi^2_{TE} &= \Delta \phi^2_{TET,(\beta_1=0)} + \left(\frac{\beta_1}{\alpha_{2}}\right)^2 \left[ \Delta \phi^2_{TET,(\beta_1=\alpha_2)} - \Delta \phi^2_{TET,(\beta_1=0)}\right] \\
        Y_{TE} &= \frac{ \left[ 1+\dfrac{\gamma-1}{2}M_{\mathrm{out}}^2 \left(\dfrac{1}{1-\Delta \phi^2_{TE}}-1\right) \right]^{-\gamma/(\gamma-1)} -1 }{ 1-\left(1+\dfrac{\gamma-1}{2}M_{\mathrm{out}}^2\right)^{-\gamma/(\gamma-1)} }
    \end{aligned}
$$

One limitation of the K\&O loss model is that the variation in the loss due to trailing edge thickness with respect to Mach number is not well documented, and it is assumed that for supersonic exit velocities, the increase in the profile loss will account for the trailing edge losses. Finally, for tip clearance losses, the K\&O model only provides a direct correlation for $Y_{TC}$ in the cases of shrouded turbines as a function of the number of seals, however for an HPT, they are commonly unshrouded and this was what was chosen for this design. Thus, the alternative method provided by the K\&O correlation is used in which, for unshrouded turbines, the effect of the tip clearance is provided as a reduction in total-total efficiency points, and iteration is used to calculate a trailing edge loss coefficient $Y_{TC}$ that creates this drop. 

To implement the loss model within the meanline evaluation, an airfoil profile (which may be an initial guess in the case of the sweeps and convergence iterations) is used for the vane and blade profiles (fed into the stage evaluation) which have assumed inlet and outlet flow angles and hub and tip radii. This is to provide initial values for the mean radius, hub to tip radius ratio, and airfoil metal angles for the loss iteration. From there, first the stator loss iteration is run for the specified profile, starting with an initial assumed value of total pressure loss and solving for the resulting exit flow conditions from the stator. Subsequently, the new exit Reynolds number is computed using the gas properties, and the flow angles, Mach numbers and pressures are computed to be passed into the loss calculation. The K\&O loss correlations then provide an updated estimate of $Y_N$ for the stator, which is used to update the initial estimate for loss with a relaxation factor applied to improve the numerical stability of the fixed point iteration. A similar process is applied for the rotor loss convergence, however for unshrouded rotors the K\&O loss model does not have a closed form for the tip clearance losses $Y_{TC}$, instead providing an empirical correlation for the reduction in total-total efficiency based on the tip clearance, tip to mean radius ratio, and zero clearance total-total efficiency $\eta_{tt,0}$. 

$$
    \frac{\Delta \eta_{tt}}{\eta_{tt,0}} = 0.93 \times \frac{\Delta k}{h \cos\alpha_2} \times \frac{r_{tip}}{r_{mean}}
$$

To account for this, an initial loss iteration is first performed assuming no tip clearance losses with an initial guess of $Y_{R,0}$, evaluating the rotor exit conditions and re-evaluating the loss model until the pressure loss coefficient (without $Y_{TC}$) converges to get an estimate of $\eta_{tt,0}$. The new efficiency $\eta_{tt}$ is then calculated by subtracting the predicted efficiency drop due to tip clearance using Equation \ref{eqn:tip_clearance_eff}. An initial guess for the tip clearance pressure loss $Y_{TC}$ is made and added to the zero clearance rotor loss coefficient $Y_{R,0}$ giving an initial guess for total rotor loss coefficient $Y_R$. From here, another fixed point iteration is performed adjusting $Y_R$ until efficiency result converges to the predicted efficiency $\eta_{tt}$, and the value of $Y_{TC}$ is found by subtracting the K\&O loss prediction $Y_{R,0}'$ (recalculated with the iteration) from the total loss coefficient. 


