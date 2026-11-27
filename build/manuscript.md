## Abstract

A thrombus that starts on an injured arterial wall is governed by two clocks. The heartbeat sets the shear the wall feels about once a second; the coagulation cascade needs tens of seconds to minutes to commit. Detailed spatio-temporal models, such as that of Leiderman and Fogelson, resolve the chemistry well but are far too costly to run over a pulsatile vessel for the hundreds of cases that sensitivity or inverse studies demand. We develop a reduced-order model of a compliant arterial segment that keeps the parts of that chemistry which decide whether, where and how fast a clot forms. Cross-sectional averaging of the three-dimensional balance laws with an anisotropic Brinkman resistance yields a pulse-wave model in which lumen and clot act as parallel hydraulic paths. The coagulation network is solved in a thin reaction layer at the wall, which exchanges with the flowing core at a Lévêque rate proportional to the cube root of the wall shear rate. The thrombus is a Cahn–Hilliard occupancy field with autocatalytic growth and shear-driven erosion. Four results follow. (i) A thrombotic reproduction number $\mathcal{R}_T$ gives the tissue-factor threshold and the lag to thrombin generation in closed form; it classified all 42 full simulations correctly and predicted lag times with a median error of {{lag_err}}%. (ii) A growth–erosion balance, written in terms of an erosion number and a shear-activation number, predicts the plateau occupancy of the thrombus to within {{plat_err}} and locates the boundary between mural and occluding thrombi. (iii) A single blockage number collapses the fall in mean outflow of {{n_coll}} simulations onto one curve, with a largest deviation of {{coll_err}}%. (iv) The pulsatile part of the flow is the more sensitive signature of a thrombus: after 30 min of growth the mean outflow has fallen by {{dQmean}}%, its peak-to-trough amplitude by {{dQpp}}%. The model is verified against an exact solution, linear wave theory, grid refinement and a discrete energy balance.

**Keywords:** thrombosis; coagulation under flow; pulse-wave haemodynamics; Lévêque mass transfer; Cahn–Hilliard equation; reproduction number; dimensionless regime map; reduced-order model

# Nomenclature

**Table 1.** Principal symbols. Concentrations are in nM; a superscript $w$ denotes the near-wall reaction layer and its absence the flowing core.

| Symbol | Meaning | Units |
|:------------|:----------------------------------------------------|:-----------|
| $x$, $t$, $\tau$ | axial position; fast (physical) time; slow time of thrombus growth, $\tau=\Lambda t$ | m, s, s |
| $A$, $Q$, $p$, $u$ | lumen area; volume flow rate; transmural pressure; mean velocity $Q/A$ | m$^2$, m$^3$ s$^{-1}$, Pa, m s$^{-1}$ |
| $\phi$ | thrombus occupancy: fraction of the cross-section filled by clot | – |
| $G$, $G_l$, $G_c$ | hydraulic conductance per unit length: total, open lumen, clot | m$^4$ Pa$^{-1}$ s$^{-1}$ |
| $\dot\gamma_w$, $\tau_w$ | wall shear rate and wall shear stress in the open lumen | s$^{-1}$, Pa |
| $\kappa_\parallel$ | permeability of the clot along the vessel axis | m$^2$ |
| $e_{10}$, $e_5$, $e_2$ | factor Xa, membrane-bound factor Va, thrombin | nM |
| $a$ | fraction of platelets that are activated | – |
| TF | surface density of tissue factor on the injured wall | fmol cm$^{-2}$ |
| $h$, $k_m$, $w_E$ | thickness of the reaction layer; Lévêque mass-transfer coefficient; exchange rate $k_m/h$ | m, m s$^{-1}$, s$^{-1}$ |
| $\mathcal{R}_T$ | thrombotic reproduction number (Proposition 3) | – |
| $\mathrm{TF}^{*}$, $\tau_{\mathrm{lag}}$ | threshold tissue factor; lag to 1 nM thrombin | fmol cm$^{-2}$, s |
| $k_g$, $k_e$, $\tau_e$ | thrombus growth rate; erosion rate; erosion threshold stress | s$^{-1}$, s$^{-1}$, Pa |
| $k_s$, $k_{\mathrm{pla}}$ | rate of shear-induced and of thrombin-induced platelet activation | s$^{-1}$ |
| $\mathrm{Er}$, $\mathrm{Sa}$, $\mathrm{S}_0$ | erosion number $k_e/k_g$; shear-activation number $k_s/k_{\mathrm{pla}}$; shear-stress number $\tau_{w,0}/\tau_e$ | – |
| $\phi^{*}$ | plateau occupancy predicted by the growth–erosion balance | – |
| $\mathcal{B}$, $\mathcal{B}_1$ | blockage numbers for the mean flow and for its first harmonic | – |
| $R_s$, $\Delta R$ | hydraulic resistance of the segment; increase caused by the thrombus | Pa s m$^{-3}$ |
| $R_1$, $R_2$, $C$ | Windkessel characteristic resistance, distal resistance, compliance | Pa s m$^{-3}$, m$^3$ Pa$^{-1}$ |
| $T_c$, $\bar p$, $\Delta p$ | cardiac period; mean and pulse inlet pressure | s, Pa |
| $\Lambda$ | acceleration factor of the slow time | – |

# 1. Introduction

Arterial thrombi form where the vessel wall has become thrombogenic and where the local flow both delivers and removes the agents of coagulation. The interplay spans very different time scales. A pressure pulse crosses a peripheral arterial segment in tens of milliseconds and returns every second; procoagulant enzymes made at the injury are swept past it within a fraction of a second; the cascade itself needs tens of seconds to minutes to amplify; and the thrombus accumulates over minutes. The coupling also runs both ways. A growing thrombus narrows the lumen, raises the wall shear stress, lengthens the residence time of procoagulant species and, once it is large enough, alters the pressure and flow that reach the downstream circulation [@FN2015; @GG2024].

Continuum models of this coupling have a long history. Kuharsky and Fogelson confined the coagulation reactions to a thin zone above a small injury, let the flow enter only through a shear-dependent mass-transfer coefficient, and found that thrombin production switches on sharply above a threshold density of tissue factor (TF) [@KF2001]. Fogelson and Tania then showed that dilution by the flow can inhibit coagulation more strongly than the plasma inhibitors do [@FT2005]. Leiderman and Fogelson built on both to formulate the first spatio-temporal model that couples detailed coagulation biochemistry, four classes of platelets and a Brinkman description of the growing platelet mass to the flow [@LF2011]. Their model is the biochemical foundation of the present work. It has since been subjected to sensitivity analysis [@Link2018], used to identify factor V as a modifier of thrombin generation under flow [@Link2020], and complemented by continuum models of shear-dependent growth [@Rez2022], of thrombus breakdown at high shear [@Wang2024] and of mechanically induced aggregation [@Cardillo2025]. Diffuse-interface descriptions have also been coupled to the flow in three dimensions [@Zheng2020]. Measurements of clot permeability, which decides how much blood passes through a thrombus rather than around it, span several decades [@Wufsus2013; @Bershadsky2024; @Landi2024]. We therefore do not claim that the coupling of flow, platelets, coagulation and growth is new, nor that a Brinkman resistance is a new way to represent a porous clot.

What is still missing is a model that is faithful to both the coagulation chemistry and the pulsatile haemodynamics of a finite vessel segment, transparent enough to be analysed, and cheap enough to be run hundreds of times in a sensitivity or inverse study. Three-dimensional thrombosis models resolve the near-wall chemistry well, but they are expensive and are usually driven by steady or prescribed periodic flow on short domains. One-dimensional pulse-wave models are inexpensive and capture wave transmission, reflection and peripheral impedance [@Form2003; @Alastruey2012; @KimTithof2025], and they are increasingly built into image-based platforms [@Chen2024], yet they seldom carry a coagulation network or an evolving thrombus. Reduced coagulation models embedded in flow solvers have shown that pulsatility can change predicted growth relative to an averaged flow [@Aksenov2023], which is exactly the kind of effect a reduced model must be able to resolve. A second gap is interpretive. Simulation studies of thrombosis tend to report outcomes as functions of individual rate constants, which makes it hard to see which combinations of parameters actually decide whether a clot forms, how large it becomes, and how much it obstructs the flow.

This paper addresses both gaps. It is the first of a series: here we construct, analyse and verify the forward model; a companion paper will treat stochastic versions of the reduced equations and the difficulty of learning such oscillatory reaction–transport systems with physics-informed neural networks, building on applications to arterial haemodynamics [@Kissas2020], thrombus material properties [@Yin2021] and cuffless blood pressure [@Sel2023]. No patient data and no neural networks are used here, and none of the results should be read as a clinical prediction.

Our contributions are as follows.

1. *A reduced haemodynamic model derived from three dimensions.* Cross-sectional averaging of the balance laws with a tensorial Brinkman resistance, in the manner developed by Yarin for liquid jets and fibres [@Yarin1993; @Yarin2014; @Yarin2017], gives a pulse-wave model in which only the axial permeability of an anisotropic thrombus survives, and in which lumen and clot act as parallel hydraulic paths whose conductances add.
2. *A two-layer reduction of the Leiderman–Fogelson chemistry.* A flowing lumen core exchanges with a thin near-wall reaction layer through a Lévêque mass-transfer coefficient [@Leveque1928; @Deen2012], and a minimal reaction network with the catalytic constants of [@LF2011] runs in the layer. The flow therefore reaches the chemistry exactly where Kuharsky and Fogelson placed it [@KF2001], through a shear-dependent dilution rate, but now along a pulsatile vessel.
3. *A thrombus with a front.* The thrombus is a cross-sectional occupancy obeying a Cahn–Hilliard equation [@CH1958; @Gurtin1996; @Miranville2019] with autocatalytic growth and shear-driven erosion.
4. *Mathematical structure.* On a finite segment with a physiological inlet pressure and a three-element Windkessel outlet [@West2009], we prove an energy balance that separates boundary power from viscous and clot dissipation, an invariant region for the biochemical fields, and an averaged slow system in which thrombus and factor Va evolve together.
5. *An ignition criterion.* Amplification at the wall occurs if and only if a thrombotic reproduction number, defined as in the next-generation theory of epidemiology [@DHM1990; @vdDW2002], exceeds one. This gives the TF threshold and the lag to thrombin generation in closed form, and a Jensen inequality shows that, at equal mean shear, pulsatility lowers the threshold. Threshold analyses of coagulation feedbacks go back to Beltrami and Jesty [@BJ1995]; what is new is the reproduction-number structure, its coupling to the Lévêque shear dependence and to pulsatile flow, and its test against the full model.
6. *A dimensionless picture of the outcome.* We identify three groups that organise the simulations: an erosion number and a shear-activation number, which together fix the plateau occupancy of the thrombus through a growth–erosion balance and separate mural from occluding thrombi, and a blockage number, which on its own predicts how much the mean and pulsatile flow fall.

Section 2 derives the haemodynamic model and Section 3 the reduced biochemistry and the thrombus field. Section 4 sets out the boundary conditions, the dimensionless groups and the mathematical structure, including the ignition criterion and the growth–erosion balance. Section 5 describes the numerical method. Section 6 reports verification and results, Section 7 discusses them, and Section 8 concludes. Derivations and proofs are in the Appendices.

# 2. Tensorial formulation and quasi-one-dimensional reduction

## 2.1 Three-dimensional balance laws

We consider blood in a compliant, axisymmetric vessel segment $0<x<L$ whose wall lies at $r=R(x,t)$. Blood is treated as an incompressible Newtonian fluid of density $\rho$ and dynamic viscosity $\mu$. The shear-thinning of blood is neglected at the shear rates considered here, which are of order $10^{2}$–$10^{4}$ s$^{-1}$. Thrombus material occupies part of the lumen and is described locally by a solid volume fraction $\phi_v(\mathbf{x},t)\in[0,1]$. Following the Brinkman description of a porous clot [@FN2015; @LF2011], the mass and momentum balances read, in index notation with summation over repeated indices,

$$\partial_i v_i = 0,$$ EQN{eq:mass3}

$$\rho\left(\partial_t v_i + v_j\,\partial_j v_i\right) = \partial_j \sigma_{ij} - \mu\,\phi_v\,\left(\mathsf{K}^{-1}\right)_{ij} v_j ,$$ EQN{eq:mom3}

with the Cauchy stress

$$\sigma_{ij} = -p\,\delta_{ij} + 2\mu D_{ij},\qquad D_{ij} = \tfrac{1}{2}\left(\partial_i v_j + \partial_j v_i\right).$$ EQN{eq:stress}

The permeability tensor $\mathsf{K}$ of the thrombus is taken to be transversely isotropic about a unit director $\mathbf{n}$ that represents the mean orientation of fibrin fibres, which align with the flow during formation:

$$\mathsf{K} = \kappa_{\parallel}\,\mathbf{n}\otimes\mathbf{n} + \kappa_{\perp}\left(\mathbf{I}-\mathbf{n}\otimes\mathbf{n}\right),\qquad \mathsf{K}^{-1} = \frac{\mathbf{n}\otimes\mathbf{n}}{\kappa_{\parallel}} + \frac{\mathbf{I}-\mathbf{n}\otimes\mathbf{n}}{\kappa_{\perp}}.$$ EQN{eq:perm}

The director is prescribed, $\mathbf{n}=\mathbf{e}_x$, rather than evolved; fibre orientation is treated as a property of the formed thrombus. On the wall the velocity satisfies no-slip and the kinematic condition $\mathbf{v}=\partial_t R\,\mathbf{e}_r$ at $r=R$. Leiderman and Fogelson used the isotropic special case $\mathsf{K}^{-1}=\alpha(\phi_B)\,\mathbf{I}$ with $\alpha(\phi_B)=\alpha_{\max}\phi_B^{2}/(\phi_{B0}^{2}+\phi_B^{2})$ [@LF2011].

## 2.2 Cross-sectional averaging

The reduction exploits the long-wave ratio $\epsilon_w=R_0/\lambda\ll1$, where $\lambda=c_0T_c$ is the pulse wavelength, $c_0$ the wave speed and $T_c$ the cardiac period; for the femoral-scale segment considered here $\epsilon_w\approx3\times10^{-4}$. The procedure is the one Yarin used to obtain the quasi-one-dimensional equations of thin jets and fibres [@Yarin1993; @Yarin2014]: the balance laws are integrated over the moving cross-section $S(x,t)$, the Leibniz rule is used to exchange integration and differentiation, and the boundary terms are evaluated with the kinematic condition. Define the area $A=\pi R^{2}$, the flow rate $Q=\int_S v_x\,\mathrm{d}S$ and the mean velocity $u=Q/A$, and assume an axisymmetric profile $v_x=u\,\frac{\zeta+2}{\zeta}\left[1-(r/R)^{\zeta}\right]$ with pressure uniform over the cross-section at leading order in $\epsilon_w$. Appendix A then shows that

$$\partial_t A + \partial_x Q = 0,$$ EQN{eq:mass1}

$$\partial_t Q + \partial_x\!\left(\alpha\,\frac{Q^{2}}{A}\right) + \frac{A}{\rho}\,\partial_x p = -\frac{A}{\rho}\,\frac{Q}{G(A,\phi)},$$ EQN{eq:mom1}

where $\alpha=(\zeta+2)/(\zeta+1)$ is the momentum-flux coefficient and $G$ is the hydraulic conductance per unit length. We use $\alpha=1$ in the convective term, as is common in pulse-wave modelling [@Form2003; @Alastruey2012], while retaining $\zeta=9$ in the wall friction; the inconsistency is small for the weakly nonlinear flows considered and makes the characteristic variables of Section 4 exact.

Two results of the averaging deserve emphasis. First, because $\mathbf{n}=\mathbf{e}_x$, the only component of $\mathsf{K}^{-1}$ that survives the axial projection at leading order is $(\mathsf{K}^{-1})_{xx}=1/\kappa_{\parallel}$. The transverse permeability $\kappa_{\perp}$ multiplies the radial velocity, which is $O(\epsilon_w)$ relative to the axial velocity, so the reduced momentum balance cannot identify $\kappa_{\perp}$. Second, when the thrombus is a mural deposit occupying a fraction $\phi$ of the cross-section, so that the open lumen has area $A_l=(1-\phi)A$, the lumen and the porous clot are parallel paths under a common axial pressure gradient. Their conductances add:

$$G(A,\phi) = G_l + G_c,\qquad G_l = \frac{(1-\phi)^{2}A^{2}}{K_R\,\mu},\qquad G_c = \frac{\kappa_{\parallel}\,\phi\,A}{\mu},\qquad K_R = 2\pi(\zeta+2),$$ EQN{eq:G}

and the flow divides as $q_l=QG_l/G$ through the lumen and $q_c=QG_c/G$ through the clot. For $\phi=0$ the right-hand side of ([@eq:mom1]) reduces exactly to the familiar friction term $-K_R\nu Q/A$ with $\nu=\mu/\rho$, so the thrombus model introduces no change in the healthy vessel. As $\phi\to1$ the lumen conductance vanishes and the residual flow is carried by the clot, with $G\to\kappa_{\parallel}A/\mu$; the hydraulic resistance therefore remains finite at full occlusion, its value set by the permeability. The wall shear rate in the open lumen is

$$\dot\gamma_w = \frac{(\zeta+2)\,|q_l|}{A_l\,r_l},\qquad r_l=\sqrt{A_l/\pi},\qquad \tau_w=\mu\,\dot\gamma_w .$$ EQN{eq:shear}

The parallel-path closure ([@eq:G]) is constitutive. It assumes that the lumen behaves locally as a vessel of area $A_l$ and that the flow through the clot is Darcian, and it is the only place where thrombus geometry enters the haemodynamics. Bernoulli-type losses at an abrupt stenosis are not included, so the model underestimates the pressure drop across a short, severe narrowing; Section 7 returns to this limitation.

## 2.3 Tube law and wall energy

The wall is linearly elastic and thin, with Young's modulus $E$ and thickness $h_w$. Neglecting wall inertia and viscoelasticity, the transmural pressure satisfies [@Form2003; @Alastruey2012]

$$p(A) = p_0 + \frac{\beta}{A_0}\left(\sqrt{A}-\sqrt{A_0}\right),\qquad \beta = \tfrac{4}{3}\sqrt{\pi}\,E\,h_w,$$ EQN{eq:tube}

where $A_0$ is the area at the reference pressure $p_0$. The elastic energy stored per unit length is

$$\Pi(A) = \int_{A_0}^{A}\left[p(a)-p_0\right]\mathrm{d}a = \frac{\beta}{A_0}\left[\tfrac{2}{3}\left(A^{3/2}-A_0^{3/2}\right) - \sqrt{A_0}\,(A-A_0)\right] \ge 0,$$ EQN{eq:Pi}

which is convex in $A$. With ([@eq:tube]), the system ([@eq:mass1])–([@eq:mom1]) is strictly hyperbolic with characteristic speeds $\lambda_{\pm}=u\pm c$, $c(A)=\sqrt{\beta/(2\rho A_0)}\,A^{1/4}$, and Riemann variables $W_{\pm}=u\pm4c$ that satisfy

$$\frac{\mathrm{d}W_{\pm}}{\mathrm{d}t} = -\frac{Q}{\rho\,G(A,\phi)}\quad\text{along}\quad \frac{\mathrm{d}x}{\mathrm{d}t}=\lambda_{\pm}.$$ EQN{eq:riemann}

# 3. Coagulation biochemistry after Leiderman and Fogelson

## 3.1 The spatio-temporal system

In the model of Leiderman and Fogelson [@LF2011], each coagulation protein exists as a zymogen $z_i$ and an enzyme $e_i$, in the plasma, bound to the subendothelium, or bound to the membranes of activated platelets (superscript $m$). Fluid-phase species are advected, diffuse and react,

$$\partial_t c_i + \nabla\cdot\left(\mathbf{v}\,c_i - D_i\nabla c_i\right) = R_i(\mathbf{c},\mathbf{P}),$$ EQN{eq:LFspecies}

membrane-bound species obey $\partial_t c^{m}_j=R^{m}_j(\mathbf{c},\mathbf{P})$, and four platelet populations (mobile unactivated, mobile activated, platelet-bound and subendothelium-bound) are advected, activated by thrombin through $A_1(e_2)=k^{\mathrm{pla}}_{e_2}e_2/(e_2^{*}+e_2)$, adhere to the injured wall and cohere to bound platelets. The network comprises the TF:VIIa complex on the subendothelium; the activation of factors IX and X by TF:VIIa; the tenase (VIIIa:IXa) and prothrombinase (Va:Xa) complexes on activated platelets; the activation of factors V and VIII by thrombin and by Xa; the activation of prothrombin by prothrombinase; and inhibition by antithrombin (ATIII) and tissue factor pathway inhibitor (TFPI) [@LF2011; @KF2001]. With its binding-site balances, the full system contains more than forty coupled equations. Its rate constants and plasma concentrations are tabulated in [@LF2011] (Tables A1–A8 therein), and we use them throughout.

## 3.2 Two-layer reduction: lumen core and near-wall reaction layer

The coagulation reactions take place on surfaces: the injured subendothelium and the membranes of adhered and aggregated platelets. They are therefore confined to a layer whose thickness $h$ is of the order of one platelet diameter, which is three orders of magnitude smaller than the lumen radius. Averaging a species over the whole cross-section, as in a single-field reduction, would dilute the surface reactions over the lumen and lose the dependence of the dilution on the wall shear, which is the mechanism identified in [@KF2001; @FT2005]. We therefore split the open lumen into a core $S_c$ and a wall layer $S_w=\{r_l-h<r<r_l\}$ of area $P_l h$, where $P_l=2\pi r_l$ is the lumen perimeter, and average ([@eq:LFspecies]) separately over each.

Integrating over the core and using the Leibniz rule as in Section 2.2 gives, for a core concentration $c(x,t)$,

$$\partial_t(Ac) + \partial_x(Qc) = \partial_x\!\left(AD\,\partial_x c\right) + A\,R^{c}(c) + P_l\,k_m\left(c_w - c\right),$$ EQN{eq:core}

where $D$ is an effective axial dispersion coefficient and the last term is the diffusive flux from the layer, written with a mass-transfer coefficient $k_m$. Integrating over the layer gives, for the layer concentration $c_w(x,t)$,

$$\partial_t c_w + u_w\,\partial_x c_w = R^{w}(c_w;\phi,\chi) - \frac{k_m}{h}\left(c_w - c\right),\qquad u_w = \tfrac{1}{2}\,\dot\gamma_w\,h\,\operatorname{sgn}(q_l),$$ EQN{eq:layer}

where $u_w$ is the mean velocity of the linear shear profile across the layer. Near the wall the velocity is $\dot\gamma_w y$, and the concentration boundary layer over a reactive patch is of Lévêque type [@Leveque1928; @Deen2012]. Its mass-transfer coefficient, averaged over a patch of length $\ell_m$ (Appendix F), is

$$k_m(\dot\gamma_w;D_i) = 0.807\left(\frac{|\dot\gamma_w|\,D_i^{2}}{\ell_m}\right)^{1/3} + \frac{D_i}{\ell_m},$$ EQN{eq:leveque}

where the second term is a diffusive floor that keeps exchange finite as $\dot\gamma_w\to0$. We write $w_i=k_m(\dot\gamma_w;D_i)/h$ for the exchange rate of species $i$. The whole flow dependence of the chemistry is contained in ([@eq:leveque]): dilution scales as $|\dot\gamma_w|^{1/3}D_i^{2/3}$, so slowly diffusing species are retained more effectively. Because $\dot\gamma_w$ is computed from the lumen flow ([@eq:shear]), a growing thrombus raises the exchange rate on its own surface. Membrane-bound species do not exchange.

## 3.3 Minimal reaction network

A full linearisation of the Leiderman–Fogelson network about its initiation state shows that the thrombin–factor Va feedback loop carries almost all of the amplification (Section 4.5 and Appendix F). We therefore retain factor Xa ($e_{10}$), membrane-bound factor Va ($e_5$), thrombin ($e_2$) and the activated-platelet fraction $a$ in both layers, and hold the zymogens at their plasma values, which is the excess-substrate approximation. Each Michaelis–Menten activation then becomes linear in its enzyme with a coefficient $m_X=k^{cat}_X z^{\infty}/(K_X+z^{\infty})$; for the TF:VIIa step we keep the catalytic constant $k_{\mathrm{TF}}$ separate and write $m_{10}=z_{10}^{\infty}/(K_{10}+z_{10}^{\infty})$. Writing $\phi_+=\max(\phi,0)$, the reactive surface is $s=\chi(x)+\phi_+$, where $\chi\in[0,1]$ is a smoothed indicator of the injured region, and the available activated membrane is $m=\phi_0\chi+\phi_+$, where $\phi_0$ is the fraction of the injury covered by adhered platelets. The membrane availability is $\theta=m/(m+K_\theta)$. The fluxes are

$$J_{10} = k_{\mathrm{TF}}\,m_{10}\,e_7\,\chi,\qquad [\mathrm{PRO}] = \theta\,\frac{e_{5}\,e_{10}}{K_c+e_{10}},\qquad J_2 = m_{\mathrm{PRO}}\,[\mathrm{PRO}],$$ EQN{eq:fluxes}

$$J_5 = C_5\left(m_{5,2}\,e_2 + \theta\,m_{5,10}\,e_{10}\right),\qquad C_5 = \left(1-\frac{e_5}{S_5\,m}\right)_{\!+},$$ EQN{eq:J5}

where $e_7=\mathrm{TF}/h$ is the TF:VIIa concentration in the layer (1 fmol cm$^{-2}$ in a layer of 3 µm gives 3.3 nM), $K_c$ is the effective membrane binding constant of Xa, and $C_5$ limits Va to the available membrane sites, whose density at full packing is $S_5$. In the wall layer, ([@eq:layer]) becomes

$$\begin{aligned}
\partial_t e_{10}^{w} + u_w\,\partial_x e_{10}^{w} &= J_{10} - \left(k_{10,\mathrm{in}}+k_{\mathrm{TFPI}}\right)e_{10}^{w} - w_E\left(e_{10}^{w}-e_{10}\right),\\
\partial_t e_{2}^{w} + u_w\,\partial_x e_{2}^{w} &= J_{2} - k_{2,\mathrm{in}}\,e_{2}^{w} - w_E\left(e_{2}^{w}-e_{2}\right),\\
\partial_t a^{w} + u_w\,\partial_x a^{w} &= \mathcal{A}\left(1-a^{w}\right) - \left(k_d + k_{\mathrm{cap}}\,s\right)a^{w} - w_P\left(a^{w}-a\right),\\
\partial_\tau e_{5}^{w} &= J_5 - k_{5d}\,e_{5}^{w},
\end{aligned}$$ EQN{eq:wall}

with the platelet activation rate

$$\mathcal{A} = \frac{k_{\mathrm{pla}}\,e_2^{w}}{e_2^{*}+e_2^{w}} + k_s\,H\!\left(\frac{\dot\gamma_w}{\dot\gamma_c}\right),\qquad H(z)=\frac{z^{n}}{1+z^{n}}.$$ EQN{eq:act}

The first term is the thrombin activation of Leiderman and Fogelson [@LF2011]; the second represents shear-induced activation mediated by von Willebrand factor, which switches on at high shear [@Schneider2007; @Casa2015]. Platelets deactivate or are cleared at rate $k_d$ and are captured by reactive surfaces at rate $k_{\mathrm{cap}}s$. Factor Va is membrane-bound, so it is not advected or exchanged, and it evolves on the slow time $\tau$ introduced in Section 4.6. In the core, ([@eq:core]) applies to $a$, $e_{10}$ and $e_2$ with the plasma reactions $R^{c}_a=k_{\mathrm{pla}}e_2(1-a)/(e_2^{*}+e_2)-k_da$, $R^{c}_{10}=-(k_{10,\mathrm{in}}+k_{\mathrm{TFPI}})e_{10}$ and $R^{c}_2=-k_{2,\mathrm{in}}e_2$. The catalytic rate constants, Michaelis constants, plasma zymogen concentrations and platelet-activation constants are those of [@LF2011]. The first-order inhibition rates and the closure constants $K_c$, $K_\theta$, $\phi_0$, $S_5$ and $k_{5d}$ (activated protein C is not included in [@LF2011]) are effective constants of the reduced network, and the shear-activation parameters follow [@Casa2015]; all are listed with their sources in Table 3.

## 3.4 Thrombus occupancy as a Cahn–Hilliard field

The thrombus is represented by a cross-sectional occupancy $\phi(x,t)$, with $\phi=0$ for a clear lumen and $\phi=1$ for full occlusion. We wish the thrombus to have a front of finite width whose geometry is penalised energetically, so that small-scale roughness is smoothed and nearby deposits consolidate. A diffuse-interface description provides this naturally [@Zheng2020; @CH1958]. In three dimensions we take the free energy

$$\mathcal{F}[\phi] = \int_{\Omega}\left[W\,\psi(\phi) + \tfrac{1}{2}\,\Gamma_{ij}\,\partial_i\phi\,\partial_j\phi\right]\mathrm{d}V,\qquad \psi(\phi)=\phi^{2}(1-\phi)^{2},$$ EQN{eq:F}

with a symmetric positive-definite gradient-energy tensor $\Gamma_{ij}$, and postulate the microforce balance of Gurtin [@Gurtin1996] with a mobility tensor $M_{ij}$ and a source $S$:

$$\partial_\tau\phi = \partial_i\!\left(M_{ij}\,\partial_j\mu_\phi\right) + S,\qquad \mu_\phi = \frac{\delta\mathcal{F}}{\delta\phi} = W\psi'(\phi) - \partial_i\!\left(\Gamma_{ij}\,\partial_j\phi\right).$$ EQN{eq:CH3}

Here $\tau$ is the slow time on which the thrombus evolves. Averaging over the cross-section for an axisymmetric deposit, and retaining only axial variation, gives (Appendix A)

$$\partial_\tau\phi = \partial_x\!\left(M\,\partial_x\mu_\phi\right) + S,\qquad \mu_\phi = W\psi'(\phi) - \kappa_\phi\,\partial_{xx}\phi,$$ EQN{eq:CH1}

where $M=M_{xx}$ and $\kappa_\phi=\Gamma_{xx}$. As in the momentum balance, only the axial components of the material tensors survive the reduction. Equation ([@eq:CH1]) depends on $M$, $W$ and $\kappa_\phi$ only through the redistribution diffusivity $D_\phi=MW$ and the interfacial length $\ell=\sqrt{\kappa_\phi/W}$; the energy scale $W$ is therefore not identifiable from thrombus kinematics and we set $W=1$ Pa. Linearising ([@eq:CH1]) about a uniform state $\bar\phi$ gives growth rates $-D_\phi k^{2}\left[\psi''(\bar\phi)+\ell^{2}k^{2}\right]$, so states with $\psi''(\bar\phi)<0$, that is $0.211<\bar\phi<0.789$, are unstable to wavelengths longer than $2\pi\ell$ [@NovickCohen2008]. With $\ell=2$ mm this is comparable to the length of the injured region, so the phase field consolidates the deposit rather than breaking it into fine structure.

The source combines growth and erosion:

$$S = k_g\,a^{w}\,h(e_2^{w})\,s\,(1-\phi)_{+} - k_e\,\phi_{+}\left\langle\frac{\tau_w}{\tau_e}-1\right\rangle_{\!+},\qquad h(e_2)=\frac{e_2}{e_2+T_{50}},$$ EQN{eq:S}

where $\langle\cdot\rangle_+$ denotes the positive part. Growth requires activated platelets and thrombin at a reactive surface, in the spirit of the adhesion and cohesion terms of [@LF2011], and it saturates as the lumen closes. Erosion removes thrombus when the lumen wall shear stress exceeds a threshold $\tau_e$, in the spirit of the shear-triggered breakdown functions used in recent thrombosis models [@Wang2024]. Because the growth term is proportional to $s=\chi+\phi_+$, the thrombus is autocatalytic: existing thrombus is itself a site of further deposition and, through $\theta$, of prothrombinase assembly. This produces a pulled front whose speed scales as $2\sqrt{D_\phi r}$, where $r=k_g a^{w}h(e_2^{w})$ is the local growth rate, as for a Fisher–Kolmogorov–Petrovsky–Piskunov front [@vanSaarloos2003]; the front slows where thrombin decays downstream of the injury.

## 3.5 The coupled system and the status of each relation

Equations ([@eq:mass1])–([@eq:S]) form a closed system for the haemodynamic fields $(A,Q)$, the core fields $(a,e_{10},e_2)$, the layer fields $(a^{w},e_{10}^{w},e_2^{w},e_5^{w})$ and the thrombus field $\phi$. The haemodynamic, core and fast layer fields are integrated on the physical time $t$; $\phi$ and $e_5^{w}$ evolve on the slow time $\tau$. Table 2 separates the conservation laws, which are exact consequences of the three-dimensional balances under the stated averaging assumptions, from the constitutive relations, which are modelling choices. Table 3 lists every parameter with its units, baseline value and source. The haemodynamic parameters are representative of a femoral-scale artery; the catalytic constants are those of [@LF2011]; the growth, erosion and phase-field constants are illustrative values that produce thrombus growth over tens of minutes, and none is fitted to any individual.

**Table 2.** Status of the relations in the coupled model.

| Relation | Equation | Status |
|:-----------------------------|:------------|:--------------------------------------------|
| Mass conservation of blood | ([@eq:mass1]) | Conservation law (exact under averaging) |
| Axial momentum balance | ([@eq:mom1]) | Conservation law; velocity-profile and $\alpha=1$ assumptions |
| Parallel lumen–clot conductance | ([@eq:G]) | Constitutive (Poiseuille-type lumen, Darcy clot) |
| Wall shear rate | ([@eq:shear]) | Constitutive (profile-based) |
| Tube law | ([@eq:tube]) | Constitutive (thin linear-elastic wall) |
| Core and layer species balances | ([@eq:core]), ([@eq:layer]) | Conservation laws (two-layer averaging) |
| Core–layer exchange | ([@eq:leveque]) | Constitutive (Lévêque boundary layer) |
| Coagulation kinetics | ([@eq:fluxes])–([@eq:act]) | Leiderman–Fogelson rate laws, excess substrate |
| Thrombus free energy and mobility | ([@eq:F])–([@eq:CH1]) | Constitutive (diffuse interface) |
| Growth and erosion source | ([@eq:S]) | Constitutive, phenomenological |
| Windkessel outlet | ([@eq:wk]) | Constitutive (lumped distal circulation) |

{{TABLE2}}

# 4. Boundary conditions and mathematical structure

## 4.1 Finite segment and boundary conditions

The segment is driven at $x=0$ by a prescribed pressure

$$p(0,t) = p_{\mathrm{in}}(t) = \bar p + \Delta p\left[w(t/T_c) - \bar w\right],$$ EQN{eq:pin}

where $w$ is a smooth periodic shape with a systolic peak and a dicrotic shoulder, normalised to unit range, and $\bar w$ is its mean. Prescribing pressure rather than flow allows a growing thrombus to reduce the flow, which is the physically relevant feedback; prescribing the inflow would instead force the pressure upstream of an occlusion to rise without bound. The inlet area follows from ([@eq:tube]) and the inlet flow from the outgoing Riemann variable $W_-$, transported along its characteristic with the source in ([@eq:riemann]). At $x=L$ the segment is closed by a three-element Windkessel [@West2009],

$$p(L,t) - p_C(t) = R_1\,Q(L,t),\qquad C\,\frac{\mathrm{d}p_C}{\mathrm{d}t} = Q(L,t) - \frac{p_C - p_v}{R_2},$$ EQN{eq:wk}

with $R_1=\rho c_0/A_0$ equal to the characteristic impedance of the segment, so that waves leaving the segment are absorbed rather than reflected, and with $R_2$ and $C$ representing the distal resistance and compliance. The incoming variable $W_+$ closes ([@eq:wk]). For the core species, plasma values ($a=a_{\mathrm{in}}$, $e_{10}=e_2=0$) are imposed wherever blood enters the domain, and zero-gradient conditions wherever it leaves; the layer equations are first-order in $x$ and take upwind values; for the thrombus field, no-flux conditions $\partial_x\phi=\partial_x\mu_\phi=0$ are imposed at both ends.

## 4.2 Dimensionless groups and what each one controls

Scaling $x$ by $L$, $t$ by $T_c$, $A$ by $A_0$, $Q$ by the mean flow $\bar Q$ and pressure perturbations by $\rho c_0\bar Q/A_0$ brings out the groups listed in Table 4. They fall into three families, and it helps to keep them apart.

*Scale separation.* The first family fixes the numerical method rather than the outcome. The pulse wavelength is fifty times the segment length, so the segment is acoustically short; the core passes the injured region in about {{transit}} s; the reaction layer exchanges with the core in about {{wE_inv}} s; factor Va accumulates over $1/k_{5d}=200$ s; and the thrombus needs at least $1/(k_gT_c)=20$ cardiac cycles, and in practice hundreds, to grow. These separations justify the averaged slow system of Section 4.6.

*Ignition.* Whether thrombin is generated at all is decided by the reproduction number $\mathcal{R}_T$ of Proposition 3 below. It compares the rate at which the thrombin–Va loop regenerates itself with the rate at which inhibition and washout remove it, and it contains the flow only through the Lévêque exchange rate $w_E\propto|\dot\gamma_w|^{1/3}$.

*Thrombus size and its hydraulic effect.* Once a thrombus grows, three further groups organise the outcome:

$$\mathrm{Er} = \frac{k_e}{k_g},\qquad \mathrm{Sa} = \frac{k_s}{k_{\mathrm{pla}}},\qquad \mathrm{S}_0 = \frac{\tau_{w,0}}{\tau_e}.$$ EQN{eq:groups}

The erosion number Er is the largest erosion rate relative to the largest growth rate; the shear-activation number Sa is the strength of shear-induced platelet activation relative to activation by thrombin; and the shear-stress number $\mathrm{S}_0$ is the wall shear stress of the healthy vessel, $\tau_{w,0}=\mu\dot\gamma_{w,0}$, relative to the stress above which the thrombus erodes. At baseline $\mathrm{Er}=0.2$, $\mathrm{Sa}=4$ and $\mathrm{S}_0={{S0}}$; the healthy wall is far below the erosion threshold, and erosion acts only once the thrombus has narrowed the lumen.

These groups combine into a closed-form estimate of how full the lumen becomes. On the injured wall ($\chi=1$, $s=1+\phi$), with thrombin near its saturated level, the source ([@eq:S]) vanishes when growth balances erosion. If the flow through the narrowed lumen is held at its mean value, Poiseuille scaling gives $\tau_w=\tau_{w,0}(1-\phi)^{-3/2}$ and $\dot\gamma_w=\dot\gamma_{w,0}(1-\phi)^{-3/2}$, and the balance becomes

$$a^{w}_{*}\,h(e_2^{w})\,(1+\phi^{*})(1-\phi^{*}) = \mathrm{Er}\;\phi^{*}\left[\mathrm{S}_0\,(1-\phi^{*})^{-3/2}-1\right]_{+},$$ EQN{eq:plateau}

where $a^{w}_{*}$ is the steady activated-platelet fraction of the wall layer from ([@eq:wall]) and ([@eq:act]), evaluated at the narrowed-lumen shear; Sa enters through $a^{w}_{*}$. For all parameters considered here the left side decreases and the right side increases with $\phi^{*}$, so ([@eq:plateau]) has a single root, the *plateau occupancy* $\phi^{*}(\mathrm{Er},\mathrm{Sa},\mathrm{S}_0)$. Its behaviour is easy to read. Erosion is inactive until the narrowed lumen reaches the threshold stress, so $\phi^{*}$ can never fall below $1-\mathrm{S}_0^{2/3}$, which is {{phimin_th}} at baseline; however strong the erosion, a growing thrombus fills at least this fraction of the lumen. As $\mathrm{Er}\to0$, $\phi^{*}\to1$, and stronger shear activation raises $a^{w}_{*}$ and with it $\phi^{*}$. Section 6.6 shows that ([@eq:plateau]) reproduces the simulated plateau to within {{plat_err}}, and that the lumen closes within 30 min when $\phi^{*}$ exceeds about 0.97.

The hydraulic consequence of a given thrombus is captured by a single number. Let $\Delta R=\int_0^{L}\left[G(\phi)^{-1}-G(0)^{-1}\right]\mathrm{d}x$ be the resistance the thrombus adds to the segment and $R_{s,0}$ the resistance of the healthy segment. The lumped analysis of Section 4.7 and Appendix E then gives

$$\frac{\bar Q}{\bar Q_0} = \frac{1}{1+\mathcal{B}},\qquad \mathcal{B}=\frac{\Delta R}{R_{s,0}+R_1+R_2};\qquad \frac{|\hat Q_1|}{|\hat Q_{1,0}|} = \frac{1}{\left|1+\mathcal{B}_1e^{-i\vartheta}\right|},\qquad \mathcal{B}_1=\frac{\Delta R}{\left|R_{s,0}+Z_{\mathrm{wk}}(\omega_1)\right|},$$ EQN{eq:block}

with $\vartheta=\arg[R_{s,0}+Z_{\mathrm{wk}}(\omega_1)]$. The blockage number $\mathcal{B}$ measures the thrombus against the whole downstream circulation, not against the healthy segment, and $\mathcal{B}_1$ does the same for the first harmonic of the flow. Because $|Z_{\mathrm{wk}}(\omega_1)|$ is about a third of $R_1+R_2$, $\mathcal{B}_1\approx3\mathcal{B}$: the same thrombus is three times as large, hydraulically, for the pulse as for the mean flow.

{{TABLE3}}

## 4.3 Mechanical energy balance

Let the mechanical energy of the segment be

$$\mathcal{E}(t) = \int_0^{L}\left[\frac{\rho Q^{2}}{2A} + \Pi(A)\right]\mathrm{d}x,$$ EQN{eq:E}

and the energy flux $\mathcal{P}=Q\left(p-p_0+\tfrac{1}{2}\rho u^{2}\right)$.

**Proposition 1 (energy balance).** *For smooth solutions of* ([@eq:mass1]), ([@eq:mom1]), ([@eq:tube]) *with $\alpha=1$ and any thrombus field $\phi$,*

$$\frac{\mathrm{d}\mathcal{E}}{\mathrm{d}t} = \mathcal{P}(0,t) - \mathcal{P}(L,t) - \mathcal{D}_v - \mathcal{D}_{\mathrm{th}},\qquad \mathcal{D}_v = \int_0^{L}\frac{q_l^{2}}{G_l}\,\mathrm{d}x \ge 0,\qquad \mathcal{D}_{\mathrm{th}} = \int_0^{L}\frac{q_c^{2}}{G_c}\,\mathrm{d}x \ge 0.$$ EQN{eq:Ebal}

The total dissipation equals $\int_0^{L}Q^{2}/G\,\mathrm{d}x$, and its division into a lumen part $\mathcal{D}_v$ and a thrombus part $\mathcal{D}_{\mathrm{th}}$ is exact. The proof is given in Appendix B. The balance ([@eq:Ebal]) contains no monotonicity claim: the inlet supplies power $\mathcal{P}(0,t)$ throughout systole and, during diastole, may withdraw it, so $\mathcal{E}$ oscillates. Over a periodic cycle with $\phi$ frozen, $\oint\mathrm{d}\mathcal{E}=0$ and the mean boundary power equals the mean dissipation, which is the physically meaningful statement. Monotone decay holds only in the unforced case $\mathcal{P}(0,t)=0$ with a passive outlet, where ([@eq:Ebal]) and ([@eq:wk]) give $\mathrm{d}[\mathcal{E}+\tfrac{1}{2}C(p_C-p_v)^{2}]/\mathrm{d}t\le0$, with additional dissipation in $R_1$ and $R_2$.

## 4.4 Free-energy structure of the thrombus field

With the no-flux conditions, ([@eq:CH1]) gives

$$\frac{\mathrm{d}\mathcal{F}_1}{\mathrm{d}\tau} = -\int_0^{L}M\left(\partial_x\mu_\phi\right)^{2}\mathrm{d}x + \int_0^{L}\mu_\phi\,S\,\mathrm{d}x,\qquad \mathcal{F}_1 = \int_0^{L}\left[W\psi(\phi) + \tfrac{1}{2}\kappa_\phi\left(\partial_x\phi\right)^{2}\right]\mathrm{d}x.$$ EQN{eq:F1}

The first term is the dissipation of the phase field and the second the work done by the reactive source. In the absence of the source the free energy is non-increasing and $\int\phi\,\mathrm{d}x$ is conserved; with the source, the thrombus volume $V_{\mathrm{th}}=A_0\int_0^{L}\phi\,\mathrm{d}x$ changes only through $S$.

## 4.5 Invariant region and ignition criterion

**Proposition 2 (invariant region).** *Suppose the initial and inflow values satisfy $a,a^{w}\in[0,1]$ and $e_{10},e_2,e^{w}_{10},e^{w}_2\ge0$, $0\le e^{w}_5\le S_5m$, all rate constants are non-negative and $\chi\in[0,1]$. Then for any flow field and any thrombus field the solutions of* ([@eq:core]), ([@eq:wall]) *keep these bounds for all $t>0$.*

The proof, by a comparison argument on the advective forms, is given in Appendix C. It relies on each production term being non-negative when its variable vanishes, on the loss and exchange terms being linear in that variable, and on the capacity factor $C_5$ vanishing at $e_5^{w}=S_5m$. The same argument applies to the explicit discretisation under the time-step restriction of Appendix C, which is satisfied with a wide margin. The thrombus field itself obeys a fourth-order equation without a maximum principle, so $\phi$ may overshoot $[0,1]$ slightly near a sharp front. We therefore evaluate every constitutive function of $\phi$ on its admissible range, using $\phi_+$, $(1-\phi)_+$ and $\min(\max(\phi,0),1)$, and report the observed range of $\phi$ in Section 6.

Ignition at the injury is decided by the linearisation of ([@eq:wall]) about the *initiation state*, in which TF:VIIa has produced Xa but thrombin and Va have not yet formed. With $\phi=0$ and $\chi=1$, Xa relaxes within a fraction of a second to $e^{0}_{10}=k_{\mathrm{TF}}m_{10}e_7/L_{10}$, where $L_{10}=k_{10,\mathrm{in}}+k_{\mathrm{TFPI}}+\bar w_E$, and thrombin is slaved to Va, $e^{w}_2=G_2\,e^{w}_5$, with

$$G_2 = \frac{m_{\mathrm{PRO}}\,\theta_0\,q_{10}}{L_2},\qquad q_{10}=\frac{e^{0}_{10}}{K_c+e^{0}_{10}},\qquad L_2 = k_{2,\mathrm{in}}+\bar w_E,$$ EQN{eq:G2}

where $\theta_0=\phi_0/(\phi_0+K_\theta)$ and the overbar denotes the cycle average of the exchange rate.

**Proposition 3 (ignition criterion).** *Define the thrombotic reproduction number of the wall layer*

$$\mathcal{R}_T = \left(\frac{m_{5,2}}{k_{5d}}\cdot\frac{m_{\mathrm{PRO}}\,\theta_0\,q_{10}}{L_2}\right)^{1/2}.$$ EQN{eq:RT}

*To first order about the initiation state, factor Va obeys $\partial_\tau e^{w}_5=\lambda\,e^{w}_5+b_5$ with $\lambda=k_{5d}(\mathcal{R}_T^{2}-1)$ and priming flux $b_5=\theta_0m_{5,10}e^{0}_{10}$. Hence (i) the layer amplifies if and only if $\mathcal{R}_T>1$; (ii) for $\mathcal{R}_T>1$ thrombin reaches a level $e^{\dagger}_2$ at*

$$\tau_{\mathrm{lag}} = \frac{1}{\lambda}\,\ln\!\left(1+\frac{\lambda\,e^{\dagger}_2}{G_2\,b_5}\right);$$ EQN{eq:lag}

*(iii) the threshold TF density, at which $\mathcal{R}_T=1$, is*

$$\mathrm{TF}^{*} = \frac{h\,K_c\,L_{10}}{k_{\mathrm{TF}}\,m_{10}}\cdot\frac{1}{\mathcal{G}-1},\qquad \mathcal{G} = \frac{m_{5,2}\,m_{\mathrm{PRO}}\,\theta_0}{k_{5d}\,L_2},$$ EQN{eq:TFstar}

*and no TF density ignites the layer when $\mathcal{G}\le1$ (a washout ceiling).*

The proof (Appendix D) uses the separation between the fast relaxation of thrombin and Xa and the slow accumulation of Va. $\mathcal{R}_T$ is the spectral radius of the next-generation matrix of the thrombin–Va loop, in the sense of [@DHM1990; @vdDW2002]: the expected number of new thrombin-generating events that one event produces before it is inhibited or washed out. A linearisation that keeps the tenase and platelet loops gives a value within 2% of ([@eq:RT]) at baseline (Appendix F), because the Va loop dominates at the initiation state; this is consistent with the identification of factor V as a modifier of thrombin generation under flow [@Link2020]. Equation ([@eq:TFstar]) has two consequences that can be tested experimentally. When washout dominates inhibition, $L_{10},L_2\propto|\dot\gamma_w|^{1/3}$ and $\mathcal{G}\gg1$, so $\mathrm{TF}^{*}\propto|\dot\gamma_w|^{2/3}$. And the threshold is lowered by pulsatility.

**Proposition 4 (pulsatile shear lowers the threshold).** *For any $T_c$-periodic wall shear rate with the same mean magnitude $\langle|\dot\gamma_w|\rangle$ as a steady flow,*

$$\left\langle|\dot\gamma_w|^{1/3}\right\rangle \le \left\langle|\dot\gamma_w|\right\rangle^{1/3},$$ EQN{eq:jensen}

*with equality only for a steady flow. Hence $\bar w_E$ is lower, and $\mathcal{R}_T$ higher and $\mathrm{TF}^{*}$ lower, under pulsatile shear than under steady shear of the same mean magnitude.* This is Jensen's inequality for the concave map $s\mapsto s^{1/3}$, combined with the monotonic decrease of ([@eq:RT]) in $L_2$ and $L_{10}$. For $\dot\gamma_w=\bar\gamma(1+\hat a\sin\omega t)$ with $\hat a<1$, the ratio of the two sides of ([@eq:jensen]) is $1-\hat a^{2}/18+O(\hat a^{4})$. Because the concentration boundary layer adjusts on a time comparable to $T_c$ (Appendix F), the reduction predicted by Proposition 4 is an upper bound on the effect of pulsatility; the steady value at the mean shear magnitude is the opposite bound.

## 4.6 Two time scales and the averaged slow system

The thrombus changes by a fraction $\varepsilon=k_gT_c\approx0.05$ of its range per cardiac cycle at most, and Va changes on the time scale $1/k_{5d}$. With the slow vector $\mathbf{Z}=(\phi,e^{w}_5)$ frozen, the fast subsystem ([@eq:mass1]), ([@eq:mom1]), ([@eq:core]), ([@eq:wall]) driven by ([@eq:pin]) converges within two to three cycles to a periodic state, which we denote $\mathbf{U}^{*}(x,t;\mathbf{Z})$. The standard averaging argument [@SVM2007] then gives, to leading order in $\varepsilon$,

$$\partial_\tau\phi = \partial_x\!\left(M\,\partial_x\mu_\phi\right) + \langle S\rangle(\mathbf{Z}),\qquad \partial_\tau e^{w}_5 = \langle J_5\rangle(\mathbf{Z}) - k_{5d}\,e^{w}_5,\qquad \langle f\rangle = \frac{1}{T_c}\int_0^{T_c}f(\mathbf{Z},\mathbf{U}^{*})\,\mathrm{d}t.$$ EQN{eq:avg}

The slow fields therefore respond to cycle-averaged sources, which depend nonlinearly on the instantaneous shear and concentrations. Two consequences follow. First, pulsatility affects growth even at fixed mean flow, because the activation function $H$, the erosion term and the Lévêque exchange are nonlinear in the shear (Proposition 4). Second, the slow system depends on the fast dynamics only through cycle averages, so the slow time may be accelerated by a factor $\Lambda$, setting $\tau=\Lambda t$, provided $\Lambda\varepsilon\ll1$, without changing the averaged dynamics to leading order. The error is $O(\Lambda\varepsilon)$ (Appendix D). The admissible $\Lambda$ depends on the slowest chemical rate that is still active: during ignition, Va grows at the rate $\lambda$ of Proposition 3, and an acceleration with $\Lambda\lambda$ comparable to the exchange rate $L_2$ would desynchronise thrombin from Va. We therefore choose $\Lambda$ adaptively (Section 5), with $\Lambda=1$ during ignition and up to $\Lambda_{\max}=20$ once Va is saturated, and test the claim directly in Section 6.1. Treating Va as a slow variable is what makes the acceleration consistent with the chemistry: every reaction faster than the cardiac cycle is resolved in physical time, and the only slow reaction, Va accumulation, is accelerated together with the thrombus.

## 4.7 Lumped transfer function of thrombus resistance

Because the segment is short compared with the pulse wavelength, its effect on the distal circulation can be estimated by treating the thrombus as a lumped series resistance $R_s(\tau)=\int_0^{L}G^{-1}\,\mathrm{d}x$ evaluated at the cycle-mean area. Neglecting the inertance of the segment, which is small at the cardiac frequency, the outlet flow at angular frequency $\omega$ is

$$\hat Q(\omega) = \frac{\hat p_{\mathrm{in}}(\omega)}{R_s + Z_{\mathrm{wk}}(\omega)},\qquad Z_{\mathrm{wk}}(\omega) = R_1 + \frac{R_2}{1+i\omega R_2C}$$ EQN{eq:tf}

(Appendix E). The mean flow responds to $R_s$ relative to $R_1+R_2$, whereas the first harmonic responds relative to $|Z_{\mathrm{wk}}(\omega_1)|$, which at baseline is {{Zwk1}} Pa s m$^{-3}$ compared with {{Zwk0}} Pa s m$^{-3}$ at zero frequency. Equation ([@eq:tf]) therefore predicts that a given increase in thrombus resistance attenuates the pulsatile component of the flow considerably more than its mean. This prediction is tested against the full model in Section 6.4.

# 5. Numerical method

The segment is discretised by $N+1$ equally spaced nodes $x_i=i\Delta x$, $\Delta x=L/N$; the baseline grid has $N=200$, so $\Delta x=1$ mm, the interfacial length $\ell$ is resolved by two nodes, and the injured region by ten.

*Haemodynamics.* The hyperbolic part of ([@eq:mass1])–([@eq:mom1]) is advanced by the two-step Lax–Wendroff (Richtmyer) scheme [@LeVeque2002], which is second order in space and time. The resistance term is not split from the transport. Writing the momentum equation as $\partial_tQ=-kQ-\partial_xF$ with $k=A/(\rho G)$ and $F$ the momentum flux, both the predictor (step $\Delta t/2$, at cell faces) and the corrector (step $\Delta t$, at nodes) are taken in exponential-integrator form,

$$Q^{+} = e^{-k h}\,Q + \varphi_1(kh)\left(-h\,\delta_xF\right),\qquad \varphi_1(z) = \frac{1-e^{-z}}{z},$$ EQN{eq:expint}

where $h$ is the step and $\delta_xF$ the Lax–Wendroff flux difference. For $kh\ll1$, ([@eq:expint]) reduces to the standard scheme; for $kh\gg1$ it returns the quasi-steady flux $-G\,\partial_xp$, so that the hydraulic conductance of an occluded region is the physical one rather than one set by the time step. This matters because $k$ grows by four to five orders of magnitude between a clear lumen and an occluded one; a scheme that splits the resistance from the transport [@Strang1968] converges only at first order in the steady pressure drop. The time step obeys a Courant condition with number 0.8 on $|u|+c$, giving $\Delta t\approx{{dt}}$ s at $N=200$.

*Boundary conditions.* At each boundary the outgoing Riemann variable is evaluated at the foot of its characteristic by quadratic interpolation through the three nearest nodes and integrated along the characteristic with the source in ([@eq:riemann]). At the inlet the area follows from the prescribed pressure through ([@eq:tube]). At the outlet the Windkessel ([@eq:wk]) is discretised by the implicit Euler method, which makes $p_C^{n+1}$ an affine function of $Q(L,t^{n+1})$; combined with the tube law and $W_+$ this gives a scalar equation for the boundary area, solved by Newton iteration to a relative tolerance of $10^{-14}$.

*Species.* The advective forms of ([@eq:core]) are discretised with minmod-limited upwind differences (MUSCL), central differences for dispersion and the exchange and reaction terms explicitly, with forward Euler in time. The layer equations ([@eq:wall]) use first-order upwind differences for the near-wall advection. Because $|u|\ll c$ and $\Delta t\,w_E\ll1$, the conditions of Proposition 2 are satisfied with a wide margin.

*Slow fields.* The fast subsystem is advanced over windows of length $\Delta t_w=0.01$ s with $\mathbf{Z}$ frozen, during which the sources $S$ and $J_5$ are accumulated to give the window averages $\bar S$ and $\bar J_5$. The slow fields are then advanced by one step of length $\Delta\tau=\Lambda\Delta t_w$. The factor $\Lambda$ is chosen at each window from the levels $\{1,2,5,10,20,40\}$ not exceeding $\Lambda_{\max}$ as the largest one that satisfies $\Lambda\,\max_x|\bar J_5-k_{5d}e_5^{w}|\le\epsilon_\Lambda\,\min_xL_2\,(\max_xe_5^{w}+0.05\ \mathrm{nM})$, with $\epsilon_\Lambda=0.05$: the relative change of Va per window, measured against the exchange rate that slaves thrombin to Va, must stay small. In practice $\Lambda=1$ for the first few minutes after injury, while Va is growing, and $\Lambda=\Lambda_{\max}=20$ once Va has saturated. The thrombus field uses the linearly stabilised semi-implicit scheme of Eyre type [@Eyre1998],

$$\frac{\phi^{m+1}-\phi^{m}}{\Delta\tau} = D_\phi\,\mathsf{L}_h\!\left[\psi'(\phi^{m}) - s\,\phi^{m} + s\,\phi^{m+1}\right] - D_\phi\,\ell^{2}\,\mathsf{L}_h\mathsf{L}_h\,\phi^{m+1} + \bar S^{m},$$ EQN{eq:eyre}

where $\mathsf{L}_h$ is the second-difference operator with reflective (no-flux) closure and $s=2\ge\tfrac12\max_{[0,1]}|\psi''|$. The matrix of ([@eq:eyre]) is constant for each level of $\Lambda$ and is factorised once per level. Va is advanced by $e_5^{w,m+1}=e_5^{w,m}+\Delta\tau(\bar J_5^{m}-k_{5d}e_5^{w,m})$, capped at $S_5m$. With $\Lambda=20$, $\Delta\tau=0.2$ s.

*Protocol.* Each simulation starts at the mean pressure, runs for 4 s with $\mathbf{Z}\equiv0$ so that the haemodynamic and biochemical fields reach their periodic state, and is then continued with the slow fields active until $\tau=30$ min; with the adaptive acceleration this requires {{fast_time}} s of fast time. The mechanical energy, boundary power and both dissipation rates are evaluated at every step with the trapezoidal rule in space, and integrated in time with the trapezoidal rule, so that the residual of ([@eq:Ebal]) can be monitored. The fast solver is written in C and called from Python; a 30-min baseline simulation at $N=200$ takes about {{cpu}} s on one processor core. The code is supplied with this manuscript.

# 6. Results

Figure 1 summarises the model: the segment with its boundary conditions, injured region and wall layer (Figure 1a), and the coupling map through which flow, chemistry and thrombus act on one another (Figure 1b).

FIG{fig1}

## 6.1 Verification

*Steady flow.* With a constant inlet pressure and no thrombus, the steady solution of ([@eq:mass1]), ([@eq:mom1]) and ([@eq:tube]) with the Windkessel outlet reduces to an ordinary differential equation for $A(x)$ coupled to an algebraic condition for $Q$, which we solve to a relative tolerance of $10^{-12}$ by shooting. The numerical solution reproduces it (Figure 2a): at $N=200$ the relative error in the flow rate is {{st_errQ}} and the maximum error in pressure is {{st_errp}} of the segment pressure drop, and both errors decrease by a factor of about {{st_ratio}} with each halving of $\Delta x$.

*Linear waves.* A Gaussian pressure pulse of amplitude 50 Pa was injected at the inlet of a segment with a non-reflecting outlet (Figure 2b). In the frictionless case the pulse travels between $x=L/4$ and $x=3L/4$ at {{c_num}} m s$^{-1}$, against the linear wave speed $c_0=$ {{c_th}} m s$^{-1}$ (a difference of {{c_err}}%, consistent with the small nonlinear correction $u+c$), and retains {{amp_fl}}% of its amplitude. With friction the amplitude ratio between the two probes is {{amp_fr}}, against $\exp(-K_R\nu\,\Delta t_{12}/(2A_0))=$ {{amp_th}} for linear damped waves.

*Grid convergence.* The coupled problem with active thrombus growth and chemistry was solved to $\tau=10$ min on grids with $N=50$ to $800$, using $N=800$ as the reference (Figure 2c). At the working resolution $N=200$ the relative $L^{2}$ error in the thrombus field is {{g_phi}}%, the root-mean-square errors in the outlet flow and pressure waveforms are {{g_Q}}% and {{g_p}}%, and the error in thrombus volume is {{g_V}}%. The observed orders between the two finest pairs are {{g_order}} for the occupancy, the volume, the outflow waveform and the pressure waveform. They are below the second order of the haemodynamic scheme (Figure 2a) because the coupled solution contains the steep thrombus front, across which the slope limiter and the first-order upwinding of the layer advection reduce the local accuracy; the waveform errors are already below 0.3% at $N=200$ and are dominated by small differences in the thrombus shape rather than by the wave propagation itself.

*Energy balance.* The discrete residual of Proposition 1, normalised by the cumulative inlet work, is {{en_200}} at $N=200$ over 34 s of fast time and decreases under refinement, to {{en_800}} at $N=800$. The balance therefore closes to the accuracy of the trapezoidal quadrature, which confirms that the computed dissipation is the dissipation of the scheme and that no spurious source of mechanical energy is present.

*Slow-time acceleration.* The baseline simulation was repeated to $\tau=20$ min without acceleration ($\Lambda=1$, which resolves every cardiac cycle) and with the adaptive acceleration capped at $\Lambda_{\max}=10$, 20 and 40 (Figure 2d). Relative to $\Lambda=1$, the thrombus volume after 20 min differs by {{lam10}}%, {{lam20}}% and {{lam40}}%, respectively, while the cost falls by factors of {{sp10}}, {{sp20}} and {{sp40}}. Halving the averaging window to $\Delta t_w=0.005$ s changed the thrombus volume after 20 min by {{dtw}}%.

*Admissibility.* Over every simulation reported here the activated-platelet fractions remained in [{{amin}}, {{amax}}] and every concentration remained non-negative, as Proposition 2 requires. The thrombus field, which has no maximum principle, remained in [{{phimin}}, {{phimax}}]; the overshoots are confined to the diffuse front and are removed from the constitutive functions by the positive parts described in Section 4.5.

FIG{fig2}

## 6.2 Baseline pulsatile propagation

Before thrombus formation (Figure 3a,b), the inlet pressure of {{pin_min}}–{{pin_max}} kPa drives a mean flow of {{Qmean}} m$^3$ s$^{-1}$ with a peak of {{Qpeak}} m$^3$ s$^{-1}$ and brief diastolic reversal. The pulse crosses the segment in about 20 ms, so pressure and flow waveforms differ along the segment mainly by this delay and by a modest attenuation of the flow peak. The cycle-mean wall shear rate is about {{gam0}} s$^{-1}$, below the shear-activation threshold, so in the healthy state platelet activation is driven by thrombin alone. Over one cycle (Figure 3c) the inlet power reaches {{P0max}} mW in systole and becomes slightly negative in early diastole, when the reflected and stored energy returns through the inlet; the rate of change of mechanical energy changes sign twice per cycle. This is the behaviour that Proposition 1 anticipates and that precludes any claim of monotone energy decay in a driven vessel.

The chemistry at the injury after ignition is shown in Figure 3d. Xa produced by TF:VIIa stays close to the injured region, because its exchange with the core and its inhibition remove it within a fraction of a second. Thrombin is generated where prothrombinase can assemble, that is on the injury and, once it forms, on the thrombus surface; the near-wall advection carries it a few millimetres downstream, where it activates platelets and primes further deposition. At the injury the core thrombin concentration is about {{core_orders}} orders of magnitude lower than that in the layer, so the coagulation chemistry is a wall phenomenon, as in [@KF2001; @LF2011].

FIG{fig3}

## 6.3 Ignition: theory against simulation

Does a thrombin burst follow an injury, and if so, when? Proposition 3 gives a closed-form answer, and Figure 4 tests it against the full model. Forty-two simulations were run without thrombus growth ($k_g=0$), so that ignition could be isolated, for TF densities from 0.01 to 0.64 fmol cm$^{-2}$, three distal resistances $R_2/4$, $R_2$ and $4R_2$ (cycle-mean wall shear rates at the injury of {{gam_hi}}, {{gam_mid}} and {{gam_lo}} s$^{-1}$ under steady inflow) and either steady ($\Delta p=0$) or pulsatile inlet pressure. Changing the distal resistance rather than the mean pressure spans a tenfold range of shear while leaving the pressure level, and hence the vessel area, almost unchanged. A run counts as ignited when wall-layer thrombin exceeds $e^{\dagger}_2=1$ nM within 10 min.

Because the simulations have a finite horizon, the theoretical prediction of ignition is that the lag ([@eq:lag]) is finite and shorter than 10 min. Evaluated with the cycle-averaged exchange rate at the injury, this criterion classified {{ign_acc}}% of the runs correctly (Figure 4a): every filled symbol lies above the dashed 10-min curve and every open symbol below it. The predicted lags agree with the simulated ones to a median relative error of {{lag_err}}% over lags ranging from 15 s to 8 min (Figure 4b). Figure 4c shows the same agreement from the experimentalist's point of view, as the lag against TF at baseline flow. It includes runs with active thrombus growth up to 10 fmol cm$^{-2}$, which the theory, derived for the initiation state, was not built to describe; the agreement persists because the lag is decided before the thrombus has changed the flow. As TF falls towards $\mathrm{TF}^{*}$ the growth rate $\lambda$ of Proposition 3 vanishes and the lag diverges, which is why the thresholds seen in finite simulations lie on the 10-min curve rather than on the asymptotic curve $\mathcal{R}_T=1$. Over the shear range studied, $\mathrm{TF}^{*}$ rises as $\langle|\dot\gamma_w|\rangle^{0.59}$, a little more slowly than the washout-dominated limit $\dot\gamma_w^{2/3}$, because inhibition and the diffusive floor of ([@eq:leveque]) also contribute to $L_2$ and $L_{10}$.

Proposition 4 concerns a comparison at equal mean shear magnitude. Steady and pulsatile runs at the same resistance do not have quite the same $\langle|\dot\gamma_w|\rangle$, and at $4R_2$ the pulsatile flow reverses in diastole, which doubles its mean shear magnitude. Evaluated quasi-steadily with the simulated shear waveforms, the pulsatile threshold is {{pulse_drop}}% lower than the steady threshold at the same $\langle|\dot\gamma_w|\rangle$, with the largest reduction for the most strongly reversing waveform. These reductions are upper bounds (Appendix F) and are finer than the factor-of-two spacing of the TF ladder; what the simulations do show is that steady and pulsatile thresholds fall on one curve once they are plotted against the mean shear magnitude (Figure 4a). At baseline, with TF = 1 fmol cm$^{-2}$, $\mathcal{R}_T=$ {{RT_base}} and wall thrombin passes 1 nM {{lag_base}} s after the injury is exposed.

FIG{fig4}

## 6.4 Coupled thrombus growth and its feedback on the flow

How does the thrombus grow once thrombin has ignited? Figure 5 follows it at baseline, and three stages emerge. In the first, lasting about {{stage1}} min, thrombin generation ignites at the injury and a deposit nucleates on the injured wall; its peak occupancy rises to {{plateau}}. In the second, the peak occupancy stays almost constant, because the wall shear stress in the narrowed lumen, which reaches a cycle mean of about {{tau_plateau}} Pa, erodes thrombus as fast as it is deposited. The growth–erosion balance ([@eq:plateau]) predicts this plateau without simulation: for the baseline groups it gives $\phi^{*}=$ {{phistar_base}}, against {{plateau}} in the full model. In the third, the deposit extends downstream. Thrombin generated on the thrombus surface and carried downstream in the wall layer activates platelets on the downstream flank, the autocatalytic source advances the front, and the Cahn–Hilliard flux consolidates it. After 30 min the thrombus extends from {{ext0}} to {{ext1}} mm, its volume is {{V30}} m$^{3}$ and its peak occupancy is {{phimax30}}. The front advances at about {{front_speed}} mm min$^{-1}$, which is slower than the pulled-front estimate based on the injury growth rate, because thrombin decays downstream of the injury.

FIG{fig5}

The thrombus reshapes the transmitted waveform (Figure 6). After 30 min the mean outlet flow has fallen by {{dQmean}}%, whereas the peak-to-trough flow amplitude has fallen by {{dQpp}}%, its first harmonic by {{dQ1}}%, and the pulse pressure at $x=0.7L$ by {{dpp07}}% (Figure 6a–c). The lumped analysis of Section 4.7 explains the disparity between the mean and pulsatile responses. Using the effective segment resistance $R_s=(\bar p(0)-\bar p(L))/\bar Q$, the mean-flow ratio of (E1) matches the full model by construction, while the predicted first-harmonic ratio of {{tf_pred}} at 30 min compares with {{tf_model}} from the full model (Figure 6d). The lumped model therefore captures the mechanism but overestimates the attenuation. The difference reflects what (E1) omits: the compliance and inertance of the segment itself, and the dependence of the resistance on the instantaneous area within the cycle, which lowers the effective resistance of a narrowed lumen under pulsatile flow (Section 6.5).

The dissipation partition (Figure 6e) shows how the thrombus loads the segment. The cycle-mean lumen dissipation rises from {{Dv0}} mW to {{Dv1}} mW, whereas the dissipation associated with flow through the clot remains about {{Dth_orders}} orders of magnitude smaller, at {{Dth1}} mW, because the clot permeability of $10^{-11}$ m$^2$ makes the clot path a negligible conductance compared with the residual lumen. The hydraulic effect of a mural thrombus at baseline is therefore the effect of a narrowed lumen. Figure 6f shows the alternative outcome when erosion is absent ($k_e=0$), as for a fully stabilised, fibrin-rich thrombus. The occupancy at the injury then rises to unity within {{occ_time}} min, the lumen closes, the mean flow falls to {{occ_resid}}% of its initial value, and the pulsatile flow vanishes. Once the lumen closes, the wall shear stress falls and the residence time of procoagulant species in the occluded region becomes long; both effects reinforce occlusion, so the transition is effectively irreversible within the model.

FIG{fig6}

## 6.5 Mechanistic sensitivity

Which parameters control how large the thrombus becomes, and which control how much it obstructs the flow? Figure 7 varies one parameter at a time about the baseline.

*Shear-induced activation.* Raising the shear-activation rate $k_s$ from 0 to 20 s$^{-1}$ increases the thrombus volume after 30 min from {{ks_V0}} to {{ks_V20}} m$^{3}$ and lowers the mean outflow from {{ks_Q0}} to {{ks_Q20}} of its healthy value (Figure 7a,b). The healthy wall shear rate is below the activation threshold, so $k_s$ hardly matters while the deposit nucleates; it takes effect only once the lumen has narrowed and the shear has risen. Shear activation is therefore a feedback parameter, not an initiating one.

*Clot permeability.* Permeability matters in only two situations (Figure 7c). When the lumen has closed ($k_e=0$), it alone sets the residual flow: the mean flow ratio after 30 min is {{kap_occ}} for $\kappa_{\parallel}=10^{-12}$ to $10^{-8}$ m$^2$, nearly proportional to $\kappa_{\parallel}$ at low permeability, as Darcy's law requires. For a mural thrombus the permeability has no measurable effect up to $10^{-10}$ m$^2$, because the clot carries a negligible share of the flow; only at $10^{-8}$ m$^2$ does the clot conduct enough to matter, and then the thrombus grows until it fills the lumen yet the mean flow ratio stays at {{kap_base8}}, because the clot itself now carries the flow.

*Pulsatility.* At fixed mean inlet pressure, raising the pulse pressure from 0 to 8 kPa leaves the thrombus itself almost unchanged (Figure 7d): its peak occupancy varies by less than 1% and its volume by 2%. Its hydraulic effect, however, falls: the resistance the thrombus adds to the segment, $\Delta R_s$, is {{dp_Rs}}% smaller at $\Delta p=8$ kPa than in steady flow, and the fall in mean flow drops from {{dp_Q0}}% to {{dp_Q8}}%. The cause is the nonlinear dependence of the friction and convective terms of ([@eq:mom1]) on the instantaneous area and flow. In particular, the lumen is widest in systole, when transmural pressure and flow are largest, and the conductance $G\propto A_l^{2}$ rises with the area, so the cycle-averaged pressure drop across a narrowed lumen is smaller than the drop computed at the mean flow and mean area. A model driven by the mean flow alone would overstate the hydraulic effect of the thrombus by this amount.

*Tissue factor.* Raising the TF density from 0.1 to 10 fmol cm$^{-2}$ shortens the lag to thrombin generation from {{tf_lag01}} to {{tf_lag10}} s, as Figure 4c already showed, and raises the thrombus volume after 30 min from {{tf_V01}} to {{tf_V10}} m$^{3}$ (Figure 7e,f). Near the threshold TF mainly delays growth; well above it the volume becomes progressively less sensitive to TF, because the peak occupancy is set by erosion and the spreading by thrombin made on the thrombus itself. Leiderman and Fogelson observed the same saturation in their full model [@LF2011].

FIG{fig7}

## 6.6 A dimensionless regime map

The sensitivity study of Section 6.5 varies rate constants one at a time, which says little about how they act together. The groups of Section 4.2 do better. Figure 8 collects {{n_reg}} simulations of 30 min that span the erosion number from 0 to 0.4 and the shear-activation number from 0 to 40.

Two outcomes appear (Figure 8a). In the *mural* regime the thrombus reaches a plateau occupancy between {{rm_phimin}} and {{rm_phimax}} and the mean flow falls by {{rm_Qmin}}–{{rm_Qmax}}%. In the *occluding* regime the lumen closes within a few minutes and the flow falls to about {{occ_resid}}% of its initial value, carried entirely by the clot. Occlusion occurs for every Sa when erosion is absent, and, at the strongest shear activation, also at $\mathrm{Er}=0.002$. The boundary between the regimes is predicted by the growth–erosion balance: the red curve marks $\phi^{*}(\mathrm{Er},\mathrm{Sa},\mathrm{S}_0)=0.97$, below which every simulated thrombus occluded and above which none did. The critical erosion number rises from {{erb0}} without shear activation to {{erb40}} at $\mathrm{Sa}=40$; shear activation therefore makes a thrombus harder to hold back. We have not derived the critical value 0.97 from first principles. It is calibrated here from the simulations; a plausible interpretation is that, once the predicted gap $1-\phi^{*}$ is only a few per cent of the lumen, the transient overshoot of the advancing front closes the gap before erosion can respond.

Within the mural regime, ([@eq:plateau]) predicts the plateau occupancy to within {{plat_err}} (median {{plat_err_med}}) across all values of Er and Sa (Figure 8b). It also explains the lower edge of the mural regime: even the strongest erosion tested leaves an occupancy of {{rm_phimin}}, just above the floor $1-\mathrm{S}_0^{2/3}=$ {{phimin_th}} at which the narrowed lumen first reaches the erosion threshold. The plateau matters more than the size of the thrombus, because the occupancy, not the volume, decides the hydraulic effect: across the mural regime the thrombus volume changes by a factor of 1.4, whereas the fall in mean flow changes tenfold. Figure 8c makes the point quantitatively. Plotted against the blockage number $\mathcal{B}$ of ([@eq:block]), the mean-flow ratios of {{n_coll}} mural simulations, drawn from the regime map and from every sensitivity study, collapse onto $1/(1+\mathcal{B})$ with a median deviation of {{coll_err_med}}% and a largest deviation of {{coll_err}}%. The first harmonic collapses onto its own curve in $\mathcal{B}_1$ with more scatter, because ([@eq:block]) neglects the compliance of the segment itself. A thrombus therefore halves the mean flow when its added resistance equals that of the entire downstream circulation, and halves the first harmonic of the flow at about 40% of that resistance.

FIG{fig8}

# 7. Discussion

*Two-way feedback.* The simulations show the feedback loop in both directions and identify the variables that carry it. Flow acts on the thrombus through four routes: the wall shear stress, which activates platelets above $\dot\gamma_c$ and erodes thrombus above $\tau_e$; the Lévêque exchange, which dilutes the wall-layer chemistry at a rate proportional to $|\dot\gamma_w|^{1/3}$; the near-wall advection, which carries thrombin and activated platelets downstream, where further deposition is possible; and the residence time, which collapses when the lumen closes. The thrombus acts on the flow only through the conductance ([@eq:G]) and, through the narrowed lumen, on its own chemistry. Because the lumen and clot paths are in parallel, a mural thrombus loads the segment mainly by narrowing the lumen; the thrombus-induced drag becomes the dominant loss only once the lumen is closed, and only then does the permeability decide the outcome. This ordering is a direct consequence of the parallel-path closure and would be obscured by a model that represented the thrombus solely as a Brinkman drag on a fixed lumen.

*Why the reduction of the biochemistry matters.* The two-layer reduction keeps the feature of the Kuharsky–Fogelson and Leiderman–Fogelson models that controls ignition, namely the competition between surface reactions and shear-dependent dilution, while costing only four ordinary differential equations per node. A single cross-sectional average of the same chemistry would dilute the surface reactions over a lumen a thousand times thicker than the reaction layer, and would need unphysically large rate constants to ignite at all. The ignition criterion of Proposition 3 makes the competition explicit and was confirmed by the full simulations. It identifies the controlling group $\mathcal{G}$, which combines the cofactor gain $m_{5,2}/k_{5d}$, the prothrombinase gain $m_{\mathrm{PRO}}\theta_0$ and the thrombin loss $L_2$. The protective role of activated protein C, which enters through $k_{5d}$, and the modifying role of factor V [@Link2020] both act on this group.

*Why the pulsatile waveform is the sensitive observable.* The disparity between the fall of the mean flow and the fall of its pulsatile component is not specific to thrombosis: any series resistance placed upstream of a compliant distal bed attenuates the oscillatory flow more than the mean, because the compliance shunts the oscillatory component and lowers the impedance it sees. The lumped analysis ([@eq:tf]) quantifies this and reproduces the direction and the order of magnitude of the attenuation computed by the full model. For the inverse problems of the companion papers the implication is direct: the waveform shape downstream of a thrombus carries more information about its hydraulic burden than the mean flow does.

*What the dimensionless groups buy.* A reader who wishes to know whether a given injury will produce a mural or an occluding thrombus, and how much flow it will cost, does not need to run the model. Three numbers suffice. $\mathcal{R}_T$ decides whether thrombin is generated at all; the erosion and shear-activation numbers fix the plateau occupancy through ([@eq:plateau]) and thereby the regime; and the blockage number turns the occupancy profile into a flow loss through ([@eq:block]). Each step is a closed-form expression that we have tested against the full model, and each has a physical reading: a ratio of regeneration to removal, a ratio of erosion to growth, and a ratio of the thrombus resistance to that of the downstream circulation. The last of these explains why the same thrombus can be hydraulically negligible in one vascular bed and significant in another: $\mathcal{B}$ depends on the distal resistance as much as on the clot.

*Propagation and the role of the phase field.* Downstream extension of the thrombus arises from the autocatalytic growth term together with the redistribution flux of the Cahn–Hilliard equation, and has the structure of a pulled front whose speed is set by the local growth rate and $D_\phi$ [@vanSaarloos2003]. The interfacial energy keeps the deposit compact and sets a front width of order $\ell$. Cahn–Hilliard–Darcy couplings have been analysed extensively in tumour growth [@Garcke2016], and the energy structure ([@eq:F1]) suggests that well-posedness results of that type could be adapted to the present system; we have not attempted this here.

*Limitations.* Several simplifications bound the conclusions. The parallel-path closure omits Bernoulli losses at a short severe stenosis and therefore underestimates the pressure drop when a short thrombus nearly occludes the lumen. The reaction network omits the tenase pathway, ADP release, fibrin polymerisation and fibrinolysis, and covering of TF by adhered platelets [@KF2001]; the excess-substrate approximation fails if prothrombin is depleted. The Lévêque coefficient assumes a developing concentration boundary layer over a patch of fixed length, which is an approximation over a long thrombus. The growth, erosion and phase-field constants are illustrative rather than calibrated, so the time scales of thrombus growth should be read as the outcome of the chosen parameter set rather than as predictions of clinical timing. The thrombus is axisymmetric and its cross-sectional distribution is collapsed into a single occupancy, so eccentric or partially detached thrombi are outside the model, as is embolisation. The fibre director is prescribed and the clot is rigid; thrombus contraction and wall viscoelasticity are not represented. Finally, the phase-field reduction ([@eq:CH1]) is a constitutive postulate on the averaged field, not a derivation from the three-dimensional free energy.

*Relation to the subsequent papers.* The model provides what the companion studies require: a verified forward map from the parameters $(\mathrm{TF},k_s,k_e,\kappa_{\parallel},\Delta p,\dots)$ and boundary data to the latent fields $(a^{w},e_2^{w},e_5^{w},\phi)$ and the observable waveforms. The reduction itself identifies a limit on what can be inferred: only axial material components ($\kappa_{\parallel}$, $M_{xx}$, $\Gamma_{xx}$) enter the reduced equations, $W$ enters only through $D_\phi$ and $\ell$, and the ignition chemistry enters through the group $\mathcal{G}$. The regime map shows where the forward map is smooth and where it is nearly discontinuous, at the transition to occlusion and, by Proposition 3, at $\mathcal{R}_T=1$. That is where gradient-based learning and inversion can be expected to be most difficult, and where fluctuations, the subject of the stochastic formulation, decide the outcome.

# 8. Conclusions

We have built a reduced-order model of pulsatile thrombus growth in a compliant arterial segment that keeps the coagulation chemistry of Leiderman and Fogelson where it matters, in a thin reaction layer at the wall, and couples it to a pulse-wave description derived from the three-dimensional balance laws. The thrombus is a Cahn–Hilliard occupancy field with autocatalytic growth and shear-driven erosion, and lumen and clot act as parallel hydraulic paths. The model obeys a mechanical energy balance, keeps its biochemical fields in their admissible ranges, and admits an averaged slow system that justifies accelerating the thrombus time scale. Its numerical solution reproduces an exact steady solution with second-order accuracy, the linear wave speed and frictional decay, and the discrete energy balance.

Three results stand out. First, the onset of coagulation is governed by a thrombotic reproduction number that gives the tissue-factor threshold, its approximately $\dot\gamma_w^{2/3}$ shear dependence, its lowering by pulsatility, and the lag to thrombin generation in closed form, all confirmed by the full simulations. Second, the size of the thrombus that follows is set by an erosion number and a shear-activation number through a growth–erosion balance that predicts the plateau occupancy and the boundary between mural and occluding thrombi. Third, the cost to the flow is captured by a single blockage number, onto which the mean-flow loss of {{n_coll}} simulations collapses; the pulsatile flow is about three times more sensitive than the mean, so the downstream waveform is the more informative signature of a thrombus. These results are computational and mechanistic. None has been validated against patient data, and none should be read as a clinical prediction. The model is intended as the forward map for the stochastic, inference and observability studies that follow.

# Data and code availability

The complete solver, verification suite, experiment scripts and figure scripts are supplied with this manuscript; running `run_all.sh` regenerates every number and figure reported here in about four hours on a two-core workstation.

# Author contributions (CRediT)

**Arindam Phani:** conceptualisation, methodology, formal analysis, writing (original draft). **Subhayan Guha Thakurta:** methodology, validation, writing (review and editing). **Arkaprovo Ghosal:** conceptualisation, methodology, software, investigation, writing (original draft; review and editing), supervision.

# Funding

No specific funding was received for this work.

# Declaration of competing interests

The authors declare no competing interests.

# Appendix A. Quasi-one-dimensional reduction

*A.1 Mass.* Integrate ([@eq:mass3]) over the cross-section $S(x,t)=\{r<R(x,t)\}$. For any smooth $f$, the Leibniz rule gives $\partial_x\int_Sf\,\mathrm{d}S=\int_S\partial_xf\,\mathrm{d}S+\oint_{\partial S}f\,\partial_xR\,\mathrm{d}\ell$, and similarly for $\partial_t$. With $f=v_x$ the boundary term vanishes by no-slip. The radial contribution is $\int_Sr^{-1}\partial_r(rv_r)\,\mathrm{d}S=2\pi Rv_r(R)=2\pi R\,\partial_tR=\partial_tA$ by the kinematic condition. Hence $\partial_tA+\partial_xQ=0$, which is ([@eq:mass1]); no approximation is involved.

*A.2 Axial momentum.* Write ([@eq:mom3]) in conservative form for $i=x$ and integrate over $S$. The time-derivative and axial-flux terms give $\rho[\partial_tQ+\partial_x\int_Sv_x^{2}\,\mathrm{d}S]$ because $v_x=0$ on the wall, and the radial flux term vanishes for the same reason. For the assumed profile, $\int_Sv_x^{2}\,\mathrm{d}S=\alpha Q^{2}/A$ with $\alpha=(\zeta+2)/(\zeta+1)$. The radial component of ([@eq:mom3]), scaled with $v_r\sim\epsilon_wv_x$ and $\partial_x\sim\epsilon_w\partial_r$, gives $\partial_rp=O(\epsilon_w^{2})$, so the pressure is uniform over $S$ at leading order and $-\int_S\partial_xp\,\mathrm{d}S=-A\,\partial_xp$. Of the viscous terms only the radial shear survives at leading order:

$$\int_S\partial_j\left(2\mu D_{xj}\right)\mathrm{d}S = 2\pi R\,\mu\,\partial_rv_x\big|_{r=R} + O(\epsilon_w^{2}) = -2\pi(\zeta+2)\,\mu\,u = -K_R\,\mu\,\frac{Q}{A}.$$ EQN{eq:A1}

For the Brinkman term, ([@eq:perm]) with $\mathbf{n}=\mathbf{e}_x$ gives $(\mathsf{K}^{-1})_{xx}=1/\kappa_{\parallel}$ and $(\mathsf{K}^{-1})_{xr}=n_xn_r(\kappa_{\parallel}^{-1}-\kappa_{\perp}^{-1})=0$. Thus

$$-\int_S\mu\,\phi_v\left(\mathsf{K}^{-1}\right)_{xj}v_j\,\mathrm{d}S = -\frac{\mu}{\kappa_{\parallel}}\int_S\phi_v\,v_x\,\mathrm{d}S,$$ EQN{eq:A2}

and $\kappa_{\perp}$ does not appear in the axial balance at all; it enters only the radial balance, which at leading order reduces to $\partial_rp=0$.

*A.3 Parallel-path closure.* Let the thrombus be a mural deposit of area $\phi A$ adjacent to the wall, with $\phi_v$ equal to the clot solid fraction inside it and zero in the open lumen of area $A_l=(1-\phi)A$. Under a common axial pressure gradient, the quasi-steady balance in the lumen, with the wall friction of ([@eq:A1]) applied to a vessel of area $A_l$, gives $A_l\partial_xp=-K_R\mu q_l/A_l$, so $q_l=-G_l\partial_xp$ with $G_l=A_l^{2}/(K_R\mu)$. In the clot, Darcy's law with the effective permeability $\kappa_{\parallel}$ gives $q_c=-G_c\partial_xp$ with $G_c=\kappa_{\parallel}\phi A/\mu$. The total resistive force per unit length is then $-(A_l+\phi A)\partial_xp=AQ/G$ with $G=G_l+G_c$, which is the right-hand side of ([@eq:mom1]) multiplied by $\rho$. The dissipation rate per unit length is $q_l^{2}/G_l+q_c^{2}/G_c=Q^{2}/G$, since $q_l=QG_l/G$ and $q_c=QG_c/G$.

*A.4 Phase-field reduction.* Integrate ([@eq:CH3]) over $S$ with the natural boundary conditions $n_iM_{ij}\partial_j\mu_\phi=0$ and $n_i\Gamma_{ij}\partial_j\phi=0$ on the wall. If $\mu_\phi$ is uniform over the cross-section at leading order and $\phi$ is interpreted as the cross-sectional occupancy, the transverse divergence terms integrate to zero and the axial terms give ([@eq:CH1]) with $M=M_{xx}$ and $\kappa_\phi=\Gamma_{xx}$. The uniformity of $\mu_\phi$ over the cross-section is an assumption on the averaged field, so ([@eq:CH1]) should be regarded as a constitutive postulate whose tensorial origin identifies which material components are accessible to a one-dimensional model.

# Appendix B. Proof of Proposition 1

With $\alpha=1$, write ([@eq:mom1]) as $\partial_tQ=-\partial_x(Qu)-(A/\rho)\partial_xp-(A/\rho)Q/G$. For the kinetic energy density $e_k=\rho Q^{2}/(2A)$,

$$\partial_te_k = \rho u\,\partial_tQ - \tfrac{1}{2}\rho u^{2}\,\partial_tA = -\rho u\,\partial_x(Qu) - Q\,\partial_xp - \frac{Q^{2}}{G} + \tfrac{1}{2}\rho u^{2}\,\partial_xQ,$$ EQN{eq:B1}

using ([@eq:mass1]). Since $-\rho u\,\partial_x(Qu)+\tfrac12\rho u^{2}\partial_xQ=-\partial_x(\tfrac12\rho u^{2}Q)$, ([@eq:B1]) becomes $\partial_te_k=-\partial_x(\tfrac12\rho u^{2}Q)-Q\partial_xp-Q^{2}/G$. For the elastic energy, $\partial_t\Pi(A)=(p-p_0)\partial_tA=-(p-p_0)\partial_xQ$. Adding, and using $-Q\partial_xp-(p-p_0)\partial_xQ=-\partial_x[Q(p-p_0)]$,

$$\partial_t\left(e_k+\Pi\right) + \partial_x\mathcal{P} = -\frac{Q^{2}}{G}.$$ EQN{eq:B2}

Integrating over $(0,L)$ gives ([@eq:Ebal]), and the partition $Q^{2}/G=q_l^{2}/G_l+q_c^{2}/G_c$ of Appendix A.3 separates $\mathcal{D}_v$ and $\mathcal{D}_{\mathrm{th}}$. Both are non-negative because $G_l,G_c\ge0$; where $G_c=0$ (no thrombus) the clot term is absent. For the unforced case, ([@eq:wk]) gives $\mathcal{P}(L)=Q(p_C-p_0)+R_1Q^{2}+\tfrac12\rho u^{2}Q$; with $p_0=p_v$ for simplicity, $\frac{\mathrm{d}}{\mathrm{d}t}\tfrac12C(p_C-p_v)^{2}=(p_C-p_v)Q-(p_C-p_v)^{2}/R_2$, which yields the stated decay when the inlet power vanishes and the outlet kinetic flux is neglected. The discrete residual monitored in Section 6.1 is $r(t)=\mathcal{E}(t)-\mathcal{E}(0)-\int_0^{t}[\mathcal{P}(0)-\mathcal{P}(L)-\mathcal{D}_v-\mathcal{D}_{\mathrm{th}}]\,\mathrm{d}t'$, normalised by the cumulative inlet work $\int_0^{t}\mathcal{P}(0)\,\mathrm{d}t'$.

# Appendix C. Proof of Proposition 2

Consider a core field in advective form, $\partial_tc+u\,\partial_xc-A^{-1}\partial_x(AD\partial_xc)=R^{c}(c)+(P_lk_m/A)(c_w-c)$, on $(0,L)$ with inflow data in the admissible set and zero-gradient outflow. Let $m(t)=\min_xc$. If $m$ reaches zero at an interior point $x^{*}$ at time $t^{*}$, then $\partial_xc=0$ and $\partial_{xx}c\ge0$ there, so the transport and dispersion terms are non-negative; the exchange term is non-negative because $c_w\ge0$; and $R^{c}(0)\ge0$. A standard perturbation argument (applying the reasoning to $c+\delta e^{\lambda t}$ for small $\delta>0$ and suitable $\lambda$) then shows that $c$ cannot become negative. At an inflow boundary $c$ takes admissible data, and at an outflow boundary the zero-gradient condition reduces the argument to the interior case. The same argument applies to each layer field in ([@eq:wall]), whose production terms $J_{10}$, $J_2$, $J_5$ and $\mathcal{A}(1-a^{w})$ are non-negative at zero. The upper bound $a,a^{w}\le1$ follows by applying the argument to $b=1-a$, whose production term $(k_d+k_{\mathrm{cap}}s)a+w_P(\cdot)$ is non-negative at $b=0$, and the bound $e_5^{w}\le S_5m$ follows because $C_5=0$ there. For the explicit discretisation of Section 5, the update of each variable is a non-decreasing function of the neighbouring values with non-negative weights when $\nu_i+\delta_i^{+}+\delta_i^{-}+\Delta t\,\varkappa_i\le1$, where $\nu_i$ is the advective Courant number, $\delta_i^{\pm}=DA_{i\pm1/2}\Delta t/(A_i\Delta x^{2})$ and $\varkappa_i$ is the largest loss rate; at baseline the left-hand side is below 0.05.

# Appendix D. Proof of Proposition 3 and of the averaging bound

*Ignition.* At the injury centre ($\chi=1$, $\phi=0$), with zymogens in excess and the core concentrations negligible, ([@eq:wall]) for $(e^{w}_{10},e^{w}_2)$ has loss rates $L_{10}$ and $L_2$ of order 1 s$^{-1}$, whereas Va changes at rates of order $k_{5d}=5\times10^{-3}$ s$^{-1}$. On the slow time, Xa and thrombin are therefore slaved: $e^{w}_{10}=e^{0}_{10}$ and $e^{w}_2=m_{\mathrm{PRO}}[\mathrm{PRO}]/L_2=G_2\,e^{w}_5+O((e_5^{w})^{2})$, with $G_2$ from ([@eq:G2]). Substituting into the Va equation, with $C_5=1+O(e_5^{w})$,

$$\partial_\tau e^{w}_5 = \left(m_{5,2}G_2 - k_{5d}\right)e^{w}_5 + \theta_0\,m_{5,10}\,e^{0}_{10} + O\!\left((e^{w}_5)^{2}\right) = \lambda\,e^{w}_5 + b_5 + O\!\left((e^{w}_5)^{2}\right).$$ EQN{eq:D1}

Since $m_{5,2}G_2=k_{5d}\mathcal{R}_T^{2}$, $\lambda=k_{5d}(\mathcal{R}_T^{2}-1)$, which proves (i). Solving the linear equation with $e^{w}_5(0)=0$ gives $e^{w}_5=(b_5/\lambda)(e^{\lambda\tau}-1)$ and $e_2^{w}=G_2e^{w}_5$; setting $e^{w}_2=e^{\dagger}_2$ gives ([@eq:lag]), which proves (ii). For (iii), $\mathcal{R}_T=1$ requires $q_{10}=1/\mathcal{G}$, that is $e^{0}_{10}=K_c/(\mathcal{G}-1)$, and $e_7=e^{0}_{10}L_{10}/(k_{\mathrm{TF}}m_{10})$ with $\mathrm{TF}=h\,e_7$; a solution with $q_{10}<1$ exists only if $\mathcal{G}>1$. $\mathcal{R}_T$ is the spectral radius of the $2\times2$ next-generation matrix $K=FV^{-1}$ of the loop, with transmission entries $m_{5,2}$ (thrombin to Va) and $m_{\mathrm{PRO}}\theta_0q_{10}$ (Va to thrombin) and losses $k_{5d}$ and $L_2$, and the equivalence of the signs of $\lambda$ and $\mathcal{R}_T-1$ is the two-variable case of Theorem 2 of [@vdDW2002], which rests on the M-matrix theory of [@BP1994].

*Averaging.* Write the coupled system as $\partial_t\mathbf{U}=\mathcal{N}(\mathbf{U},\mathbf{Z},t)$ for the fast fields and $\partial_t\mathbf{Z}=\varepsilon\,\mathcal{G}_Z(\mathbf{Z},\mathbf{U})$ for the slow fields, where $\mathcal{G}_Z$ is the right-hand side of ([@eq:avg]) scaled by the growth rate. For frozen $\mathbf{Z}$, the forced fast system has an exponentially attracting $T_c$-periodic solution $\mathbf{U}^{*}(t;\mathbf{Z})$, which our simulations reach within three cycles. Under these conditions the averaging theorem for systems with a slowly varying parameter [@SVM2007] gives $|\mathbf{Z}(t)-\bar{\mathbf{Z}}(t)|=O(\varepsilon)$ on time intervals of length $O(1/\varepsilon)$, where $\bar{\mathbf{Z}}$ solves ([@eq:avg]). Replacing $\varepsilon$ by $\Lambda\varepsilon$ leaves ([@eq:avg]) unchanged when written in $\tau=\Lambda t$ and changes the error bound to $O(\Lambda\varepsilon)$. The window averaging of Section 5 introduces an additional splitting error of order $\Lambda\varepsilon\,\Delta t_w/T_c$. Both errors are tested in Section 6.1.

# Appendix E. Lumped transfer function

For a segment much shorter than the pulse wavelength, integrate ([@eq:mom1]) over $(0,L)$ and linearise about the cycle-mean state. The pressure drop across the segment is $p(0)-p(L)=R_sQ+\mathcal{L}_s\partial_tQ$, with $R_s=\int_0^{L}G^{-1}\,\mathrm{d}x$ and $\mathcal{L}_s=\rho\int_0^{L}A^{-1}\,\mathrm{d}x\approx$ {{Ls}} Pa s$^{2}$ m$^{-3}$. At the fundamental frequency, $\omega_1\mathcal{L}_s$ is about {{Ls_frac}}% of $|Z_{\mathrm{wk}}(\omega_1)|$, and it is neglected. Combining with the Windkessel impedance $Z_{\mathrm{wk}}(\omega)=R_1+R_2/(1+i\omega R_2C)$ gives ([@eq:tf]). Writing $R_s=R_{s,0}+\Delta R$, where $R_{s,0}$ is the resistance of the healthy segment, the ratios of the mean flow and of the first-harmonic amplitude to their values before thrombus formation are

$$\frac{\bar Q}{\bar Q_0} = \frac{R_{s,0}+R_1+R_2}{R_{s,0}+\Delta R+R_1+R_2},\qquad \frac{|\hat Q_1|}{|\hat Q_{1,0}|} = \frac{\left|R_{s,0}+Z_{\mathrm{wk}}(\omega_1)\right|}{\left|R_{s,0}+\Delta R+Z_{\mathrm{wk}}(\omega_1)\right|}.$$ EQN{eq:E1}

Because $|Z_{\mathrm{wk}}(\omega_1)|<R_1+R_2$, the second ratio falls faster than the first. The compliance of the segment itself, $C_s=\int_0^{L}\partial A/\partial p\,\mathrm{d}x\approx$ {{Cs}} m$^{3}$ Pa$^{-1}$, is about {{Cs_frac}} of $C$ and is neglected in ([@eq:E1]); its effect is assessed by comparison with the full model.

# Appendix F. Lévêque exchange and the reduced network

*F.1 Lévêque coefficient.* Near the wall $u\simeq\dot\gamma_w y$. Downstream of the leading edge of a patch on which the concentration differs from the bulk, the steady boundary-layer equation $\dot\gamma_wy\,\partial_xc=D\,\partial_{yy}c$ has the similarity solution $c=c_w+(c_\infty-c_w)\,g(\eta)$ with $\eta=y\,(\dot\gamma_w/9Dx)^{1/3}$ and $g(\eta)=\Gamma(4/3)^{-1}\int_0^{\eta}e^{-s^{3}}\,\mathrm{d}s$ [@Leveque1928; @Deen2012]. The local mass-transfer coefficient is

$$k(x) = \frac{D}{\Gamma(4/3)}\left(\frac{\dot\gamma_w}{9Dx}\right)^{1/3} = 0.538\left(\frac{\dot\gamma_wD^{2}}{x}\right)^{1/3},$$ EQN{eq:F1lev}

and its average over $0<x<\ell_m$ is $\tfrac32\times0.538=0.807$ times $(\dot\gamma_wD^{2}/\ell_m)^{1/3}$, which is ([@eq:leveque]). We take $\ell_m$ equal to the length of the injured region. For an unsteady shear the boundary layer adjusts on the time scale $(\ell_m^{2}/(\dot\gamma_w^{2}D))^{1/3}$, which is about {{lev_t}} s at baseline and therefore comparable to the cardiac period $T_c=1$ s. Evaluating ([@eq:leveque]) with the instantaneous shear, as we do, is a quasi-steady approximation: the true exchange rate lies between the quasi-steady value and the value evaluated at the cycle-mean shear magnitude, which is the limit of a boundary layer too slow to follow the pulse. The two evaluations bracket $\mathcal{R}_T$ and $\mathrm{TF}^{*}$, and Section 6.3 reports both.

*F.2 Reduced network.* Linearising the network of [@LF2011] about the initiation state, with the tenase loop ($e_2\to e_8\to e_{10}\to e_5\to e_2$), the Xa–VIIIa loop and the platelet loop ($e_2\to P_a\to e_5$) retained, gives a non-negative next-generation matrix whose spectral radius exceeds $\mathcal{R}_T$ of ([@eq:RT]) by 1.2–1.6% over the shear range considered, because the entries that close the tenase and platelet loops are proportional to the initial Va and VIIIa concentrations, which vanish at the initiation state. The spectral radius of a non-negative matrix is at least that of any principal submatrix [@BP1994], so ([@eq:RT]) is a lower bound that is nearly attained; the reduced network of Section 3.3 is therefore sufficient for ignition and for the thrombin generation that drives growth.
