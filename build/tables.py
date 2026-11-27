"""Tables 2 and 3 of the revised manuscript (generated from the solver's baseline parameters)."""
import sys, numpy as np
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver')
import model
P = model.baseline()

def sci(v, d=1):
    if v == 0: return '0'
    e = int(np.floor(np.log10(abs(v)))); m = v / 10**e
    if -2 <= e <= 3: return ('%.*g' % (d + 2, v))
    return r'$%.*f\times10^{%d}$' % (d, m, e)

def table2():
    r0 = np.sqrt(P['A0'] / np.pi)
    rows = [
        ('', '**Haemodynamics**', '', '', ''),
        ('$L$', 'segment length', '0.20', 'm', 'femoral scale'),
        ('$r_0$', 'reference radius', '3.0', 'mm', '[@Alastruey2012]'),
        ('$E,\\ h_w$', 'wall modulus, thickness', '0.8, 0.6', 'MPa, mm', '[@Alastruey2012]'),
        ('$\\rho,\\ \\mu$', 'blood density, viscosity', '1060, 3.5', 'kg m$^{-3}$, mPa s', '[@Form2003]'),
        ('$\\zeta$', 'velocity-profile exponent', '9', '–', '[@Alastruey2012]'),
        ('$p_0,\\ \\bar p,\\ \\Delta p$', 'reference, mean, pulse pressure', '10.67, 12.67, 5.33', 'kPa', 'physiological'),
        ('$T_c$', 'cardiac period', '1.0', 's', 'physiological'),
        ('$R_1,\\ R_2$', 'Windkessel resistances', '%s, %s' % (sci(P['R1']), sci(P['R2'])), 'Pa s m$^{-3}$', '$R_1=\\rho c_0/A_0$; [@West2009]'),
        ('$C,\\ p_v$', 'Windkessel compliance, venous pressure', '%s, 666' % sci(P['C']), 'm$^3$ Pa$^{-1}$, Pa', '[@West2009]'),
        ('$\\kappa_\\parallel$', 'clot permeability', sci(P['kappa']), 'm$^2$', '[@Wufsus2013; @Bershadsky2024]'),
        ('', '**Transport**', '', '', ''),
        ('$h$', 'wall-layer thickness', '3', 'µm', 'platelet diameter [@KF2001]'),
        ('$\\ell_m$', 'exchange length (injury length)', '10', 'mm', 'this work'),
        ('$D_E,\\ D_P$', 'diffusivity of enzymes, platelets', '%s, %s' % (sci(P['DE']), sci(P['DPL'])), 'm$^2$ s$^{-1}$', '[@LF2011]'),
        ('$D$', 'axial dispersion in the core', sci(P['D']), 'm$^2$ s$^{-1}$', 'this work'),
        ('', '**Kinetics**', '', '', ''),
        ('TF', 'tissue-factor density', '1.0', 'fmol cm$^{-2}$', '[@LF2011]'),
        ('$k_{\\mathrm{TF}},\\ m_{10}$', 'TF:VIIa activation of X', '1.15, 0.274', 's$^{-1}$, –', '[@LF2011]'),
        ('$m_{\\mathrm{PRO}}$', 'prothrombinase activation of II', '%.1f' % (P['kPRO'] * P['mPRO']), 's$^{-1}$', '[@LF2011]'),
        ('$m_{5,2},\\ m_{5,10}$', 'activation of V by IIa, by Xa', '%.4f, %.4f' % (P['m52'], P['m510']), 's$^{-1}$', '[@LF2011]'),
        ('$k_{\\mathrm{pla}},\\ e_2^{*}$', 'thrombin activation of platelets', '0.5, 1', 's$^{-1}$, nM', '[@LF2011]'),
        ('$k_{10,\\mathrm{in}}+k_{\\mathrm{TFPI}},\\ k_{2,\\mathrm{in}}$', 'effective inhibition of Xa, IIa', '0.14, 0.2', 's$^{-1}$', 'this work, after [@LF2011]'),
        ('$K_c$', 'membrane binding of Xa', '2.5', 'nM', 'this work'),
        ('$K_\\theta,\\ \\phi_0$', 'membrane saturation, adhered fraction', '0.02, 0.05', '–', 'this work'),
        ('$S_5$', 'Va site density at full packing', '332', 'nM', 'this work'),
        ('$k_{5d}$', 'Va inactivation', '0.005', 's$^{-1}$', 'this work'),
        ('$k_d,\\ k_{\\mathrm{cap}}$', 'platelet deactivation, capture', '0.1, 1', 's$^{-1}$', 'this work'),
        ('$k_s,\\ \\dot\\gamma_c,\\ n$', 'shear activation', '2, 2500, 4', 's$^{-1}$, s$^{-1}$, –', '[@Casa2015]'),
        ('', '**Thrombus**', '', '', ''),
        ('$k_g,\\ T_{50}$', 'growth rate, thrombin half-saturation', '0.05, 5', 's$^{-1}$, nM', 'illustrative'),
        ('$k_e,\\ \\tau_e$', 'erosion rate, threshold stress', '0.01, 25', 's$^{-1}$, Pa', 'illustrative, after [@Wang2024]'),
        ('$D_\\phi,\\ \\ell$', 'redistribution diffusivity, interface length', '%s, 2' % sci(P['Dphi']), 'm$^2$ s$^{-1}$, mm', 'illustrative'),
        ('', '**Numerics**', '', '', ''),
        ('$N,\\ \\Delta t_w$', 'cells, averaging window', '200, 0.01', '–, s', 'Section 6.1'),
        ('$\\Lambda_{\\max},\\ \\epsilon_\\Lambda$', 'maximum acceleration, tolerance', '20, 0.05', '–', 'Section 6.1'),
    ]
    out = ['**Table 3.** Parameters at baseline. "This work" marks effective constants of the reduced network; "illustrative" marks constants of the phenomenological thrombus law, which are not fitted to data.', '',
           '| Symbol | Meaning | Value | Units | Source |', '|:----------|:-----------------------|:-------------|:------------|:--------------|']
    out += ['| %s | %s | %s | %s | %s |' % r for r in rows]
    return '\n'.join(out)

def table3(gmean, wE, RT=0.0, Bb=0.0):
    Q = 4.24e-6; u = Q / P['A0']; r0 = np.sqrt(P['A0'] / np.pi); nu = P['mu'] / P['rho']
    rows = [
        ('Wavelength ratio', '$c_0T_c/L$', '%.0f' % (P['c0'] * P['Tc'] / P['L']), 'segment is acoustically short'),
        ('Womersley number', '$r_0\\sqrt{\\omega/\\nu}$', '%.1f' % (r0 * np.sqrt(2 * np.pi / P['Tc'] / nu)), 'inertia matters within the cycle'),
        ('Reynolds number', '$2r_0\\bar u/\\nu$', '%.0f' % (u * 2 * r0 / nu), 'laminar'),
        ('Injury transit time', '$2w_x/\\bar u$', '%.3f s' % (2 * P['wx'] / u), 'core species pass the injury in a fraction of a cycle'),
        ('Axial Péclet number', '$\\bar uL/D$', '%.0f' % (u * P['L'] / P['D']), 'axial dispersion negligible'),
        ('Layer exchange time', '$1/w_E$', '%.2f s' % (1 / wE), 'Xa and IIa slaved to Va'),
        ('Prothrombinase Damköhler number', '$m_{\\mathrm{PRO}}/w_E$', '%.0f' % (P['kPRO'] * P['mPRO'] / wE), 'thrombin generation fast relative to washout'),
        ('Va time scale', '$1/k_{5d}$', '%.0f s' % (1 / P['k5d']), 'slow chemical variable'),
        ('Growth parameter', '$\\varepsilon=k_gT_c$', '%.2f' % (P['kg'] * P['Tc']), 'thrombus is slow (averaging)'),
        ('Phase-field length ratio', '$\\ell/(2w_x)$', '%.1f' % (P['ell'] / (2 * P['wx'])), 'interface resolved by the injury'),
        ('Thrombotic reproduction number', r'$\\mathcal{R}_T$, eq. ([@eq:RT])', '%.2f' % RT, 'thrombin is generated if $\\mathcal{R}_T>1$'),
        ('Erosion number', r'$\\mathrm{Er}=k_e/k_g$', '%.2f' % (P['ke'] / P['kg']), 'with Sa, sets plateau occupancy and regime'),
        ('Shear-activation number', r'$\\mathrm{Sa}=k_s/k_{\\mathrm{pla}}$', '%.0f' % (P['ks'] / P['kpla']), 'raises plateau occupancy'),
        ('Shear-stress number', r'$\\mathrm{S}_0=\\tau_{w,0}/\\tau_e$', '%.3f' % (P['mu'] * gmean / P['taue']), 'healthy wall far below erosion threshold'),
        ('Blockage number (30 min)', r'$\\mathcal{B}$, eq. ([@eq:block])', '%.2f' % Bb, 'mean flow falls by the factor $1/(1+\\mathcal{B})$'),
    ]
    out = ['**Table 4.** Dimensionless groups at baseline (cycle-mean wall shear rate at the injury %.0f s$^{-1}$).' % gmean, '',
           '| Group | Definition | Value | Consequence |', '|:-------------------|:-------------------|:--------|:------------------------------|']
    out += ['| %s | %s | %s | %s |' % r for r in rows]
    return '\n'.join(out).replace('\\\\', '\\')
