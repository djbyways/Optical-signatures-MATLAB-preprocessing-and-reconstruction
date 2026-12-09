Optical signatures: MATLAB preprocessing and reconstruction

 PURPOSE
 -------
 This script collects the MATLAB-side calculations that were actually used
 in the manuscript:
 "Optical signatures of nanoparticle surface-layer formation in evaporating
 levitated suspension microdroplets"
 by G. Derkachov and D. Jakubczyk.
 It deliberately separates the final analysis path from older exploratory 
 calculations.
 Collection, ordering and some commenting were done with ChatGPT 5.6
 using the original messy scripts by the above authors and others - see
 the dependency scripts. If something fails to work, please contact us
 at jakub@ifpan.edu.pl, derkaczg@ifpan.edu.pl

All the programming work was carried out as part of research at the Institute of Physics of the Polish Academy of Sciences.

 The calculations are:
   1) reconstruction of the total NP number N from the electrodynamic weighing (fit);
   2) mass-equivalent radius r_m(t) and liquid mass;
   3) reconstructed excess volume, protruded-NP equivalent fraction alpha,
      and effective emerged-layer number N_shell(t);
   4) Mie-based blue/red normalization over the experimental azimuthal FoV;
   5) optical factors P(x_lambda,sigma), rho_lambda and eta_lambda;
   6) radius-dependent Mie curves for the droplet-dominated contribution.

 The final common intensity scaling and the construction of the complete
 semi-empirical curves shown in the manuscript were carried out in Origin.

 IMPORTANT DISTINCTION
 ---------------------
 Some auxiliary calculations are kept for traceability,
 but they are NOT all part of the final state-variable reconstruction used
 in the manuscript. In particular, the legacy geometrical r_1st_shell and
 N_surf estimates must not be confused with the manuscript definition of
 t_(1-shell), which is obtained from N_shell(t)=1.

 EXTERNAL DEPENDENCIES
 ---------------------
   Calculate_m.m <-- DOI 10.5281/zenodo.18619097

   GeneratePattern.m <-- https://github.com/djbyways/GeneratePattern/tree/Working-w/mex-on-CPU
   GeneratePatternPT.m

 GeneratePattern.m also calls two accelerated helper routines:
   Mie_pt_vector_mex_C
   Mie_ab_mex_omp
 If the compiled MEX versions are not available, pure-MATLAB fallback
 versions with the same names can be used. They are slower but sufficient
 for reproducing the calculations - see links to Mätzler MATLAB code below

   Q_Mie.m =  Mie.m  by Mätzler <-- https://github.com/garatbeo/Mie-Simulation-Maetzler-MATLAB-code
   Mie_ab.m 
   Mie_pt.m

 

 REQUIRED WORKSPACE INPUTS FOR ONE EXPERIMENTAL DROPLET
 ------------------------------------------------------
   Ustab   - DC stabilization-voltage trace
   r_opt   - optically measured droplet-radius trace
   a_NP    - NP radius [m]
   fit_NC  - fitted value of N*C expressed in um^3 (legacy fit convention)
   k_prim  - fitted proportionality coefficient such that k_prim*Ustab is
             expressed in m^3

 r_opt may be supplied in m, um, or nm and is converted to metres below.
 Ustab and r_opt must refer to the same sample positions in time.
