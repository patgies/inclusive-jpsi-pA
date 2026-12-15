CGC suppression for the Lindblad transport: Pb+Pb, 5.02 TeV, y = 0, k_T factorization
====================================================================================

What is new
-----------
- Alternative to the y = 0 files sent before (R_PbPb_5020_y0_*, R_PbPb_ccbar_5020_y0_*).
- Previous calculation (collinear-CGC hybrid): one Pb with a collinear gluon PDF x EPPS21,
  the other with CGC dipoles.
- This calculation (k_T factorization): both Pb with the CGC, no nPDF.
  One Pb -> unintegrated gluon distribution (keeps the gluon k_T);
  the other -> dipoles.
- Why: at y = 0 both Pb are at small x (x = m_T/sqrt(s) = 6e-4 to 2e-3 for pT < 10 GeV).

Formulas
--------
- J/psi:  arXiv:1309.7337 (Kang, Ma, Venugopalan); channels weighted with the LDMEs
- c cbar: arXiv:1308.1258 (Fujii, Watanabe); open pairs, all colours and spins,
          large Nc; pT = momentum of the pair

How to use
----------
- A*T in fm^-2 (T normalized to A).
- At a point s (from the midpoint between the two centres, b = impact parameter):
      S(s) = S(A*T_A(|s + b/2|), A*T_B(|s - b/2|))      read from the matrix
- J/psi:       use S^sh(s,b) = S(A*T_A(|s+b/2|), A*T_B(|s-b/2|)) directly,
                as the pT-integrated matrix below.
- c cbar:      N_ccbar(s) = N_coll(s) S_ccbar(s) sigma_ccbar/sigma_pp.
- Symmetric:   already averaged over which Pb is dilute and which dense.
- Range:       A*T from 2.21 down to 0.60 fm^-2 (~6.3 fm from the centre).
               Below 0.60 the nucleus is thinner than a proton: not computed.
               In our plots we use the value at 0.60 there (S ~ 1 when both are thin).
               -> b > 10 fm (peripheral) is not really computed.

Files
-----
PbPb_5020/kt_S_PbPb_5020_y0.dat          J/psi
PbPb_5020/kt_S_PbPb_ccbar_5020_y0.dat    c cbar pairs
    two 17 x 17 matrices S(A*T_A, A*T_B), separated by an empty line:
      block 1: integrated over 0 < pT < 10 GeV   <- use this one
      block 2: pT = 2 GeV
    rows = A*T_A, columns = A*T_B (values in the header)

kt_vs_collinear_PbPb_5020_y0.pdf
    R_AA^CNM (no hot medium), comparing this k_T calculation with the previous
    collinear-CGC hybrid calculation (EPPS21 x CGC):
    b = 0 vs pT, and pT-integrated vs b.
