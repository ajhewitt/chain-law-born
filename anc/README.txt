Ancillary files for
A. Hewitt, The Born rule without probabilities (2026).

The script's docstring gives the details.

  born_rule_check.py       checks the identities that the proofs use and the examples of the paper, on
                           random data in exact arithmetic: over Q, Q(i) and the rational quaternions,
                           over the rational quaternions with a second involution, for which not every
                           value of the form is central, and over Q(sqrt 2).
  born_rule_check_run.txt  the recorded output of the script, without and with --mutate.

Statement map

  Section 2.2, equation (1)    A1 to A3: an implied state satisfies (1); (1) holds exactly when the state
                               is what an exclusion leaves; the order of the two ends does not matter.
  Section 2.2, projections     A4: (1) is P_y P_z P_x = P_y P_x.
  Section 1, example           R: r = (1,1,1) and a = (1,1,-1).
  Section 3.3, amplitudes      B1 to B3: they do not depend on representatives, they multiply when one
                               return follows another, and implied states do not change them.
  Section 3.4, equation (9)    A1.
  Section 3.4, D^x             C1: the amplitude of the return through e+w and e+w lambda.
  Lemma 10                     C2: the return in its proof, for N = 2 and N = 3.
  Section 3.8                  D1 to D3: the amplitude of a single return, the state y', the return of
                               Step 1 and the values of the form in Step 3.
  Theorem 5, example           E: the weights 1/(4+2 sqrt 2) and 1/2 under both embeddings.
  Section 4, the five rules    F1 to F5, one part for each rule.
  Remark 16                    G: the weights 1/10, 4/10 and 1/4, and the implied state u x u.
  Theorems 1 to 6              not checked: the script runs on finite samples and tests no proof.

The script uses exact arithmetic and needs only the Python 3 standard library. Run it from this
folder:

  python3 -I -B born_rule_check.py
  python3 -I -B born_rule_check.py --mutate

With --mutate it also runs ten altered versions of the claims it checks: interchanged factors in (9),
in the product of two amplitudes and in the return of Section 3.4, a missing involution in Step 1, two
ties that do not hold, the 3-adic claim for a form with isotropic vectors, the chain law for 3p^2-2p^3,
a wrong weight in Remark 16, and one embedding in place of two. Each must be detected; the recorded run
includes this.
