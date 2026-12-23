Ancillary files for
A. Hewitt, The Born rule without probabilities (2026).

The script's docstring gives the details.

  born_rule_check.py       checks the identities that the proofs use and the examples of the paper, on
                           random data in exact arithmetic: over Q, Q(i) and the rational quaternions,
                           over the rational quaternions with a second involution, for which not every
                           value of the form is central, over Q(sqrt 2), and over polynomials in t.
  born_rule_check_run.txt  the recorded output of the script, without and with --mutate.

Statement map

  Section 2.2, equation (1)    A1 to A3: the state that the exclusion of a state b leaves of v is implied
                               between v and every u that excludes b; (1) holds exactly when the state
                               that the exclusion of z leaves excludes u; the order of the two ends does
                               not matter.
  Section 2.2, example         R: x = (1,1,1) and y = (1,1,-1), with the probabilities in Section 7.
  Lemma 3.1                    T1: a turned step has the right angle (3), its point is implied, and the
                               chain law (2) holds; T2: the state y is implied between x and m.
  Remark 3.3                   G: the weights 1/10, 4/10 and 1/4, and the implied state u x u.
  Section 4.1, projections     A4: (1) is P_y P_z P_x = P_y P_x.
  Section 4.1, amplitudes      B1 to B3: they do not depend on representatives, they multiply when one
                               return follows another, and implied states do not change them.
  Corollary 2                  C1, C2: the amplitude of the return in its proof and of a return read
                               backwards; exchange and reverse over Q, Q(i) and the quaternions.
  Lemma 4.4                    N1: the six moves in its proof with (12), and the two inequalities.
  Lemma 4.5                    N2: the implied states in part (i) of its proof.
  Section 4.6, equation (13)   A1.
  Section 5.4                  D1 to D3: the amplitude of a single detour, the state y', the return of
                               Step 1 and the values of the form in Step 3.
  Section 5.6                  E: the weights 1/(4+2 sqrt 2) and 1/2 under both embeddings.
  Section 6                    F1, F4, F5 and F6: the rankings for (R1), (R4), (R5) and (R6).
  Theorems 1 to 3              not checked: the script runs on finite samples and tests no proof.

The script uses exact arithmetic and needs only the Python 3 standard library. Run it from this
folder:

  python3 -I -B born_rule_check.py
  python3 -I -B born_rule_check.py --mutate

With --mutate it also runs twelve altered versions of the claims it checks: interchanged factors in (13)
and in the product of two amplitudes, returns over the quaternions that can always be exchanged, returns
over Q(i) that always equal their reverse, a missing involution in Step 1, a missing square root in (12),
a turned step without loss, an order that is not kept, two probabilities that are not equal, the chain
law for 3p^2-2p^3, a wrong weight in Remark 3.3, and one embedding in place of two. Each must be
detected; the recorded run includes this.
