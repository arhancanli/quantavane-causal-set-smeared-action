Programs for "The path sum over all causal sets with the smeared action" (Arhan Canli, Quantavane), version 1.0

Python 3.9 or newer, no further packages. Run everything inside this folder. Each program needs one or two seconds on one core of a laptop.
Each program stops with an error if a check fails; otherwise its last line is RESULT ALL CHECKS PASSED.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
The programs test finitely many small cases. The theorems are about very large n and cannot be seen at any n that can be computed;
the proofs are in the paper and do not depend on the programs.

smeared_action.py          the function f_d(m, eps), intervals, and a list of all naturally labelled partial orders; used by the others

1. python3 check_action.py
   The definition of the smeared action for d = 2 and d = 4 (Section 2 of the paper), in exact fractions: the printed formulas for f_d, and
   that the smeared action is the mean of the action without smearing over random suborders, for all naturally labelled orders with at most
   4 elements and two orders with 7 elements. Lemma 8 (f_d is a superposition of powers) in floating-point arithmetic.
   python3 check_action.py --wrong uses f_d with an index shifted by one. This run must fail, and it does.

2. python3 check_switching.py
   Lemma 10 (switching with a tail), straight from the definitions: all naturally labelled orders with 5 elements and all splits, and random
   orders with four layers and up to 15 elements in which all kinds of disturbed intervals occur.
   Controls: if condition (b1) or condition (b2) is left out there must be counterexamples, and there are.

3. python3 check_sums.py
   The path sums over all labelled orders, naturally labelled orders and isomorphism classes with n <= 6, from the definition of the smeared
   action in d = 4. The numbers of orders agree with the known ones (sequences A001035, A006455, A000112 of the OEIS). A second method
   gives the same sums for labelled orders up to n = 5 and for classes up to n = 4.

4. python3 check_three_layers.py
   The bound for one element of the middle layer in the proof of Proposition 13, with a control; Proposition 13 for one element in the lowest and one or two
   in the highest layer; the constant 14 in Lemma 12.
