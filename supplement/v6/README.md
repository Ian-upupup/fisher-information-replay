# Version 6 verification guide
Use Python 3.12 or a compatible standard-library interpreter (the journal manifest sets the check and 120-second timeout, not Python version).
```sh
python -B verify.py
python -O -B verify.py
```
The root Python verifier explicitly requires the two exact full-scale orbit counts (4,335 nonempty representatives and 4,334 first-pair orbit keys), and all seven overlapping canonical pairs in each of two four-point controls. It compares the 44 computed values with the embedded table from a separately executed C++ enumeration, rather than executing that program. 
New exact controls: mixing two three-cell partitions with a shared cell preserves the conditional Fisher trace when cell identities are reported; flipping a parity-bit label by a fair independent coin yields trace three with the index and zero without it. Both checks evaluate weighted character derivatives by Fraction arithmetic. The proof for arbitrary fixed exogenous randomization is mathematical; these controls illustrate rather than generalize it.
Normal and optimized local logs are retained; both full runs were executed concurrently, so times are not comparable across different environments. The ten historical v1-v5 verification records are not certification of v6. Original auxiliary files and older verification receipts remain unchanged. The additional source evidence locates Barnes et al.'s score and trace identities precisely; no third-party original PDF is redistributed.
