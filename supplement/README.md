# Version 6 active verification

See [v6/README.md](v6/README.md) for explicit count regression checks, exact randomization controls, current logs and precise background source provenance. All older sections below are retained as historical notes.

---

# Version 5 active verification

See [v5/README.md](v5/README.md) for source correspondence, capacity checks, the independent canonical-child control and version-specific logs. The earlier guide below is retained as history.

---

# Current verification guide

Version 4 uses the root ../verify.py as the active journal verifier; refer to [v4/README.md](v4/README.md) for its boundary fixtures and prior replay records. The v3 logs are archived under v3/. The older v2 material below is retained unchanged as historical corroboration, not as a current verifier claim.

---

# Additional independent checks for version 2

The already certified root Python replay and its certxiv.json are unchanged. This supplement makes available the C++ enumeration previously described in v1, the additional independently developed checks, and their original/recheck outputs. All data are mathematical constants specified in the paper. No external package or network is needed for these computations.

From the repository root:
- `python3.12 -B verify.py` checks all 44 exact budget optima against the embedded table and directly checks rational witnesses and two small models.

From this directory:
- `g++ -std=c++17 -O3 exact.cpp -o exact && ./exact > reproduced-exact.out`
- `diff -u <(grep -v '^elapsed_seconds' exact.out) <(grep -v '^elapsed_seconds' reproduced-exact.out)` in Bash, to compare all 44 rows, every witness and individual/binary results; time is hardware-dependent.
- `g++ -std=c++17 -O3 independent/general.cpp -o general && ./general > reproduced-general.out`
- `diff -u independent/general.result reproduced-general.out`
- `python3.12 -B independent/verify_fisher.py` verifies the upper bound and a rational witness via translation orbits without relying on the full C++ table.

Original and freshly reproduced outputs are included. They match exactly except elapsed time. Independent implementations share the same mathematical recurrence, so this is a computation cross-check, not an independent analytical proof. The source uses only public mathematical constants and independently generated code. See the source attribution in the main README and the source-evidence file. CC0-1.0 applies to our original code and documentation, not Nilsson’s source work.
