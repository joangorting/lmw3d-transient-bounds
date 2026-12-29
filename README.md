# lmw3d-transient-bounds v1.0.0 RC2

Anders Houlberg · [Paper](paper/main.pdf) · [Results](results/summary.json) · [Model and prior work](PRIOR_ART.md) · [Proof and trust boundary](PROOF.md)

On the 4×4 radial mesh with 40 layers, the certified continuous-time
peak is **[1.7053555607, 1.7054481748]**, with all maximizers in
**[20.778, 20.866] s**. Relative power at 60 s is
**[0.3849781341, 0.3850342902]**. All seven Ants comparisons pass.
The largest relative discrepancy bound is 0.434% at 30 s.
The initial k interval **[0.999540787095, 0.999540787100]** is about 11.9 pcm
below the Ants value 0.99966.

In the uncertified 40-layer probe, the step from 4×4 to 8×8 changed
k from 0.9995408 to 0.9995386. This single observation cannot establish
monotone convergence or rule out residual radial discretization error.

Independent constant withdrawal and insertion speeds from 2.85 to
3.15 cm/s give a peak hull of **[1.6343951665, 1.7794930365]**.
The common-time envelope has width at most 0.2269655167. This
sensitivity range includes a shared speed and the withdrawal-only
subfamily with insertion fixed at 3 cm/s. Each bank keeps its chosen
speed until it stops.

Smith (1979), Fig. A4-13, shows composition 2 in all nine upper
rod columns from 180 to 200 cm. The other upper cells and the entire
lower reflector use composition 4. Both power sums include the fixed
fissionable segments at their own volume. The Opus audit checked the
radial map in Fig. A4-12 and every entry of Table A4-14 against the scan.
See [source notes](PRIOR_ART.md) for the scope of those checks.

These results carry no spatial PDE error guarantee and have no operational
or licensing use. Lean proves conditional lemmas and scalar checks.
[PROOF.md](PROOF.md) details the external verification steps.

## Offline replay

Use the supplied verify_all.sh on Apple Silicon macOS with Apple Clang,
the system time utility, an existing local Python environment matching
requirements.txt, the six binaries pinned in lean/tools.tsv, and Tectonic
0.17.0 with the TeX bundle already cached. The build host uses Python
3.12.16. Set LMW_DEPS to the Python environment root and LEAN_BIN to the
directory containing the pinned binaries if the defaults differ.
No package installation or network operation is part of verification.
Allow about 16 GB of temporary disk and tens of minutes for a complete run.

    ./verify_all.sh

The six stages check the inventory and summary links, replay four Lean
runs on three kernels, rebuild the PDF twice, regenerate all trajectories
and stream them through the checkers, run negative controls twice and
recheck the inventory. The release tree remains unchanged. One process
per trajectory generates an untrusted sequence of collocation controls.
Two generators may run concurrently. A separate reader checks one spool
at a time under each implementation. Temporary streams are deleted.
The runner sums the two largest generator RSS measurements and the
largest verifier measurement and enforces a 1.95 GB numerical child cap.
The 8×8 probe runs separately. OMP_NUM_THREADS is 2 and BLAS uses one thread.

## Evidence map

* GATES.md records the thresholds fixed before the numerical runs.
* results/R-L.init stores the dyadic criticality witnesses for radial
  subdivision R and L layers. To re-propose a witness independently of
  replay, use e.g. python3 -B propose.py init 4 40 /tmp/new-witness.init.
  Replay verifies the supplied witnesses directly.
* results/R-L-H-mode.bounds gives each verified time piece. H is the
  rod averaging depth in cm. Modes nom, bar, low, high denote nominal,
  26.7 s withdrawal, slow withdrawal with fast insertion, and the opposite
  corner. The first five integers are start tick, end tick, cumulative
  cost in trillionths, running maximum cost disagreement in trillionths
  and running maximum raw power disagreement in ten-billionths.
  Eight lower then eight upper degree-seven controls follow in
  ten-billionths. A second contains 2394000000 ticks. family.bounds
  contains the two time ticks followed directly by the lower and upper
  blocks on the common partition.
* summary.json uses the same power scale, k in trillionths, maximizing
  time bounds in milliseconds and overlap share in millionths. The
  8×8 and matching 4×4 half-second probes are in probe.txt and excluded
  from the certificate.
* results/tamper.txt gives the exact expected error tag per mutation.
  Each interpreter mode runs 73 rejection tests. The first 47 exercise
  the optimized C++ verifier (8 header, 19 static, 5 time and 15 path).
  Four upper-reflector source mutations run through both C++ and isolated
  Python for 8 further checks. Python also tests 7 parity and 11 threshold
  failures.
* The manifest covers every regular file except itself. Its digest must
  be checked against an independently held copy to detect replacement
  of both the manifest and the release.
