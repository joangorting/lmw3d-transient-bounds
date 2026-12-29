# Sources and scope of this transcription

1. S. Langenbuch, W. Maurer and W. Werner (1977).
   [Coarse-Mesh Flux-Expansion Method for the Analysis of Space-Time Effects in Large Light Water Reactor Cores](https://doi.org/10.13182/NSE77-A27061).
   Nuclear Science and Engineering 63(4), 437–456. Original benchmark lineage.
   Only bibliographic information was available locally for this article.
2. K. S. Smith (1979). [An Analytic Nodal Method for Solving the Two-Group,
   Multidimensional, Static and Transient Neutron Diffusion Equations](https://dspace.mit.edu/entities/publication/3cae2589-dc88-4658-926a-03e5f4036f71).
   MIT thesis, [Appendix A4.5, pages A4-12 to A4-15](https://dspace.mit.edu/server/api/core/bitstreams/6e92c244-a23d-4b42-9411-cea0d7f5ff7a/content#page=234)
   and §6.3.1. The title page gives “Nuclear Engineer and Master of Science”,
   March 1979.
3. A. Rintala and U. Lauranto (2023). [Time-dependent neutronics model of
   nodal neutronics program Ants](https://doi.org/10.1016/j.anucene.2023.109868).
   Annals of Nuclear Energy 190, 109868, §3.2 and Tables 5–6.
   The 20 by 20 cm radial, 2 cm axial column gives k = 0.99966 and densities
   150.0, 169.0, 201.0, 256.5, 205.6, 121.3, 75.4, 57.9 at 0, 5, 10, 20,
   30, 40, 50, 60 seconds with 250 ms steps. These are comparison numbers
   only. We judge against the printed decimal ratios. The paper's own
   errors relative to QUANDRY have a different denominator and purpose.
4. U. Lauranto, [Aalto thesis](https://aaltodoc.aalto.fi/server/api/core/bitstreams/1bcb4daa-907f-442d-86b3-4cb58e040e42/content),
   §4.3 and Fig. 4.3. The Ants model extends the fissionable rods through
   the upper reflector and gives the same initial k as [3]. This supports
   the comparison. The exact implementation in [3] was not independently
   verified during the audit.

## Local provenance

The four rows in smith.tsv follow Table A4-14. The initial transcription
used a local text extraction of Smith's Appendix A4.5. The subsequent
Opus 5.6 audit (29 December 2026) visually checked the MIT DSpace scan.
Fig. A4-12 matches the radial counts and both bank locations below.
All four material rows, both speeds, six delayed fractions and six decay
constants match Table A4-14 digit for digit. In particular Smith prints
0.006477691 and 0.00647769 for the first two fast production entries.
We retain that difference and interpolate both absorption and production.

Both drawings in Fig. A4-13 mark the upper segments of **all nine** rod
columns as composition 2. Smith describes the five initially parked rods
on pp. 4-18 and 6-14. The other four rods already extend into the core.
RC2 uses this geometry throughout. The scan and Lauranto cross-checks
are reported by the audit. This offline build did not retrieve the
sources or independently inspect the 1977 article or the 2023 tables.

No GPL input file, upstream solver source, Ants program, scanned page or
article is distributed or needed for replay.
The analytic design draws on prior local feasibility work. The Lean
comparison core adapts the MIT-licensed C5G7-TD comparison lemmas via
the local MovingRod development, with the original copyright preserved.
No priority claim is attached to these methods.

## Analytic map and units

Place 11 by 11 assemblies at centers 20(i,j) cm for integer i,j in
[-5,5]. Set a=max(|i|,|j|), b=min(|i|,|j|). Omit b=5. The 200 cm
height is measured upward. Between 20 and 180 cm, fuel requires a≤4
and a+b≤7. Within fuel use composition 1 for a≤3 and a+b≤5 and
composition 3 elsewhere in fuel. The rest of each active plane uses 4.
The active plane has 45 inner, 32 outer and 40 reflector positions.
Bank one occupies (a,b)=(3,0). Bank two occupies (0,0) and (2,2).
From 180 to 200 cm those two banks occupy nine fixed composition-2
columns and the other 108 positions use composition 4. From 0 to 20 cm
all 117 positions use 4. Within the active height, the fraction above
each bank tip changes from composition 1 to composition 2.
The nominal tips in cm are 100+min(80,3t) and
180−min(120,3 max(0,t−7.5)). Exact travel replaces Smith's printed
rounded withdrawal time 26.666 s. Motion stops at the travel limit.
All six outer faces and the cutouts impose zero boundary flux.

In smith.tsv D is in cm, macroscopic absorption, production and downscatter
are in inverse cm, speed denotes neutron velocity in cm/s, beta is
dimensionless and lambda is in inverse seconds. There is no upscatter.
All births go to the fast group.
Each cell contributes local production times its own volume and
orbit multiplicity, including the fixed composition-2 upper segments.
Composition 4 produces zero. Divide by the same sum at time zero.
Multiplicity 2.5, fission energy and the common volume factor cancel.
The transient excludes
thermal feedback and external sources.
