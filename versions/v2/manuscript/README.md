# Four strands and eleven crossings for the tabulated counterexample

The closure of the indicated four-strand braid has first nonzero framed quantum row at −13, with a free rank-two summand in degree −3 and a free rank-one summand in degree −5. The graded list in Corollary 1.6 of Przytycki and Silvero puts the singleton at the higher degree when the ranks are two and one at distinct degrees.

The HOMFLY polynomial gives braid index four and crossing number eleven. Every eleven-crossing diagram of the oriented link has four Seifert circles and writhe seven.

- Build `note.pdf` with Tectonic 0.17.0 (`tectonic note.tex`) or by running `pdflatex note.tex` twice. The bibliography is included in the main file.
- Run `python3 verify.py` (Python 3.10 or newer; standard library only). Its output records the mask counts, ranks and exact unit cancellations of the integral signed cube in the three highest possible rows. `verification.txt` gives the expected output.
- Run `python3 homfly.py` to compare the computed HOMFLY coefficients with `homfly.txt`. The degree bounds in the written proof turn the polynomial's degree data into sharp braid and crossing bounds.
- The Lean declaration `fourBraid_integral_extreme_counterexample` in the [pinned Lean source](https://github.com/the-omega-institute/trureturing/blob/3b3823c2baa0c0fc0d80640e5192ee2b8214fddf/D5/S3/Topology/FourBraidKhovanovCounterexample.lean) establishes the cutoff, row equivalences and forbidden framed rank pattern for the signed cube. The passage from the cube to the link conjecture uses the written proof in the note.

Haobo Ma and Wenlin Zhang. Creative Commons Attribution 4.0 International (CC BY 4.0).
