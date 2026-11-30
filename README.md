# A sharp three-site threshold for predictive coarse-graining of independent spins

[Read the English preprint (PDF)](Predictive_Coarse_Graining.pdf) · [中文数学导读（PDF）](Chinese_Mathematical_Guide.pdf)

November 29, 2026. This unsigned preprint studies how much a finite memory can tell us about a later configuration of independently flipping, unbiased spins. If the memory omits at most three binary sites, reading the remaining coordinates maximizes mutual information at every blocklength and every flip probability. At four omitted sites a Hamming-code encoder can do better. The manuscript also gives counterexamples for symmetric channels with larger alphabets.

The three-site proof combines analytic arguments with finite rational comparisons. The manuscript acknowledges AI assistance in developing the proofs, writing the text, and preparing the code. It has not been independently peer-reviewed.

## Read and rebuild

The English manuscript starts at `paper/main.tex`. Section 2 gives the threshold and equality cases. Sections 3–4 give the reduction to individual cells. Section 5 constructs collective encoders. Appendix A is a separate analytic proof for two omitted binary sites. Appendix B proves the uniform star inequality. Appendix C contains the remaining finite checks and the analytic boundary estimates. Appendix D proves the two-site counterexamples for alphabets of size at least six.

With Tectonic installed, run `tectonic main.tex` from the paper directory. The figure is included as a vector PDF. To regenerate it, run `python3 plot_gain.py` in that directory with Matplotlib 3.6 or newer installed. The figure samples the fourteen-term expression in Section 5.

The Chinese reading guide starts at `chinese/guide.tex`. Run `tectonic guide.tex` in that directory. It uses Latin Modern Roman, Songti SC and Heiti SC. On systems without the Chinese macOS fonts, edit the two CJK font settings in its preamble to use installed Chinese serif and sans-serif families with regular and bold text.

## Reproduce the required finite comparisons

Use Python 3.10 or newer with assertions enabled. The two required programs and their shared helper use only the Python standard library. From the repository root run

```sh
cd certificates
python3 verify_middle.py
python3 verify_low_splits.py
```

The first program generates the distance profiles of all small nonface downsets, identifies 17 spectra including four pure stars, and checks the required intervals for the 13 nonstar spectra. It returns 2300 successful terminal intervals across these spectra on [1/8,63/128]. It returns another 179 across the six nonstar, nonface eight-point spectra on [1/128,1/8]. The pure eight-point star is handled at all interior noise levels by Appendix B.

The second program verifies the five large-cell comparisons for each slope in the low-noise table in Appendix C. For the small-cell comparisons it returns 37, 42, 37, 22 and 25 shared intervals for successive bands (163 in total). The scopes of these counts differ from those of the per-spectrum counts. The regimes [0,1/128] and [63/128,1/2] have analytic proofs in the manuscript. The four-point inequality quoted from Huleihel and Ordentlich is independent of the programs.

The helper `integer_logs.py` evaluates outward-rounded logarithm bounds using integers scaled by 2^84. All certificate endpoints are rational. A successful check bounds the inequality on a closed interval by channel degradation. Assertions check normalization, margins and completeness conditions.

## Optional numerical checks

From `examples/`, run `python3 binary_four_check.py` and `python3 ternary_check.py` to check the gains of the two named Hamming encoders with rational error bounds. In the same directory `python3 q6_certificate.py` checks auxiliary bounds and the six-state construction. The signs of the counterexamples are derived analytically in the manuscript. The optional programs do not enter the main binary certificate.
