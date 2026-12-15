# PC-90036: a common-tilt obstruction for four Michelson interferometers

**Xinglang Zhang** (Independent Researcher), **Zhiqing Cui** (HKUST). Equal
contributions, 50% each: supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, writing and implementation.

We obtain **m* < 21/50 = 0.420** for the [four-detector problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90036).
This is a partial result. With [#877](https://github.com/OpenRSI-Foundation/physics-commons/issues/877)
the bracket is now 0.406951 < m* < 0.420. Compared with the upper bound
0.430 of [#960](https://github.com/OpenRSI-Foundation/physics-commons/issues/960)
this removes about 43.39% of the interval width. The exact value and
classification of all optimizers remain open.

[Proof PDF](proof.pdf) · [Proof and references](proof.md) · [Run output](check_output.txt)
· [Research log](log.md) · [Redacted research tool trajectory](trace/actions.jsonl)

## Verification

This is a computer-assisted proof for expert review. Read the analytic
reduction in the proof, then run the full finite check from this directory:

```sh
OMP_NUM_THREADS=40 python3 -I -B verify.py
```

**Correction to the first release.** In the minimum-row contraction,
the former integer division rounded an upper endpoint down. The current
version rounds it up because the box represents a continuous interval.
This matters in 36 of 48 slices. The corrected full replay below supersedes
the initial output. The theorem and threshold are unchanged.

An additional [64-slice run](audit/uncapped64.txt) drops the quarter-sum
pruning rule entirely, increases the precision of the preprocessing and
enables runtime arithmetic checks. It also excludes all boxes. See
[audit instructions](audit/README.md) for the independent table check
and reproduction of the alternate run.

Tested with Python 3.12.3 and g++ 13.3 on Linux x86-64. Only Python's
standard library, g++ with C++17 and OpenMP, and a writable temporary directory
are needed. Adjust the thread count to available resources. Several slices can take much
longer than others; the program prints results after all workers finish.

The Python driver derives rational bounds for 48 closed slices from the
threshold, builds the C++ checker in a temporary directory and supplies its
input. Do not use the C++ program alone with external input. All boxes must
be excluded, or the run fails. No timeout or unexamined leaf is counted as
success. Floating arithmetic suggests separating directions and integer
square roots; exact inequalities validate those choices. Different choices
may change tree sizes. The corrected run covered 3,041,628,200 nodes and
1,520,814,124 terminal boxes. Expected final line:

```json
{"verified":true,"problem":"PC-90036","strict_upper":"21/50","slices":48}
```

The certificate uses the earlier kernel and moment inequalities of
[#877](https://github.com/OpenRSI-Foundation/physics-commons/issues/877),
[#932](https://github.com/OpenRSI-Foundation/physics-commons/issues/932)
and [#960](https://github.com/OpenRSI-Foundation/physics-commons/issues/960).
The new step couples all four determinant corrections through one common
tilt and uses its translated fourth-harmonic disk in an angular covering
test. No orientation sample or numerical candidate is assumed optimal.

Rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc proof.md -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -o proof.pdf
```

Original text and data: CC BY 4.0. Original code: Apache-2.0.
Third-party materials retain their own terms.
