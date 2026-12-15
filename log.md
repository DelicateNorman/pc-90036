# PC-90036 research log (UTC, 2026-12-15)

- 15:52:46–15:53:26. Compared candidate problems and existing results.
  Read proposal #726 and the Founding statement. GitHub all-state search
  and the contributions index identified accepted solutions #877, #932
  and #960. Retrieved their pinned materials (including #960's Proof.md
  and verifier). Initial verified-by-platform bracket: 0.406951 < m_* <
  0.430. The 0.40695279 estimate from #877 is numerical only.
- Opened arXiv:1003.4946, 1008.4997 and gr-qc/0508068; APS links for
  Phys. Rev. D 110, 122006 returned 403/401. Only publication metadata
  for that paper was available via Crossref; no results used from it.
- Starting direction: examine slack in #960's projection obstruction,
  especially the simultaneous bounds on the kernel tilt, mixed moment
  and minimum row energy. Target a stronger global upper bound while
  preserving the L-shaped constraints. No improvement claimed yet.
- 15:53:56–15:56:20. Refreshed searches and studied the projection
  obstruction of #960, plus #932's angle quotient. A floating reproduction
  of the scalar estimates on the beta grid becomes inconclusive already
  at m=0.428 (test beta=0.1009, gap about -0.067) and has gap around
  -0.20 at m=0.425. Optimizing the diagonal Frobenius weight alone gives
  little improvement. Need joint constraints on the row energies and
  mixed block. Reconstructed the C2 candidate of #877: row V energies
  about 0.17258, 0.17258, 0.08147, 0.08147.
- 15:57–15:58. The loosest row cases include h about (0.012,0.100,
  0.102,0.253) at m=0.425. Changed to angular feasibility: first optimize
  necessary Fourier magnitude conditions with independent determinant
  phase corrections. A local least-squares experiment finds consistent
  relaxed data at 0.422 but residual cost about 0.000233 at 0.425.
  Aim for a certified exclusion at 0.425. Use the angle halfway through
  the phase correction as the search coordinate to leave the dominant
  fourth harmonic unchanged by the correction.
- 15:59–16:02. Prototype in .research/bound36.cpp: identify y_i by
  u_i = i r_i exp(2 i y_i), v_i=sqrt(h_i) exp(i(y_i+d_i)).
  Use A/B and joint 1,3 harmonic norms to choose separating linear
  functionals. Floating search cleared 24 beta slices at 0.425; seven
  slices reached the 46,000,000-node cutoff at 0.423 (32 slices).
  Trying 53/125, with fixed beta slices. For the proof use integer
  outer bounds with exact-rational preprocessing; floating choices of
  linear functionals can be admitted only after a norm check.
- 16:02–16:04. Implemented rational parameter bounds and C++ fixed-point
  exclusions. At 53/125 the code with independent phase corrections and
  48 slices closed all 248,883,902 nodes. Saved that version separately.
- 16:04–16:07. Added the common tilt phase and a translated fourth-moment
  disk. Fixed an exploratory least-squares residual that had penalized only
  one sign of a determinant equality. At 0.420 the corrected residual cost
  is about 0.00017; at 0.417 it can be almost zero. A preliminary run with
  a 16M node cut-off closed 24 slices at 0.420. Started the uncapped run
  at 16:07:29 with OMP_NUM_THREADS=40 python3 -I -B PC-90036/verify.py.
- 16:08–16:12. Wrote the self-contained derivation and rounding/range
  audit in proof.md. The uncapped 21/50 run completed in 255.123 s wall
  time (2754.869 user CPU s), 3,041,532,282 nodes, 1,520,766,165 leaves,
  depth at most 81. Saved the complete stdout as check_output.txt. A PDF
  build needed an explicit math bullet in the font setup. Inspected the
  six pages. Refreshed the accepted contributions index and GitHub search:
  #877, #932 and #960 are the three earlier accepted results.
- The redacted Codex research tool export in trace/actions.jsonl covers
  133 timestamped calls and results, 15:52:46–16:12:14 UTC, from
  selection to the final computation and source checks. Calls use the
  session JavaScript tool runner. Personal data, local paths and unrelated
  workspace material have been removed, long source excerpts replaced
  by their hashes, and the rendered preview replaced by an artifact pointer.
  Packaging and posting are outside the research extract.
- 16:39–16:41 UTC. A post-submission review found an inward rounding
  in the minimum-row cap. Compared the exact slice endpoint with the
  old integer quotient and found 36 affected slices. Changed hi/4 to
  (hi+3)/4. The earlier run is superseded, not relied upon.
- 16:40–16:48 UTC. Re-ran the full corrected verification with 40 threads
  and an alternate 64-slice verification with 36 threads and sanitizers,
  removing the quarter cap. Both returned verified=true. The independent
  Arb checks of the trigonometric, inverse and cap tables also passed.
  Counts and reproduction details are in audit/README.md. Updated the
  proof and PDF and inspected the revised rounding paragraph.
