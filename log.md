# Log — 17 December 2026 (UTC)

See [trace/actions.jsonl](trace/actions.jsonl) for the research
calls, code development and checks. This redacted extract from a
multi-problem session omits private data, local administration
and unrelated tasks; some external excerpts are shortened and
some lookups labeled in prose.

- 03:09–03:10. Screened candidate problems, including PC-90150.
- 03:20–03:23. Checked #1680, Commons and all issue states. Read
  Li et al. (existence proof, setting count, parity codes and
  grouping) and checked canonical tests in Dangniam et al.
  Reproduced the earlier proposal's graph.py, 84,750 syndrome
  comparisons. A near-balanced list alone does not ensure a fixed
  gain. The object to control is the probability of reading an
  extra check **on a miss** of the primary parity. Started with
  a bounded-degree neighborhood condition. Instead of selecting
  independent sets and separately sampling fillers, include
  auxiliary pairs in the same linear sign distribution. Then
  the joint event is a consistent affine system of bounded rank.
- 03:23–03:26. The rank criterion is more flexible than requiring
  bounded degree. Pivot deletion leaves a complement on which
  every still-undetected syndrome is nonzero, and a child test
  lifts with Z on the pivots. Mixing loses a constant factor
  **per round**, so h must stay bounded. A large union of small
  components can be handled with synchronized greedy schedules.
  Verified the exact exponential comparison for 100m steps.
  Re-fetched the two pinned arXiv PDFs, identical to the local
  copies, and checked the earlier example's revision.
- 03:26–03:27. Wrote out the inner-code potential, polynomial
  evaluation argument, and bit lengths. The method does not
  require a near-optimal dependence on the target bias. No more
  general resolution was located in the OpenAlex, Crossref and
  GitHub results inspected.
- 03:27–03:29. Implemented the construction and physical amplitude
  checks. Counted all 284 graph/weight pairs on 2–4 sites:
  225 passed the criterion and their gaps passed, 59 ineligible.
  Tested both pivot rules, including a clique where the degree
  rule stalls, disconnected components and a path needing two
  rounds. Tested the evaluation and balancing steps separately
  because the small primary tests often take the full-cube
  shortcut. For binary dimension nine both sample inner methods
  gave maximum absolute bias 1/4. Extended the theorem to sparse
  matrices with bounded-rank perturbations. A random-graph
  estimate identifies why the general case remains open.
- 03:30–03:32. Added five bad-list controls and 414 checks on
  annihilators and simultaneous extension counts. Corrected a
  missing test helper in the first attempt at integrating the
  controls. Captured the completed output of
  `python3 -B audit.py`, rechecked the PDF, field argument and
  the example on the four-vertex star. No use of finite
  diagnostics to infer asymptotic coverage.
