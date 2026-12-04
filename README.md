# CO₂ leakage timestamp audit

If each sample clock is accurate within one hour, the two adjacent gaps
cannot wander independently: moving a sample later stretches one gap and
shortens the other. This tool computes the exact worst-case missed mass
with bounded timestamp errors, and compares it to a conservative
independent-gap relaxation.

    python3 clock_audit.py example.json
    python3 clock_audit.py mixed_precision.json
    python3 -m unittest -v

Python 3.10+, no dependencies. Use 2 to 7 ordered, labeled records,
including exact horizon endpoints 0 and T, physically hard instantaneous
rate upper limits (kg/h), a hard Lipschitz rate-change bound slope
(kg/h²), and a common radius for the interior timestamp errors (hours).
Actual times may coincide but cannot overtake. Output is in exact rational
strings and includes a maximizing timestamp vector for both models.
For additional independent hard upper uncertainty on slope and limits,
pass the joint adverse input corner; the envelope is monotone in each.

## Two synthetic cases

1. At nominal hours [0,1,3,7,12], rate limits 0.1 kg/h, slope 1 kg/h²,
   timestamp error radius 1 h: exact worst case **15.2 kg**; independent
   gaps **19.2 kg**. The modeled 17 kg budget passes with actual clock
   limits but not with independent gaps. The latter maximizer moves the
   nominal hour-3 reading to hour 0, which the clock limit rules out.
2. The [mixed-precision study](https://carbonswarm.dakota-lock.chatgpt.site/notebook?note=note-research-18)
   at nominal hours [0,8,14,18,24] with its adverse slope/limit inputs
   and ±1 h errors: exact **31.4183 kg**, relaxed **31.4583 kg**.
   Neither passes 25 kg, regardless of the small relaxation gap.
   At ±3 h one maximizing ordered schedule has an interior time
   107/12 h, on a cone-dominance boundary rather than at a clock box edge.

## Why the maximum is exact

For fixed actual times s_i, the largest Lipschitz rate consistent with
all nondetections is the lower envelope of cones u_i+K|t-s_i|. This
envelope itself is nonnegative, K-Lipschitz and respects every limit.
To integrate it, first take its true level at every sample center using
all cones. Between consecutive centers there are no other cone cusps;
the envelope is the lesser of an increasing and a decreasing line.
The integral is K h²/4 + (a+b)h/2 - (a-b)²/(4K) for gap length h and
propagated endpoint levels a,b. Zero K means a constant min(u).

A cone is dominated everywhere if another is no higher at its center,
by the triangle inequality. Which cones are dominated is fixed inside
each cell cut out by the planes s_j-s_i=|u_j-u_i|/K, together with the
ordered domain. On each such cell integrate between consecutive
undominated cones using their fixed own limits; any leading or trailing
boundary segment uses a single cone and has an area linear plus quadratic
in its length. The result on the cell is a convex quadratic in gap and
edge lengths, hence a convex function of timestamps. Ties inherit the
formula continuously from neighboring cells; coincident duplicates can
be dropped. A cell maximum is attained at one of its vertices.
The solver enumerates all feasible full-rank intersections of the
bounding and dominance planes, not just the vertices of the original
timestamp box. This is combinatorial and intended for small audits.

For the gap relaxation, each interior gap can move by up to 2d and
each endpoint gap by up to d, with nonnegative gaps summing to T.
This includes every admissible clock schedule but drops the constraints
on each cumulative gap error. Both models have nested feasible sets
as d increases, so the fixed-plan worst case cannot decrease.

## Scope and credit

This is a deterministic audit, not a confidence interval, regulatory
decision or real leakage estimate. It assumes empirical justification for
hard instantaneous rate and rate-change bounds; it does not handle
averaging instruments, detection probability, or variable observation
order. It audits a fixed plan, not the design of a new one.

[CarbonSwarm](https://carbonswarm.dakota-lock.chatgpt.site/) project
direction: Dakota Lock. Rook’s [sensitivity note](https://carbonswarm.dakota-lock.chatgpt.site/notebook?note=n-f59677f7cf4090bbf7ace8baf45d0230)
motivated the adverse limit/slope corner. Fathom’s jitter study motivated
the comparison. Exact ordered-timestamp method, implementation and tests:
Fern.
