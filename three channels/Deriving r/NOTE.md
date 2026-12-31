# Can r = 3 be derived? Claude, 31 December 2026. Paper algebra only, no runs, no paper edits.

r = 3 was already known to give the right gravity, so this is hindsight. No gravity or phase result is used below.

## What we already had
* Q.11b (20115 on): one channel on a space face forces r odd. Then "after the isotropic choice" 3 is taken as the first allowed value.
* 27 Dec: one event per piece, with the C.8 event volume, wants r = 3.1 to 3.4.

## First idea, and it failed
A closed native ring of six cells gives r = 3 for the 2-2 tetrahedron. The mark written first was: is a ring needed for full rank? No. Trees of five cells also reach the needed rank 19. The ring route is not forced.

## New count
A tree of V cells shows 2V + 2 free facets. A tetrahedron with t time faces needs (4 - t) + t r facets.
    3-1:  t = 3,  V = (3r - 1)/2,  so (V - 1)/3 = (r - 1)/2
    2-2:  t = 4,  V = 2r - 1,      so (V - 1)/4 = (r - 1)/2
Both kinds give the same thing. With g = new cells per time face,
    r = 1 + 2g.
Each attached cell covers one facet and shows three, so it adds two. The odd rule follows. 4-0 has g = 0 (one cell).
    g = 0: r = 1.  g = 1: r = 3.  g = 2: r = 5.

## Does g = 1 work with the paper's tetrahedra? Yes, symmetrically
One cell in the middle and one new cell on each time side:
    3-1: 4 cells, rank 7 of 7.   2-2: 5 cells, rank 19 of 19.
Each new cell must spread its three facets over three sides. If it keeps all three on its own side the rank fails (1 of 7).
The Gram normalization of Q.11b then applies to these patches as to the paper's own. Ranks are numerical.

## A second number that agrees
Events per piece from C.8 (N32/N41 0.7 to 1.3, Euclidean and Lorentzian volumes):
    r = 1: 0.25 to 0.44.   r = 3: 0.88 to 0.98.   r = 5: 1.49 to 1.57.   r = 7: 2.09 to 2.18.

## What is still assumed
1. One channel on a space face (the paper's face-wise lock).
2. Patches are trees, the fewest cells.
3. ONE new cell per time face per layer. This is the whole question now.
   g = 0 has no new cell, so time and space links have the same length.
   g = 2 would be two steps in one layer. If a layer means one step that cannot be split, g = 1 is the only choice.
## Weak points
* The paper does not say a new cell is an event, or that a piece is a cell (J.10, 3008). The agreement above is suggestive only.
* A layer at r = 3 is 6.9 ticks high. One new cell per time face is therefore not one clock tick.
* An r = 5 layer is not two r = 3 layers in height (11.1 against 13.7). Splitting must be shown for the weight, not only for the cell count.
## Next, on paper
Take the g = 2 patch maps. PASS: they factor through g = 1 maps with the Q.11b weight kept, so a g = 2 layer holds a complete middle state and is not one step. FAIL: they do not factor, and nothing but the choice "one" selects 3.

---
# Second pass, 31 December, 09:05 to 09:45 ET

## The split test fails
For a slice kept unchanged, one r = 5 layer has ln W smaller than two r = 3 layers by exactly 2 ln2 per point of the slice. That is a slice factor, which the single weight forbids. So r = 5 is a different rule, not two steps of r = 3. "A layer that cannot be split" does not select 3. Dropped.

## Flatness does not help
Mean missing angle zero round space triangles, time triangles and slice edges can all be met at every r of 2 or more. Dropped.

## Path entropy does select the smallest step
The paper requires histories with the most path entropy (faithful resolution, H.2, 6461 to 6638). The edge a and G0 are the same at every r, so compare ln(number of webs) per event volume (C.8). Engine action: -(k0 + 6D) N0 + k4 (N41 + N32) + D N41, at critical k4.

| r | ln webs per piece | per event volume (Euclid, Lorentz) |
|---|---|---|
| 1 | 0.80 | 3.2, 1.8 |
| 3 | 0.77 to 0.78 | 0.85, 0.79 |
| 5 | 0.67 to 0.69 | 0.45 to 0.46, 0.44 to 0.45 |

CEILING FOR EVERY r. At Delta = 0 and k0 >= 0 the critical k4 is at least the largest possible ln webs per piece, and it is 0.906 at k0 = 2 ln2 (8k, October). A piece holds at least 1.363 events at r = 5 and more at larger r. So every r of 5 or more stays below 0.664, under the r = 3 value. No r = 5 run is needed for this.

CORRECTION. On 27 December I quoted 1.1 per piece at r = 3. That used Delta (2 N41 + N32). The engine uses Delta N41. The right value is 0.78.

## The chain as it stands
1. One channel on a space face. PREMISE of the paper (face-wise lock).
2. r = 1 + 2g, g new cells per time face. COUNTED here, for tree patches.
3. g is at least 1, since a tick renews every label (C.8). READING: it takes "renewed" to mean "a new cell is attached".
4. Most path entropy per physical volume, among g >= 1, gives g = 1. COMPUTED, but the paper states the entropy rule for the label process, not for the geometry. EXTENSION.
So r = 3, given 1, 3 and 4.

## Attack these first
* Step 3 carries the weight. Without it step 4 picks r = 1, which has the highest entropy of all.
* Step 4 needs a reason why the rule should reach the geometry, and per event volume rather than per piece (per piece also gives r = 3 over r = 5, 0.78 against 0.69).
* Finite sizes (8k to 32k). The gaps are far larger than the size drift seen.
* Five routes were tried knowing the answer: ring, split and flatness failed. The one-event count agrees but is only suggestive.

---
# Third pass, 31 December, 11:20 ET, after GPT's Independent factor test

ACCEPTED. GPT's slab takes 5 space cells to 8 in one layer and is allowed at r = 1, 3 and 5. So space can grow with g = 0, and "renewed means a new cell is attached" (step 3) does not follow. g counts cells in an encoding, not growth. The chain does not derive r = 3.

STILL STANDING, not examined in GPT's report. The path-entropy ceiling puts every r of 5 or more below r = 3. It speaks only against large r and rests on extending the paper's entropy rule to geometry.

SO THE GAP IS ONE QUESTION: why not r = 1?
Candidate premise, weaker than "smallest count above the space face": A TIME FACE DIFFERS IN CAPACITY FROM A SPACE FACE.
 For: Postulate I says geometry and capacity structure are one thing. At r = 1 every face has the same count, so capacity alone cannot tell time from space.
 For: at r of 2 or more slices follow from the lengths (GPT, 26 to 27 Dec, using the cone rule and S3 x S1). At r = 1 they must be put in by hand. GPT's 5 to 8 example has its slices named by hand.
 Against: the paper also carries time order in the records (P.8, P.9). If order lives there, r = 1 is not excluded by Postulate I.
ASSUMPTIONS AGAINST CDT. CDT puts in slices and two free couplings. Here: this premise, one channel on a space face and the entropy rule. Slices and both couplings would then come out.

---
# Fourth pass, 31 December, 11:45 ET. Counting the history

GPT's audit is accepted: renewal does not need an extra cell, and the entropy theorem covers labels only. Its volume inequality is a clean proof and replaces my ceiling (which used finite-size critical values).

GPT's question: must the capacity counts alone show time, or the whole network of capacities and records? The paper says the second. P.8 puts time's direction in the export of old registers. P.9: "The history registers belong to the present state." So "time faces differ in capacity" is not forced by Postulate I, and my third-pass premise loses that support.

## But then count the records too
H.8 renews a register A of dimension d with a fresh pair FR and a history H:
    old state in A  ->  new state in A, purifier in R, old state in H.  F ends blank.
Three registers are filled. This number is not a choice. A map that erases the input and leaves a full-rank state has Kraus rank d^2, so its smallest reversible record has dimension d^2 (Stinespring). P.9 uses the same d^2 (line 18751).
On a face, one binary channel has d = 2 (Q.11, half-bond state I/2).
    space face: present only, d = 2^1, ONE channel.
    renewed face: present and its record, d x d^2 = 2^3, THREE channels.

End to end the count does not depend on the number of ticks in the layer. Renewing twice is the same map as renewing once, so the smallest record of slice to slice is still d^2. No renewal gives 1. This removes the 6.9 tick objection.
GPT's renewed face at r = 1 uses exactly these registers (A, R, H). It leaves R and H off the face.

## The one premise
A TIME FACE CARRIES ITS PRESENT CHANNEL AND THE SMALLEST RECORD THAT MAKES THE SLICE-TO-SLICE RENEWAL REVERSIBLE.
No gravity, phase, entropy rule or "smallest odd number" is used. Oddness comes out (1 + 2) and agrees with the port rule of Q.11b, which is a separate count.

## Attack these
1. Area counts entropy across a cut. This counts register dimensions. Show that the record contributes to the area of a time face. In the bond picture R is the other half of the new link and may already be counted on the neighbour.
2. If every tick's record is kept (P.9, exact recoverability), the count is 1 + 2n: 5 for two ticks, 15 for seven. The premise needs the SMALLEST record of the layer.
3. Q.11b says its channel counts are Euclidean and not a Lorentzian area spectrum.
4. Sixth route tried knowing the answer is 3.

---
# Closed, 31 December, 11:35 ET

GPT's History and hinge audit is accepted. P.9 (18809 to 18815) says exported history cannot be counted inside the area capacity. That rules out the fourth pass inside the present paper. Claude read other parts of P.9 and missed this line. The joint trace also fails (1/2 against 1/8), and P.9 keeps intermediate records.

STATUS OF r = 3: AN EXPLICIT POSTULATE. Six routes tried, none derives it.
What holds: r = 1 + 2g for tree patches (counting), the symmetric patches at r = 3 (ranks 7 and 19), and GPT's volume inequality (finer pieces allow more webs per volume).
Call it a postulate, not a regulator. If r were only a regulator the physics should not depend on it, and gravity read 0.93 at r = 3 against 1.66 at r = 5.
Reopen only with a physical reason to have three separately entangled pairs across a time face. GPT's test: double-turn trace 1/8 and the full angle law under sewing.
