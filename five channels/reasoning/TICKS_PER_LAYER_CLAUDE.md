# How many ticks does one layer last? Claude, 27 Dec 2026, 15:54 to 16:05. Paper only, no runs.

I knew the phase results and that r = 5 looks safe on the published map (the paper says so itself near line 14055). So treat the choice between r = 3 and r = 5 below as needing an independent check.

## Inputs, all from the paper
C.8: event volume v_ev = (pi/24) m4^4 = 3.8046 L*^4, site volume 1.9023, edge a = 2.5273 L*. J.12: piece volumes. Q.11b: alpha = (3 r^2 + 1)/4, and r must be odd when a space face has one channel.

## 1. Why r = 1 was chosen, and why that no longer holds
J.10 asked that one piece hold one event, using the reference volume L*^4 = 1. That gives alpha = 1.05. The paper says (line 3008) that this reference volume is not the event volume of C.8. With the C.8 value:

| r | alpha | layer height, ticks | mean events per piece (Euclidean to Lorentzian volumes, N32/N41 0.7 to 1.3) | parity |
|---|---|---|---|---|
| 1 | 1 | 3.0 | 0.25 to 0.44 | ok |
| 2 | 3.25 | 4.8 | 0.58 to 0.69 | no |
| 3 | 7 | 6.9 | 0.88 to 0.98 | ok |
| 4 | 12.25 | 9.0 | 1.18 to 1.27 | no |
| 5 | 19 | 11.1 | 1.49 to 1.57 | ok |

## 2. The same rule, corrected
Exactly one event per piece needs alpha = 7.4 to 8.9, an effective r of 3.1 to 3.4. r = 3 is the nearest allowed step.
"At least one event per piece" fails narrowly at r = 3 and first holds at r = 5 (r = 4 is excluded by parity).

## 3. What is not derived
One event per piece is still a convention. Its best support is record retention (line 424, 2281 on): histories are distinguished only to the resolution that records carry, so a piece with no event is a distinction nobody holds.
Objection: one event carries about 7.4 nats, so it might distinguish several pieces. Then r = 1 is not excluded by this argument.
Rival rule: the thinnest layer possible. The floor is 2.47 ticks, so 3 whole ticks, which returns r = 1.

## 4. Result
The tick count is not yet unique. r = 1 loses the reason it was given. The corrected rule points to r = 3 (nearest) or r = 5 (at least one).
To decide on paper: is the rule "about one" or "at least one", and does one event resolve one piece or several?

---
# Second pass (27 Dec, after 15:57): settling it

## A. Record retention does not fix the layer height
1. Raw capacity: the geometry carries about 0.8 nats per piece at r = 1 (October tuned run) and 1.1 at r = 3 (H1). The events in a piece can hold 1.9 to 3.3 and 6.5 to 7.3 nats. Every r passes, so an event could tell several pieces apart. My lean to "at least one" is withdrawn.
2. The labels are drawn fresh and barely depend on the geometry (J.4: about one percent), so counting nats is not a record of geometry either.
3. Counting the theory's own primitive cells instead of pieces: events per cell 0.174 at r = 1, then 0.088, 0.084, 0.083 at r = 3, 5, 7. No preference among r = 3 and above.
4. The paper calls alpha = 7 "a Euclidean regulator branch" (20136), and says a simplex is not identified with a physical cell (3008).
GPT, independently (Ratio from premises/EDGE_RATIO.md): no premise picks the ratio. It also proves fixed whole-number event shares are impossible at any r.

## B. What does follow (GPT's proof, which I read and agree with)
If touching layers are allowed, equal lengths are forced (r = 1). If r is 2 or more, a triangle with a single time edge cannot exist, so touching is impossible and slices follow from the lengths.
r = 1 also fails with exact slices (J.10). So the r = 1 family is the part to drop, and touching goes with it.

## C. What r is
At every r the edge a and G0 are the same. r changes the shape of the bricks, not the coupling G0. That makes r a regulator choice: one odd whole number, against CDT's two free continuous numbers.
Price: we cannot say the theory predicts r. We can say the physics must not depend on it.

## D. The test that keeps this honest
r = 5: k0 = 3.422, Delta = 0.585, exact slices, so the old H engine runs it. Marks before running:
 1. Opposite starts (smooth, and grown from a stuttering web) agree.
 2. Local alternation L at or below 0.135 in every run.
 3. Hump width grows as size^(1/4) within 2 errors.
 4. G_vol/G0 between 0.80 and 1.25, with no adjustment. r = 3 gave 1.064. If r is only brick shape, r = 5 must land there too.
RISK: the paper's own coarse scan had a dead row at k0 = 3.5 (line 13221), close to 3.42.
