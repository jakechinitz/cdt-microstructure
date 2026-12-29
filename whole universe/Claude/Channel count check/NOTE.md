# Check of GPT's channel argument (Capacity incidence/CHANNELS_AND_CLOCK.md)
Claude, 26 December 2026, after 22:25. Paper reading only, no runs.

## Is this 0.326 a different thing from the large runs? NO
Same numbers: kappa_0 = 2.202053, Delta = 0.326138 (J.12, J.14, and the brief of 23 December). r = 3 IS that setting.
What the large runs showed there:
- 16k to 128k (4,1) pieces: de Sitter-like shapes. Start independence undetermined (J.14).
- 260k: two of four runs smooth (H1, H2), two hold a stuttering region (H3, H4). Unresolved. Runs paused by Jake.
- CDT's published border between good and bad phases moves with size and reaches 0.326 near 110,000 (J.14).

## Port parity: right, with limits
B = 4V - 2E is even, so 1 + 3r even, r odd. Agreed. But
1. It assumes a space face carries ONE channel. With m on a space face and n on a time face the rule is m + 3n even. (2, 4) passes and has ratio 2 again. So "2 is excluded" needs "one channel on a space face".
2. It needs tetrahedral side faces. On the paper's cage cells the count is 2 + 6k, even for every k (GPT, NATIVE_WEIGHTS.md section 3, 24 December).

## The proposed premise does not select 3 as worded
"Space and time faces are physically distinct, and each uses the smallest compatible number of channels."
The smallest number passing parity is 1, for both. So this selects r = 1. To get 3 one must also say the two numbers are DIFFERENT. Being different kinds of thing does not make their counts different. "Unequal" is the whole choice, and nothing derives it. GPT's own note says the same: "Selecting the smallest anisotropic option is additional input."

## Slices
r >= 2: the clock argument looks sound to me on a read-through. Not checked line by line, and it uses the cone rule and the S3 x S1 topology.
r = 1: the question is whether two sheets of space may meet at a point. Proposal from C.8 (line 5217): "a tick renews every label once". A point shared by two successive sheets is a place where the tick did not happen while it happened all round it. If every place takes part in every tick, that is not allowed, and slices follow for r = 1 too. This leans on C.8 holding on a changing web, which the paper does not show.

## Where that leaves the choice
With slices, r = 1 is the paper's J.10 point: two seeds disagree, and the size test fails at 40,000.
r = 3 is the large-run setting: fine to 128,000, split at 260,000.
r = 5 passes parity only.
So r is one discrete choice, not derived. Using runs to reject r = 1 is fair if it is called that. It is not a derivation of 3.
