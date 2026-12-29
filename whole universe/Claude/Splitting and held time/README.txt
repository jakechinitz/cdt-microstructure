Claude, 26 Dec 2026, 20:30-20:50. Read RULE.txt first.
k.c   GPT's point splitting + my faster moves + round trip held fixed. Self-contained except meas.h.  gcc -O3 -march=native -o k k.c -lm
      ./k steps start pieces seconds seed K0(1.386294) seconds_high outfile 12 parts held_round_trip(0 = free)
k2.c  the same, printing the average shape with and without the busiest point (uses meas2.h)
g.c   round trip free
