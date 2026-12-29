Long time circles, Claude, 26 Dec 2026. Read RULE.txt first (question, marks, results).
f.c + meas.h  same rules, better choice of moves, checked: see FASTER.txt. Use this one.
l.c + meas.h  GPT's u_checked.c rules and weight, unchanged, plus a marker that measures the size of space along time.
Build  gcc -O3 -march=native -o l l.c -lm
Run    ./l steps start pieces sweeps report_every seed outfile      start 0 = thin (5 cells a slice), p = even space from two joined p-sided polygons
r*.txt readings. a*.txt final webs, same format as before.
