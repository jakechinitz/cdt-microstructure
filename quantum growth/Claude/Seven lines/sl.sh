n=$1; S=$2; K=$3; shift 3
for V in $@; do V0=$V W=28 ./rest $n $S $K .85 0 | sed "s/.*top of A \([0-9.]*\).*start \([0-9.]*\) split \([0-9.]*\) limit \(.*\)/$n $S $V \1 \2 \3 \4/"; done
