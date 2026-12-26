#!/bin/sh
# usage: worker.sh w   (worker w of 4 runs parts k = w, w+4, ... of K=64 for p=1723, skipping finished parts)
cd "$(dirname "$0")"; w=$1; K=64; k=$w
while [ $k -lt $K ]; do
  f=pdsO_1723_${k}of${K}.txt
  if [ ! -f $f ]; then echo "start $k $(date)" >> worker_$w.log; nice -n 19 ./pdsO.exe 1723 41 4 $K $k 2>> worker_$w.err >> worker_$w.log; echo "end $k $(date)" >> worker_$w.log; fi
  k=$((k+4))
done
echo "worker $w finished $(date)" >> worker_$w.log
