grep "predicted fragment length is" peaks/0*/*macs3.err | awk '{print $(NF-1), $0}' | sort -k1,1n > fragment-length-estimation.txt
grep "predicted fragment length is" peaks/0*/*macs3.err | awk '{print $(NF-1), $NF}' | sort -k1,1n | uniq -c >> fragment-length-estimation.txt 


exit

## REP2 estimated to be 47-85 bp
## REP1 estimated to be 122-134 bp
## Im just going to use --nomodel --ext 100 for all.
