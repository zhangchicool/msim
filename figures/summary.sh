#!/bin/bash

for d in */
do  
    echo "working in $d"
    cd $d  
    cp ../../figures/sum_t.r .
    
    # distance metrics
    echo "reso  sja  d_qt  d_ci  d_rf" > dist_t.txt
    for i in {1..100}
    do
    	sed -n "$i"p  ../bd.trees > bd.tre
    	Rscript sum_t.r sim_$i.con.tre >> ../out.log 2>&1
    done

    # tree lengths
    grep "      TL"      run.log > tl_estm.txt

    rm bd.tre
    rm sum_t.r
    cd ..
done
