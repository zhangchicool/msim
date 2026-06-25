#!/bin/bash

echo "*" > run.log

for i in {1..100}
do
  echo "** tree $i **" >> run.log
  
  # get the i-th tree
  sed -n "$i"p  ../bd.trees > bd.tre
  
  # generate the data 
  Rscript ../cor_mat.R 100 10 1.0 >> run.log
  ../msim -i bd.tre -o data.nex -c "100  1  1.0 0.0 0.5" -R cor_mat.txt -d "100  1 -2 1.0 0.0 0.5" -f 1.0 >> run.log
  
  # run mrbayes to infer the parameters
  ../mb cmd.nex >> run.log
  
  # rename files to avoid overwriting
  mv data.nex        data_$i.nex
  mv data.nex.con.tre sim_$i.con.tre
done
