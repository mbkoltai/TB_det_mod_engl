#!/usr/bin/bash
# qsub -V -cwd -M lshmk17@lshtm.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh
module load R/3.6.3
# arguments are: 
# "k select eth group: ","adjust initial cond: ","chain length: ","save MCMC: "
Rscript --vanilla calc_only_mcmc.R 1 0 10000 1 # > output/inflow_progr_immigr/mcmc/nohup_11.out 