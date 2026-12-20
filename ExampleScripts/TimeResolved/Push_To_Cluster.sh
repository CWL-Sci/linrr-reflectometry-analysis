#!/bin/bash
job1=$(sbatch /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Init0.txt | awk '{print $NF}')
job2=$(sbatch --dependency=afterok:$job1 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Run1.txt | awk '{print $NF}')
sbatch --dependency=afterok:$job2 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Graph1.txt | awk '{print $NF}'
job3=$(sbatch --dependency=afterok:$job2 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Init2.txt | awk '{print $NF}')
job4=$(sbatch --dependency=afterok:$job3 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Run2.txt | awk '{print $NF}')
sbatch --dependency=afterok:$job4 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Graph2.txt | awk '{print $NF}'
job5=$(sbatch --dependency=afterok:$job4 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Init3.txt | awk '{print $NF}')
job6=$(sbatch --dependency=afterok:$job5 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Run3.txt | awk '{print $NF}')
sbatch --dependency=afterok:$job6 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Graph3.txt | awk '{print $NF}'
job7=$(sbatch --dependency=afterok:$job6 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Init4.txt | awk '{print $NF}')
job8=$(sbatch --dependency=afterok:$job7 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Run4.txt | awk '{print $NF}')
sbatch --dependency=afterok:$job8 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Graph4.txt | awk '{print $NF}'
job9=$(sbatch --dependency=afterok:$job8 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Init5.txt | awk '{print $NF}')
job10=$(sbatch --dependency=afterok:$job9 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Run5.txt | awk '{print $NF}')
sbatch --dependency=afterok:$job10 /home/cwei0031/ny25/Callum/Scripts/N2Purge_A1/Graph5.txt | awk '{print $NF}'
