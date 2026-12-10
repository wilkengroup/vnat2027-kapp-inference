#!/bin/bash

# generate batchfiles for vnat variant generation

for cond in "Glucose" "Succinate" "Alanine" "Ribose" "Glutamate" "Acetate"
do
for seed in `seq 202601 202603`
do
cat > desc-$cond-$seed.sbatch << EOBATCH
#!/bin/bash -l

#SBATCH -J vnat-desc-$cond-$seed
#SBATCH -a 0-199
#SBATCH -o log/vnat-desc-$cond-$seed-%a-%j.log
#SBATCH -p ffa
#SBATCH -c 2
#SBATCH -n 1
#SBATCH --mem-per-cpu 5G
#SBATCH -t 60

vb=\$((SLURM_ARRAY_TASK_ID * 5 + 1))
julia --project=. -e 'include("run_descent.jl"); run_many(config=vnat_config, conditions=["$cond"], seeds=[$seed], variants='\$vb:\$((vb+4))', replicates=[1]);'
EOBATCH
done
done
