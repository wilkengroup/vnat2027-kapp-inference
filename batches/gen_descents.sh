#!/bin/bash

# generate batchfiles for vnat variant generation

for cond in "Glucose" "Succinate" "Alanine" "Ribose" "Glutamate" "Acetate"
do
for vb in `seq 1 5 1000`
do
for replicate in `seq 3`
do
cat > desc-$cond-$vb-r$replicate.sbatch << EOBATCH
#!/bin/bash -l

#SBATCH -J vnat-desc-$cond-$vb-r$replicate
#SBATCH -o log/vnat-desc-$cond-$vb-r$replicate-%j.log
#SBATCH -p ffa
#SBATCH -c 2
#SBATCH -n 1
#SBATCH --mem-per-cpu 8G
#SBATCH -t 60

julia --project=. -e 'include("run_descent.jl"); run_many(config=vnat_config, conditions=["$cond"], variants=$vb:$((vb+4)), replicates=[$replicate]);'
EOBATCH
done
done
done
