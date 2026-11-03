#!/bin/bash

# generate batchfiles for vnat variant generation

for cond in "Glucose" "Succinate" "Alanine" "Ribose" "Glutamate" "Acetate"
do
for vb in `seq 1 5 1000`
do
cat > desc-$cond-$vb.sbatch << EOBATCH
#!/bin/bash -l

#SBATCH -J vnat-desc-$cond-$vb
#SBATCH -o log/vnat-desc-$cond-$vb-%j.log
#SBATCH -p ffa
#SBATCH -c 2
#SBATCH -n 1
#SBATCH --mem-per-cpu 8G
#SBATCH -t 120

julia --project=. -e 'include("run_descent.jl"); run_any(config=vnat_config, conditions=["$cond"], variants=$vb:$((vb+4)));'
EOBATCH
done
done
