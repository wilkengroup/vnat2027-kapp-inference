#!/bin/bash

# generate batchfiles for vnat variant generation

for cond in "Glucose" "Succinate" "Alanine" "Ribose" "Glutamate" "Acetate"
do
cat > prep-$cond.sbatch << EOBATCH
#!/bin/bash -l

#SBATCH -J vnat-prep-$cond
#SBATCH -o log/vnat-prep-$cond-%j.log
#SBATCH -p ffa
#SBATCH -c 4
#SBATCH -n 1
#SBATCH --mem-per-cpu 8G
#SBATCH -t 300

julia --project=. -e 'include("prepare_models.jl"); prepare_model_condition("vnat", "$cond");'
EOBATCH
done
