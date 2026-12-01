#!/usr/bin/env bash
# Run run_descent.jl for every condition, all in parallel.

conditions=(
    pgi1-1 pgi2-1 pgi4-1 pgi5-1 pgi7-1 pgi8-1
    # pgi3-1 pgi3-2
    WT1-1 WT2-1
    sdh1-1 sdh2-1 sdh3-1
    tpi1-1 tpi2-1 tpi3-1 tpi4-1
    pts1-1 pts2-1 pts3-1 pts4-1
    pgi1-2 pgi2-2 pgi4-2 pgi5-2 pgi7-2 pgi8-2
    WT1-2 WT2-2
    sdh1-2 sdh2-2 sdh3-2
    tpi1-2 tpi2-2 tpi3-2 tpi4-2
    pts1-2 pts2-2 pts3-2 pts4-2
    Glucose Glycerol Succinate Acetate Pyruvate
)

mkdir -p run_logs

for cond in "${conditions[@]}"; do
    julia --project=. -e "include(\"run_descent.jl\"); run_many(config=ecoli_config, conditions=[\"${cond}\"],)" \
            > "run_logs/${cond}.log" 2>&1 &
done

wait
echo "All runs finished."
