#!/bin/bash

session="Generate-models"
tmux new-session -d -s $session

conditions=(Glucose Succinate Alanine Ribose Glutamate Acetate)
# conditions=(Alanine)

index=1
for condition in "${conditions[@]}"; do

    echo "$condition"

    cr="$condition"

    tmux new-window -t $session:$index -n "$cr"

    tmux send-keys -t "$session:$cr" 'julia' Enter
    tmux send-keys -t "$session:$cr" 'using Pkg; Pkg.activate(".")' Enter
    tmux send-keys -t "$session:$cr" 'include("prepare_models.jl")' Enter
    tmux send-keys -t "$session:$cr" "prep_model(\"$condition\")" Enter

    ((index++))
done
